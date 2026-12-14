mod table;
pub use table::load_splice_state_table;

use std::collections::HashSet;
use std::path::Path;

use annotate_lib::fasta::GenomeReader;
use annotate_lib::strand::orient_seq;
use annotate_lib::types::Strand;
use anyhow::{bail, Context, Result};
use serde::Serialize;

use crate::reference::{ReferenceTranscriptome, ReferenceTranscriptomeSummary};
use crate::transcript::{TranscriptModel, TranscriptProjectionBlock, TranscriptRegionSpan};

const FRACTION_EPSILON: f64 = 1e-9;

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SpliceStateDefinition {
    pub transcript_id: String,
    pub isoform_id: String,
    pub fraction: f64,
    pub intron_spliced: Vec<bool>,
    pub transcribed_end1: Option<u64>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SimulationTranscript {
    pub model: TranscriptModel,
    pub source_transcript_id: String,
    pub isoform_id: String,
    pub state_fraction: f64,
    pub retained_intron_count: u32,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SpliceStateSummary {
    pub table_path: Option<String>,
    pub source_transcript_count: usize,
    pub simulation_transcript_count: usize,
    pub non_mature_state_count: usize,
    pub retained_intron_state_count: usize,
    pub nascent_state_count: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SimulationTranscriptomeSummary {
    pub reference: ReferenceTranscriptomeSummary,
    pub splice_states: SpliceStateSummary,
}

#[derive(Debug, Clone)]
pub struct SimulationTranscriptome {
    pub transcripts: Vec<SimulationTranscript>,
    summary: SimulationTranscriptomeSummary,
}

impl SimulationTranscriptome {
    pub fn from_reference(
        reference: &ReferenceTranscriptome,
        table_path: Option<&Path>,
    ) -> Result<Self> {
        let states_by_transcript = table_path
            .map(load_splice_state_table)
            .transpose()?
            .unwrap_or_default();
        let known_transcripts: HashSet<&str> = reference
            .transcripts
            .iter()
            .map(|transcript| transcript.transcript_id.as_str())
            .collect();
        for transcript_id in states_by_transcript.keys() {
            if !known_transcripts.contains(transcript_id.as_str()) {
                bail!(
                    "splice-state table references transcript '{}' that is absent from the loaded reference",
                    transcript_id
                );
            }
        }

        let needs_genome = states_by_transcript
            .values()
            .flatten()
            .any(|state| state.intron_spliced.iter().any(|is_spliced| !is_spliced));
        let genome = needs_genome
            .then(|| GenomeReader::from_path(&reference.genome_path))
            .transpose()
            .with_context(|| {
                format!(
                    "failed to open genome FASTA {} for splice-state materialization",
                    reference.genome_path.display()
                )
            })?;

        let mut transcripts = Vec::new();
        let mut non_mature_state_count = 0_usize;
        let mut retained_intron_state_count = 0_usize;
        let mut nascent_state_count = 0_usize;
        for source in &reference.transcripts {
            let states = resolved_states(
                source,
                states_by_transcript
                    .get(&source.transcript_id)
                    .map(Vec::as_slice),
            )?;
            for state in states {
                let retained_intron_count = state
                    .intron_spliced
                    .iter()
                    .filter(|is_spliced| !**is_spliced)
                    .count() as u32;
                if state.isoform_id != "mature" {
                    non_mature_state_count += 1;
                }
                if retained_intron_count > 0 && state.transcribed_end1.is_none() {
                    retained_intron_state_count += 1;
                }
                if state.transcribed_end1.is_some() {
                    nascent_state_count += 1;
                }
                let model = materialize_state(
                    source,
                    &state,
                    if table_path.is_some() {
                        transcripts.len()
                    } else {
                        source.transcript_index
                    },
                    genome.as_ref(),
                )?;
                transcripts.push(SimulationTranscript {
                    source_transcript_id: source.transcript_id.clone(),
                    isoform_id: state.isoform_id,
                    state_fraction: state.fraction,
                    retained_intron_count,
                    model,
                });
            }
        }
        if transcripts.is_empty() {
            bail!("splice-state materialization emitted zero simulation transcripts");
        }

        let summary = SimulationTranscriptomeSummary {
            reference: reference.summary(),
            splice_states: SpliceStateSummary {
                table_path: table_path.map(|path| path.display().to_string()),
                source_transcript_count: reference.transcripts.len(),
                simulation_transcript_count: transcripts.len(),
                non_mature_state_count,
                retained_intron_state_count,
                nascent_state_count,
            },
        };
        Ok(Self {
            transcripts,
            summary,
        })
    }

    pub fn summary(&self) -> SimulationTranscriptomeSummary {
        self.summary.clone()
    }
}

fn resolved_states(
    source: &TranscriptModel,
    configured: Option<&[SpliceStateDefinition]>,
) -> Result<Vec<SpliceStateDefinition>> {
    let intron_count = source.exons.len().saturating_sub(1);
    let mature_bits = vec![true; intron_count];
    let Some(configured) = configured else {
        return Ok(vec![SpliceStateDefinition {
            transcript_id: source.transcript_id.clone(),
            isoform_id: "mature".to_string(),
            fraction: 1.0,
            intron_spliced: mature_bits,
            transcribed_end1: None,
        }]);
    };

    let mut states = configured.to_vec();
    let mut total_fraction = 0.0;
    let mut has_explicit_mature = false;
    for state in &states {
        if state.intron_spliced.len() != intron_count {
            bail!(
                "splice state '{}:{}' has {} intron bits, but transcript has {} introns",
                state.transcript_id,
                state.isoform_id,
                state.intron_spliced.len(),
                intron_count
            );
        }
        total_fraction += state.fraction;
        has_explicit_mature |= state.isoform_id == "mature";
    }
    if total_fraction > 1.0 + FRACTION_EPSILON {
        bail!(
            "splice-state fractions for transcript '{}' sum to {}, above 1",
            source.transcript_id,
            total_fraction
        );
    }
    if has_explicit_mature {
        if (total_fraction - 1.0).abs() > FRACTION_EPSILON {
            bail!(
                "splice-state fractions for transcript '{}' must sum to 1 when an explicit mature row is present",
                source.transcript_id
            );
        }
    } else if total_fraction < 1.0 - FRACTION_EPSILON {
        states.push(SpliceStateDefinition {
            transcript_id: source.transcript_id.clone(),
            isoform_id: "mature".to_string(),
            fraction: 1.0 - total_fraction,
            intron_spliced: mature_bits,
            transcribed_end1: None,
        });
    }
    states.retain(|state| state.fraction > FRACTION_EPSILON);
    if states.is_empty() {
        bail!(
            "splice-state configuration for transcript '{}' has zero total fraction",
            source.transcript_id
        );
    }
    Ok(states)
}

pub fn modification_template(
    source: &TranscriptModel,
    configured: Option<&[SpliceStateDefinition]>,
    retain_all: bool,
    genome: &GenomeReader,
) -> Result<TranscriptModel> {
    let states = resolved_states(source, configured)?;
    let active: Vec<_> = states.iter().filter(|state| state.fraction > 0.0).collect();
    let intron_spliced = (0..source.exons.len().saturating_sub(1))
        .map(|index| !retain_all && active.iter().all(|state| state.intron_spliced[index]))
        .collect();
    let state = SpliceStateDefinition {
        transcript_id: source.transcript_id.clone(),
        isoform_id: "modification_source".into(),
        fraction: 1.0,
        intron_spliced,
        transcribed_end1: None,
    };
    materialize_state(source, &state, source.transcript_index, Some(genome))
}

fn materialize_state(
    source: &TranscriptModel,
    state: &SpliceStateDefinition,
    transcript_index: usize,
    genome: Option<&GenomeReader>,
) -> Result<TranscriptModel> {
    let mut model = if state.intron_spliced.iter().all(|is_spliced| *is_spliced) {
        let mut mature = source.clone();
        mature.transcript_index = transcript_index;
        mature
    } else {
        let genome = genome.expect("retained introns require an opened genome");
        let mut sequence = Vec::new();
        let mut blocks = Vec::new();
        let mut exon_block_pairs = Vec::new();
        let mut intron_regions = Vec::new();
        let mut tx_offset = 0_u64;

        for (exon_idx, exon) in source.exons.iter().enumerate() {
            let start = exon.tx_start0 as usize;
            let end = exon.tx_end0 as usize;
            sequence.extend_from_slice(&source.sequence()[start..end]);
            let mut materialized_exon = exon.clone();
            materialized_exon.tx_start0 = tx_offset;
            tx_offset += exon.len();
            materialized_exon.tx_end0 = tx_offset;
            blocks.push(materialized_exon.clone());
            exon_block_pairs.push((exon, materialized_exon));

            if exon_idx + 1 >= source.exons.len() || state.intron_spliced[exon_idx] {
                continue;
            }
            let next_exon = &source.exons[exon_idx + 1];
            let (intron_start1, intron_end1) = intron_bounds(exon, next_exon, source.strand)?;
            let genomic = genome.fetch_seq(
                &source.chrom,
                usize::try_from(intron_start1 - 1)?,
                usize::try_from(intron_end1 - 1)?,
            )?;
            let intron_sequence = orient_seq(&genomic, source.strand);
            let intron_len = intron_sequence.len() as u64;
            intron_regions.push(TranscriptRegionSpan {
                tx_start0: tx_offset,
                tx_end0: tx_offset + intron_len,
                kind: annotate_lib::types::RegionKind::Intron,
                source: annotate_lib::types::RegionSource::Annotated,
            });
            sequence.extend_from_slice(&intron_sequence);
            blocks.push(TranscriptProjectionBlock {
                tx_start0: tx_offset,
                tx_end0: tx_offset + intron_len,
                chrom: source.chrom.clone(),
                genome_start1: intron_start1,
                genome_end1: intron_end1,
                strand: source.strand,
                exon_index: exon.exon_index,
            });
            tx_offset += intron_len;
        }

        let mut retained = source.clone();
        retained.transcript_index = transcript_index;
        retained.spliced_len = sequence.len() as u64;
        retained.exons = blocks;
        retained.regions = remap_exonic_regions(&source.regions, &exon_block_pairs);
        retained.regions.extend(intron_regions);
        retained.regions.sort_by_key(|region| region.tx_start0);
        retained.sequence = sequence;
        retained
    };
    if let Some(end1) = state.transcribed_end1 {
        truncate_at_genomic_end(&mut model, end1)?;
    }
    Ok(model)
}

fn truncate_at_genomic_end(model: &mut TranscriptModel, end1: u64) -> Result<()> {
    let block = model
        .exons
        .iter()
        .find(|block| block.genome_start1 <= end1 && end1 <= block.genome_end1)
        .ok_or_else(|| {
            anyhow::anyhow!(
                "transcribed end {end1} is absent from {}",
                model.transcript_id
            )
        })?;
    let offset = match block.strand {
        Strand::Plus => end1 - block.genome_start1,
        Strand::Minus => block.genome_end1 - end1,
    };
    let new_len = block.tx_start0 + offset + 1;
    model.sequence.truncate(new_len as usize);
    model.exons.retain_mut(|block| {
        if block.tx_start0 >= new_len {
            return false;
        }
        if block.tx_end0 > new_len {
            let keep = new_len - block.tx_start0;
            block.tx_end0 = new_len;
            match block.strand {
                Strand::Plus => block.genome_end1 = block.genome_start1 + keep - 1,
                Strand::Minus => block.genome_start1 = block.genome_end1 - keep + 1,
            }
        }
        true
    });
    model.regions.retain_mut(|region| {
        region.tx_end0 = region.tx_end0.min(new_len);
        region.tx_start0 < region.tx_end0
    });
    model.spliced_len = new_len;
    Ok(())
}

fn intron_bounds(
    left: &TranscriptProjectionBlock,
    right: &TranscriptProjectionBlock,
    strand: Strand,
) -> Result<(u64, u64)> {
    let (start1, end1) = match strand {
        Strand::Plus => (
            left.genome_end1.saturating_add(1),
            right.genome_start1.saturating_sub(1),
        ),
        Strand::Minus => (
            right.genome_end1.saturating_add(1),
            left.genome_start1.saturating_sub(1),
        ),
    };
    if start1 > end1 {
        bail!(
            "cannot retain invalid intron between genomic blocks {}:{}-{} and {}:{}-{}",
            left.chrom,
            left.genome_start1,
            left.genome_end1,
            right.chrom,
            right.genome_start1,
            right.genome_end1
        );
    }
    Ok((start1, end1))
}

fn remap_exonic_regions(
    source_regions: &[TranscriptRegionSpan],
    exon_block_pairs: &[(&TranscriptProjectionBlock, TranscriptProjectionBlock)],
) -> Vec<TranscriptRegionSpan> {
    let mut regions = Vec::new();
    for region in source_regions {
        for (source_exon, materialized_exon) in exon_block_pairs {
            let start = region.tx_start0.max(source_exon.tx_start0);
            let end = region.tx_end0.min(source_exon.tx_end0);
            if start >= end {
                continue;
            }
            let delta_start = start - source_exon.tx_start0;
            let delta_end = end - source_exon.tx_start0;
            regions.push(TranscriptRegionSpan {
                tx_start0: materialized_exon.tx_start0 + delta_start,
                tx_end0: materialized_exon.tx_start0 + delta_end,
                kind: region.kind,
                source: region.source,
            });
        }
    }
    regions
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::LoadOptions;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_dir() -> Result<PathBuf> {
        let nanos = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "alignmark-splice-state-{}-{nanos}",
            std::process::id()
        ));
        fs::create_dir_all(&dir)?;
        Ok(dir)
    }

    fn write_fixture(dir: &Path) -> Result<(PathBuf, PathBuf)> {
        let fasta = dir.join("ref.fa");
        fs::write(&fasta, ">chr1\nAAAAACCCCCTTTTT\n")?;
        fs::write(dir.join("ref.fa.fai"), "chr1\t15\t6\t15\t16\n")?;
        let annotation = dir.join("genes.gtf");
        fs::write(
            &annotation,
            concat!(
                "chr1\ttest\tgene\t1\t15\t.\t+\t.\tgene_id \"g1\";\n",
                "chr1\ttest\ttranscript\t1\t15\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n",
                "chr1\ttest\texon\t1\t5\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; exon_number \"1\";\n",
                "chr1\ttest\texon\t11\t15\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; exon_number \"2\";\n"
            ),
        )?;
        Ok((fasta, annotation))
    }

    #[test]
    fn retained_intron_state_materializes_contiguous_truth_sequence() -> Result<()> {
        let dir = temp_dir()?;
        let (genome, annotation) = write_fixture(&dir)?;
        let reference = ReferenceTranscriptome::load(&genome, &annotation, LoadOptions::default())?;
        let states = dir.join("states.tsv");
        fs::write(
            &states,
            "transcript_id\tisoform_id\tfraction\tintron_spliced_bits\ttranscribed_end1\n\
tx1\tretained_1\t0.25\t0\t.\n",
        )?;
        let simulation = SimulationTranscriptome::from_reference(&reference, Some(&states))?;
        assert_eq!(simulation.transcripts.len(), 2);
        let retained = simulation
            .transcripts
            .iter()
            .find(|transcript| transcript.isoform_id == "retained_1")
            .unwrap();
        assert_eq!(retained.model.sequence_string(), "AAAAACCCCCTTTTT");
        assert_eq!(retained.model.exons.len(), 3);
        assert_eq!(
            (
                retained.model.exons[1].genome_start1,
                retained.model.exons[1].genome_end1
            ),
            (6, 10)
        );
        assert_eq!(retained.state_fraction, 0.25);
        let mature = simulation
            .transcripts
            .iter()
            .find(|transcript| transcript.isoform_id == "mature")
            .unwrap();
        assert_eq!(mature.state_fraction, 0.75);
        fs::remove_dir_all(dir).ok();
        Ok(())
    }

    #[test]
    fn explicit_mature_fraction_requires_a_complete_mixture() -> Result<()> {
        let source = TranscriptModel {
            transcript_index: 0,
            gene_id: "g".to_string(),
            gene_name: None,
            gene_biotype: None,
            transcript_id: "tx".to_string(),
            transcript_name: None,
            transcript_biotype: None,
            chrom: "chr1".to_string(),
            strand: Strand::Plus,
            spliced_len: 2,
            exon_count: 2,
            is_predicted_like: false,
            is_protein_coding_like: false,
            exons: vec![
                TranscriptProjectionBlock {
                    tx_start0: 0,
                    tx_end0: 1,
                    chrom: "chr1".to_string(),
                    genome_start1: 1,
                    genome_end1: 1,
                    strand: Strand::Plus,
                    exon_index: 0,
                },
                TranscriptProjectionBlock {
                    tx_start0: 1,
                    tx_end0: 2,
                    chrom: "chr1".to_string(),
                    genome_start1: 3,
                    genome_end1: 3,
                    strand: Strand::Plus,
                    exon_index: 1,
                },
            ],
            regions: Vec::new(),
            sequence: b"AA".to_vec(),
        };
        let state = SpliceStateDefinition {
            transcript_id: "tx".to_string(),
            isoform_id: "mature".to_string(),
            fraction: 0.8,
            intron_spliced: vec![true],
            transcribed_end1: None,
        };
        assert!(resolved_states(&source, Some(&[state])).is_err());
        Ok(())
    }
}
