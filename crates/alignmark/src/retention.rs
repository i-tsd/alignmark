use annotate_lib::fasta::GenomeReader;
use annotate_lib::strand::orient_seq;
use annotate_lib::types::Strand;
use anyhow::{Context, Result};

use crate::insert::SampledInsert;
use crate::reference::ReferenceTranscriptome;
use crate::rng::AlignmarkRng;
use crate::transcript::{TranscriptModel, TranscriptProjectionBlock};

#[derive(Debug, Clone)]
struct Intron {
    start1: u64,
    end1: u64,
    exon_index: u32,
}

impl Intron {
    fn len(&self) -> u64 {
        self.end1 - self.start1 + 1
    }
}

#[derive(Debug, Clone)]
struct TranscriptIntrons {
    introns: Vec<Intron>,
    cumulative_lengths: Vec<u64>,
    total_len: u64,
}

#[derive(Debug, Clone)]
pub struct RetainedInsert {
    pub insert: SampledInsert,
    pub sequence: Vec<u8>,
    pub retained_intron_count: u32,
}

pub struct IntronRetentionSampler {
    rate: f64,
    genome: GenomeReader,
    transcripts: Vec<TranscriptIntrons>,
}

impl IntronRetentionSampler {
    pub fn new(reference: &ReferenceTranscriptome, rate: f64) -> Result<Self> {
        let genome = GenomeReader::from_path(&reference.genome_path).with_context(|| {
            format!(
                "failed to open genome FASTA {} for intron retention",
                reference.genome_path.display()
            )
        })?;
        let transcripts = reference
            .transcripts
            .iter()
            .map(transcript_introns)
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            rate,
            genome,
            transcripts,
        })
    }

    pub fn rate(&self) -> f64 {
        self.rate
    }

    pub fn fragment_weights(
        &self,
        transcripts: &[TranscriptModel],
        abundance: &[f64],
        insert_len: u64,
    ) -> Vec<f64> {
        transcripts
            .iter()
            .zip(&self.transcripts)
            .zip(abundance)
            .map(|((transcript, introns), abundance)| {
                if transcript.spliced_len < insert_len {
                    0.0
                } else {
                    let mature_starts = transcript.spliced_len - insert_len + 1;
                    abundance * (mature_starts as f64 + self.rate * introns.total_len as f64)
                }
            })
            .collect()
    }

    pub fn sample(
        &self,
        transcript_index: usize,
        transcript: &TranscriptModel,
        insert_len: u64,
        rng: &mut AlignmarkRng,
    ) -> Result<RetainedInsert> {
        let introns = &self.transcripts[transcript_index];
        let mature_starts = transcript.spliced_len - insert_len + 1;
        let expected_starts = mature_starts as f64 + self.rate * introns.total_len as f64;
        let component = rng.uniform_f64() * expected_starts;
        let forced = if component < mature_starts as f64 || introns.introns.is_empty() {
            None
        } else {
            let draw = (component - mature_starts as f64) / self.rate;
            Some(
                introns
                    .cumulative_lengths
                    .partition_point(|end| *end as f64 <= draw),
            )
        };
        let mut retained = sample_retained_introns(introns.introns.len(), self.rate, rng);
        if let Some(index) = forced {
            if let Err(position) = retained.binary_search(&index) {
                retained.insert(position, index);
            }
        }
        self.build_insert(transcript, introns, &retained, insert_len, rng)
    }

    fn build_insert(
        &self,
        transcript: &TranscriptModel,
        introns: &TranscriptIntrons,
        retained: &[usize],
        insert_len: u64,
        rng: &mut AlignmarkRng,
    ) -> Result<RetainedInsert> {
        let retained_len: u64 = retained
            .iter()
            .map(|index| introns.introns[*index].len())
            .sum();
        let state_len = transcript.spliced_len + retained_len;
        let tx_start0 = rng.uniform_usize((state_len - insert_len + 1) as usize) as u64;
        let tx_end0 = tx_start0 + insert_len;
        let mut sequence = Vec::with_capacity(insert_len as usize);
        let mut genomic_blocks = Vec::new();
        let mut shift = 0_u64;
        let mut cursor = tx_start0;
        for index in retained {
            let intron = &introns.introns[*index];
            let intron_start0 = transcript.exons[*index].tx_end0 + shift;
            let intron_end0 = intron_start0 + intron.len();
            if cursor < tx_end0.min(intron_start0) {
                append_mature_overlap(
                    transcript,
                    cursor,
                    tx_end0.min(intron_start0),
                    shift,
                    &mut sequence,
                    &mut genomic_blocks,
                )?;
                cursor = tx_end0.min(intron_start0);
            }
            append_intron_overlap(
                &self.genome,
                transcript,
                intron,
                intron_start0,
                tx_start0..tx_end0,
                &mut sequence,
                &mut genomic_blocks,
            )?;
            if cursor < intron_end0 && tx_start0 < intron_end0 {
                cursor = tx_end0.min(intron_end0).max(cursor);
            }
            shift += intron.len();
            if cursor >= tx_end0 {
                break;
            }
        }
        if cursor < tx_end0 {
            append_mature_overlap(
                transcript,
                cursor,
                tx_end0,
                shift,
                &mut sequence,
                &mut genomic_blocks,
            )?;
        }

        Ok(RetainedInsert {
            insert: SampledInsert {
                transcript_index: transcript.transcript_index,
                transcript_id: transcript.transcript_id.clone(),
                tx_start0,
                tx_end0,
                len: insert_len,
                center_u: (tx_start0 as f64 + insert_len as f64 / 2.0) / state_len as f64,
                genomic_blocks,
            },
            sequence,
            retained_intron_count: retained.len() as u32,
        })
    }
}

fn transcript_introns(transcript: &TranscriptModel) -> Result<TranscriptIntrons> {
    let mut introns = Vec::with_capacity(transcript.exons.len().saturating_sub(1));
    for pair in transcript.exons.windows(2) {
        let left = &pair[0];
        let right = &pair[1];
        let (start1, end1) = match transcript.strand {
            Strand::Plus => (left.genome_end1 + 1, right.genome_start1 - 1),
            Strand::Minus => (right.genome_end1 + 1, left.genome_start1 - 1),
        };
        introns.push(Intron {
            start1,
            end1,
            exon_index: left.exon_index,
        });
    }
    let mut total_len = 0_u64;
    let cumulative_lengths = introns
        .iter()
        .map(|intron| {
            total_len += intron.len();
            total_len
        })
        .collect();
    Ok(TranscriptIntrons {
        introns,
        cumulative_lengths,
        total_len,
    })
}

fn sample_retained_introns(count: usize, rate: f64, rng: &mut AlignmarkRng) -> Vec<usize> {
    if rate == 0.0 {
        return Vec::new();
    }
    if rate == 1.0 {
        return (0..count).collect();
    }
    let log_unretained = (-rate).ln_1p();
    let mut retained = Vec::new();
    let mut index = 0_usize;
    while index < count {
        let draw = (1.0 - rng.uniform_f64()).max(f64::MIN_POSITIVE);
        index += (draw.ln() / log_unretained).floor() as usize;
        if index >= count {
            break;
        }
        retained.push(index);
        index += 1;
    }
    retained
}

fn append_mature_overlap(
    transcript: &TranscriptModel,
    state_start0: u64,
    state_end0: u64,
    shift: u64,
    sequence: &mut Vec<u8>,
    blocks: &mut Vec<TranscriptProjectionBlock>,
) -> Result<()> {
    let mature_start0 = state_start0 - shift;
    let mature_end0 = state_end0 - shift;
    sequence
        .extend_from_slice(&transcript.sequence()[mature_start0 as usize..mature_end0 as usize]);
    for mut block in transcript.project_interval(mature_start0, mature_end0)? {
        block.tx_start0 += shift;
        block.tx_end0 += shift;
        blocks.push(block);
    }
    Ok(())
}

fn append_intron_overlap(
    genome: &GenomeReader,
    transcript: &TranscriptModel,
    intron: &Intron,
    state_start0: u64,
    insert: std::ops::Range<u64>,
    sequence: &mut Vec<u8>,
    blocks: &mut Vec<TranscriptProjectionBlock>,
) -> Result<()> {
    let state_end0 = state_start0 + intron.len();
    let overlap_start0 = state_start0.max(insert.start);
    let overlap_end0 = state_end0.min(insert.end);
    if overlap_start0 >= overlap_end0 {
        return Ok(());
    }
    let delta_start = overlap_start0 - state_start0;
    let delta_end = overlap_end0 - state_start0;
    let (genome_start1, genome_end1) = match transcript.strand {
        Strand::Plus => (intron.start1 + delta_start, intron.start1 + delta_end - 1),
        Strand::Minus => (intron.end1 - delta_end + 1, intron.end1 - delta_start),
    };
    let genomic = genome.fetch_seq(
        &transcript.chrom,
        (genome_start1 - 1) as usize,
        (genome_end1 - 1) as usize,
    )?;
    sequence.extend_from_slice(&orient_seq(&genomic, transcript.strand));
    blocks.push(TranscriptProjectionBlock {
        tx_start0: overlap_start0,
        tx_end0: overlap_end0,
        chrom: transcript.chrom.clone(),
        genome_start1,
        genome_end1,
        strand: transcript.strand,
        exon_index: intron.exon_index,
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::ReferenceTranscriptome;
    use crate::transcript::{TranscriptBuildStats, TranscriptProjectionBlock};
    use std::fs;

    #[test]
    fn retained_intron_is_emitted_in_transcript_orientation() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("alignmark-retention-{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let fasta = dir.join("ref.fa");
        fs::write(&fasta, ">chr1\nAAACCCGGG\n")?;
        fs::write(dir.join("ref.fa.fai"), "chr1\t9\t6\t9\t10\n")?;
        let transcript = TranscriptModel {
            transcript_index: 0,
            gene_id: "g".into(),
            gene_name: None,
            gene_biotype: None,
            transcript_id: "tx".into(),
            transcript_name: None,
            transcript_biotype: None,
            chrom: "chr1".into(),
            strand: Strand::Plus,
            spliced_len: 6,
            exon_count: 2,
            is_predicted_like: false,
            is_protein_coding_like: true,
            exons: vec![
                TranscriptProjectionBlock {
                    tx_start0: 0,
                    tx_end0: 3,
                    chrom: "chr1".into(),
                    genome_start1: 1,
                    genome_end1: 3,
                    strand: Strand::Plus,
                    exon_index: 0,
                },
                TranscriptProjectionBlock {
                    tx_start0: 3,
                    tx_end0: 6,
                    chrom: "chr1".into(),
                    genome_start1: 7,
                    genome_end1: 9,
                    strand: Strand::Plus,
                    exon_index: 1,
                },
            ],
            regions: vec![],
            sequence: b"AAAGGG".to_vec(),
        };
        let reference = ReferenceTranscriptome {
            genome_path: fasta,
            annotation_path: dir.join("ref.gtf"),
            transcripts: vec![transcript.clone()],
            build_stats: TranscriptBuildStats::default(),
        };
        let sampler = IntronRetentionSampler::new(&reference, 1.0)?;
        let introns = &sampler.transcripts[0];
        let retained =
            sampler.build_insert(&transcript, introns, &[0], 9, &mut AlignmarkRng::new(1))?;
        assert_eq!(retained.sequence, b"AAACCCGGG");
        assert_eq!(retained.insert.genomic_blocks.len(), 3);
        assert!(sample_retained_introns(4, 0.0, &mut AlignmarkRng::new(1)).is_empty());
        assert_eq!(
            sample_retained_introns(4, 1.0, &mut AlignmarkRng::new(1)),
            vec![0, 1, 2, 3]
        );
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
