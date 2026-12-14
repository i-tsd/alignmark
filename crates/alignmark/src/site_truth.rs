//! Genomic modification truth projected onto simulated RNA states.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{bail, Context, Result};
use serde::Serialize;

use crate::conversion::{ConversionDirection, ModificationProfile, ModificationSite};
use crate::splice_state::{SimulationTranscript, SimulationTranscriptome};

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GenomicSite {
    pub chrom: String,
    pub pos1: u64,
    pub strand: char,
    pub p_modified: f64,
    pub region: String,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SitePanel {
    rows: Vec<GenomicSite>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CatalogSite {
    pub site_id: String,
    pub chrom: String,
    pub pos1: u64,
    pub strand: char,
    pub p_modified: f64,
    pub region: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct CatalogOrigin {
    pub site_id: String,
    pub transcript_id: String,
    pub isoform_id: String,
    pub tx_pos0: u64,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SiteCatalog {
    pub direction: ConversionDirection,
    pub sites: Vec<CatalogSite>,
    pub origins: Vec<CatalogOrigin>,
    pub profiles: Vec<Option<ModificationProfile>>,
    #[serde(skip)]
    panel_by_chrom: BTreeMap<String, [Vec<usize>; 2]>,
}

impl SiteCatalog {
    pub fn from_panel(
        panel: &SitePanel,
        txome: &SimulationTranscriptome,
        direction: ConversionDirection,
    ) -> Result<Self> {
        Self::from_transcripts(panel, &txome.transcripts, direction)
    }

    pub fn from_transcripts(
        panel: &SitePanel,
        transcripts: &[SimulationTranscript],
        direction: ConversionDirection,
    ) -> Result<Self> {
        let mut sites = panel
            .rows
            .iter()
            .map(|row| CatalogSite {
                site_id: format!("{}:{}:{}", row.chrom, row.pos1, row.strand),
                chrom: row.chrom.clone(),
                pos1: row.pos1,
                strand: row.strand,
                p_modified: row.p_modified,
                region: row.region.clone(),
            })
            .collect::<Vec<_>>();
        let mut origins = Vec::new();
        let mut profile_sites = vec![Vec::new(); transcripts.len()];
        let mut panel_by_chrom_strand = BTreeMap::<(&str, char), Vec<usize>>::new();
        for (index, row) in panel.rows.iter().enumerate() {
            panel_by_chrom_strand
                .entry((row.chrom.as_str(), row.strand))
                .or_default()
                .push(index);
        }
        for indexes in panel_by_chrom_strand.values_mut() {
            indexes.sort_by_key(|index| panel.rows[*index].pos1);
        }

        for (transcript_index, tx) in transcripts.iter().enumerate() {
            for block in &tx.model.exons {
                let Some(indexes) =
                    panel_by_chrom_strand.get(&(block.chrom.as_str(), block.strand.as_char()))
                else {
                    continue;
                };
                let first =
                    indexes.partition_point(|index| panel.rows[*index].pos1 < block.genome_start1);
                let last =
                    indexes.partition_point(|index| panel.rows[*index].pos1 <= block.genome_end1);
                for panel_index in &indexes[first..last] {
                    let row = &panel.rows[*panel_index];
                    let site = &sites[*panel_index];
                    let offset = if row.strand == '+' {
                        row.pos1 - block.genome_start1
                    } else {
                        block.genome_end1 - row.pos1
                    };
                    let tx_pos0 = block.tx_start0 + offset;
                    if tx.model.sequence()[tx_pos0 as usize] != direction.from_base() {
                        bail!(
                            "truth site {} is not transcript-oriented {}",
                            site.site_id,
                            direction.from_base() as char
                        );
                    }
                    origins.push(CatalogOrigin {
                        site_id: site.site_id.clone(),
                        transcript_id: tx.source_transcript_id.clone(),
                        isoform_id: tx.isoform_id.clone(),
                        tx_pos0,
                    });
                    profile_sites[transcript_index].push(ModificationSite {
                        site_id: site.site_id.clone(),
                        tx_pos0,
                        p_modified: site.p_modified,
                    });
                }
            }
        }
        origins.sort_by(|a, b| {
            (&a.site_id, &a.transcript_id, &a.isoform_id, a.tx_pos0).cmp(&(
                &b.site_id,
                &b.transcript_id,
                &b.isoform_id,
                b.tx_pos0,
            ))
        });
        let projected = origins
            .iter()
            .map(|origin| origin.site_id.as_str())
            .collect::<BTreeSet<_>>();
        sites.retain(|site| projected.contains(site.site_id.as_str()));
        let profiles = profile_sites
            .into_iter()
            .enumerate()
            .map(|(index, sites)| {
                (!sites.is_empty()).then(|| ModificationProfile::new(index, sites))
            })
            .collect();
        let mut panel_by_chrom = BTreeMap::<String, [Vec<usize>; 2]>::new();
        for (index, site) in sites.iter().enumerate() {
            panel_by_chrom.entry(site.chrom.clone()).or_default()[usize::from(site.strand == '-')]
                .push(index);
        }
        for strands in panel_by_chrom.values_mut() {
            for indexes in strands {
                indexes.sort_by_key(|index| sites[*index].pos1);
            }
        }
        Ok(Self {
            direction,
            sites,
            origins,
            profiles,
            panel_by_chrom,
        })
    }

    pub fn profile_for_insert(
        &self,
        insert: &crate::insert::SampledInsert,
    ) -> Option<ModificationProfile> {
        let mut sites = Vec::new();
        for block in &insert.genomic_blocks {
            let indexes = &self.panel_by_chrom.get(&block.chrom)?
                [usize::from(block.strand == annotate_lib::types::Strand::Minus)];
            let first =
                indexes.partition_point(|index| self.sites[*index].pos1 < block.genome_start1);
            let last =
                indexes.partition_point(|index| self.sites[*index].pos1 <= block.genome_end1);
            for index in &indexes[first..last] {
                let site = &self.sites[*index];
                let offset = match block.strand {
                    annotate_lib::types::Strand::Plus => site.pos1 - block.genome_start1,
                    annotate_lib::types::Strand::Minus => block.genome_end1 - site.pos1,
                };
                sites.push(ModificationSite {
                    site_id: site.site_id.clone(),
                    tx_pos0: block.tx_start0 + offset,
                    p_modified: site.p_modified,
                });
            }
        }
        (!sites.is_empty()).then(|| ModificationProfile::new(insert.transcript_index, sites))
    }
}

impl SitePanel {
    pub fn from_sites(rows: Vec<GenomicSite>) -> Self {
        Self { rows }
    }

    pub fn from_path(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let file = File::open(path)
            .with_context(|| format!("failed to open site truth {}", path.display()))?;
        Self::from_reader(BufReader::new(file))
    }

    pub fn from_reader<R: BufRead>(reader: R) -> Result<Self> {
        let mut rows = Vec::new();
        for (line_no, line) in reader.lines().enumerate() {
            let line = line?;
            if line_no == 0 {
                if line != "chrom\tpos1\tstrand\tp_modified\tregion" {
                    bail!("site truth header must be chrom, pos1, strand, p_modified, region");
                }
                continue;
            }
            if line.is_empty() {
                continue;
            }
            let fields = line.split('\t').collect::<Vec<_>>();
            if fields.len() != 5 {
                bail!("site truth row {} must have five columns", line_no + 1);
            }
            let strand = fields[2].chars().next().unwrap();
            if strand != '+' && strand != '-' {
                bail!("site truth row {} has invalid strand", line_no + 1);
            }
            let p_modified: f64 = fields[3].parse()?;
            if !(0.0..=1.0).contains(&p_modified) {
                bail!(
                    "site truth row {} has p_modified outside [0,1]",
                    line_no + 1
                );
            }
            rows.push(GenomicSite {
                chrom: fields[0].to_string(),
                pos1: fields[1].parse()?,
                strand,
                p_modified,
                region: fields[4].to_string(),
            });
        }
        let mut coordinates = BTreeSet::new();
        for row in &rows {
            if !coordinates.insert((&row.chrom, row.pos1, row.strand)) {
                bail!(
                    "site truth repeats {}:{}:{}",
                    row.chrom,
                    row.pos1,
                    row.strand
                );
            }
        }
        Ok(Self { rows })
    }

    pub fn rows(&self) -> &[GenomicSite] {
        &self.rows
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splice_state::SimulationTranscript;
    use crate::transcript::{TranscriptModel, TranscriptProjectionBlock};
    use annotate_lib::types::Strand;
    use std::io::Cursor;

    fn state(length: u64, isoform: &str) -> SimulationTranscript {
        SimulationTranscript {
            model: TranscriptModel {
                transcript_index: 0,
                gene_id: "g".into(),
                gene_name: None,
                gene_biotype: None,
                transcript_id: "tx".into(),
                transcript_name: None,
                transcript_biotype: None,
                chrom: "chr1".into(),
                strand: Strand::Plus,
                spliced_len: length,
                exon_count: 1,
                is_predicted_like: false,
                is_protein_coding_like: true,
                exons: vec![TranscriptProjectionBlock {
                    tx_start0: 0,
                    tx_end0: length,
                    chrom: "chr1".into(),
                    genome_start1: 10,
                    genome_end1: 9 + length,
                    strand: Strand::Plus,
                    exon_index: 0,
                }],
                regions: vec![],
                sequence: vec![b'A'; length as usize],
            },
            source_transcript_id: "tx".into(),
            isoform_id: isoform.into(),
            state_fraction: 1.0,
            retained_intron_count: 0,
        }
    }

    #[test]
    fn panel_projects_only_to_states_containing_the_site() -> Result<()> {
        let panel = SitePanel::from_reader(Cursor::new(
            b"chrom\tpos1\tstrand\tp_modified\tregion\nchr1\t11\t+\t0.5\texon\n",
        ))?;
        let transcripts = vec![state(3, "mature"), state(1, "nascent")];
        let catalog =
            SiteCatalog::from_transcripts(&panel, &transcripts, ConversionDirection::A2G)?;
        assert_eq!(catalog.profiles[0].as_ref().unwrap().sites[0].tx_pos0, 1);
        assert!(catalog.profiles[1].is_none());
        Ok(())
    }
}
