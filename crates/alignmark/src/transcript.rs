use std::cmp::{max, min};

use annotate_lib::fasta::GenomeReader;
use annotate_lib::gtf::{AnnotationDb, GenomicInterval, TranscriptRecord};
use annotate_lib::strand::orient_seq;
use annotate_lib::types::{RegionKind, RegionSource, Strand};
use anyhow::{anyhow, bail, Result};
use serde::Serialize;

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize)]
pub struct TranscriptBuildStats {
    pub transcripts_seen: u64,
    pub transcripts_emitted: u64,
    pub transcripts_skipped_short: u64,
    pub transcripts_skipped_empty: u64,
    pub bases_emitted: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct TranscriptProjectionBlock {
    pub tx_start0: u64,
    pub tx_end0: u64,
    pub chrom: String,
    pub genome_start1: u64,
    pub genome_end1: u64,
    pub strand: Strand,
    pub exon_index: u32,
}

impl TranscriptProjectionBlock {
    pub fn len(&self) -> u64 {
        self.tx_end0.saturating_sub(self.tx_start0)
    }

    pub fn is_empty(&self) -> bool {
        self.tx_start0 >= self.tx_end0
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct TranscriptRegionSpan {
    pub tx_start0: u64,
    pub tx_end0: u64,
    pub kind: RegionKind,
    pub source: RegionSource,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct TranscriptModel {
    pub transcript_index: usize,
    pub gene_id: String,
    pub gene_name: Option<String>,
    pub gene_biotype: Option<String>,
    pub transcript_id: String,
    pub transcript_name: Option<String>,
    pub transcript_biotype: Option<String>,
    pub chrom: String,
    pub strand: Strand,
    pub spliced_len: u64,
    pub exon_count: u32,
    pub is_predicted_like: bool,
    pub is_protein_coding_like: bool,
    pub exons: Vec<TranscriptProjectionBlock>,
    pub regions: Vec<TranscriptRegionSpan>,
    #[serde(skip_serializing)]
    pub(crate) sequence: Vec<u8>,
}

impl TranscriptModel {
    pub fn sequence(&self) -> &[u8] {
        &self.sequence
    }

    pub fn sequence_string(&self) -> String {
        String::from_utf8_lossy(&self.sequence).into_owned()
    }

    pub fn project_interval(
        &self,
        tx_start0: u64,
        tx_end0: u64,
    ) -> Result<Vec<TranscriptProjectionBlock>> {
        if tx_start0 >= tx_end0 {
            bail!(
                "transcript interval must be non-empty, got {}..{}",
                tx_start0,
                tx_end0
            );
        }
        if tx_end0 > self.spliced_len {
            bail!(
                "transcript interval {}..{} exceeds transcript {} length {}",
                tx_start0,
                tx_end0,
                self.transcript_id,
                self.spliced_len
            );
        }

        let mut out = Vec::new();
        for exon in &self.exons {
            let ov_start = max(tx_start0, exon.tx_start0);
            let ov_end = min(tx_end0, exon.tx_end0);
            if ov_start >= ov_end {
                continue;
            }
            let delta_start = ov_start - exon.tx_start0;
            let delta_end = ov_end - exon.tx_start0;
            let (genome_start1, genome_end1) = match exon.strand {
                Strand::Plus => (
                    exon.genome_start1 + delta_start,
                    exon.genome_start1 + delta_end - 1,
                ),
                Strand::Minus => (
                    exon.genome_end1 - delta_end + 1,
                    exon.genome_end1 - delta_start,
                ),
            };
            out.push(TranscriptProjectionBlock {
                tx_start0: ov_start,
                tx_end0: ov_end,
                chrom: exon.chrom.clone(),
                genome_start1,
                genome_end1,
                strand: exon.strand,
                exon_index: exon.exon_index,
            });
        }
        Ok(out)
    }
}

pub fn build_transcript_model(
    genome: &GenomeReader,
    db: &AnnotationDb,
    transcript_index: usize,
) -> Result<TranscriptModel> {
    let tx = db
        .transcripts
        .get(transcript_index)
        .ok_or_else(|| anyhow!("transcript index out of range: {}", transcript_index))?;
    if tx.spliced_len == 0 || tx.exons.is_empty() {
        bail!(
            "transcript {} has no materializable exons",
            tx.transcript_id
        );
    }
    let gene = db
        .genes
        .get(tx.gene_index)
        .ok_or_else(|| anyhow!("gene index out of range: {}", tx.gene_index))?;
    let sequence = fetch_transcript_sequence(genome, tx)?;
    if sequence.len() as u64 != tx.spliced_len {
        bail!(
            "transcript {} sequence length {} does not match spliced_len {}",
            tx.transcript_id,
            sequence.len(),
            tx.spliced_len
        );
    }
    let exons = build_projection_blocks(tx);
    let regions = build_region_spans(db, transcript_index, &exons)?;

    Ok(TranscriptModel {
        transcript_index,
        gene_id: gene.gene_id.clone(),
        gene_name: gene.gene_name.clone(),
        gene_biotype: gene.biotype.clone(),
        transcript_id: tx.transcript_id.clone(),
        transcript_name: tx.transcript_name.clone(),
        transcript_biotype: tx.biotype.clone(),
        chrom: tx.chrom.clone(),
        strand: tx.strand,
        spliced_len: tx.spliced_len,
        exon_count: tx.exon_count,
        is_predicted_like: tx.is_predicted_like,
        is_protein_coding_like: tx.is_protein_coding_like,
        exons,
        regions,
        sequence,
    })
}

fn fetch_transcript_sequence(genome: &GenomeReader, tx: &TranscriptRecord) -> Result<Vec<u8>> {
    let mut genomic = Vec::with_capacity(tx.spliced_len as usize);
    for exon in &tx.exons {
        let start0 = exon
            .start
            .checked_sub(1)
            .ok_or_else(|| anyhow!("invalid exon start 0"))? as usize;
        let end0 = exon
            .end
            .checked_sub(1)
            .ok_or_else(|| anyhow!("invalid exon end 0"))? as usize;
        genomic.extend(genome.fetch_seq(&tx.chrom, start0, end0)?);
    }
    Ok(orient_seq(&genomic, tx.strand))
}

fn build_projection_blocks(tx: &TranscriptRecord) -> Vec<TranscriptProjectionBlock> {
    let mut blocks = Vec::with_capacity(tx.exons.len());
    let mut tx_offset = 0_u64;
    match tx.strand {
        Strand::Plus => {
            for (exon_index, exon) in tx.exons.iter().enumerate() {
                let len = exon.len();
                blocks.push(TranscriptProjectionBlock {
                    tx_start0: tx_offset,
                    tx_end0: tx_offset + len,
                    chrom: tx.chrom.clone(),
                    genome_start1: exon.start,
                    genome_end1: exon.end,
                    strand: tx.strand,
                    exon_index: exon_index as u32,
                });
                tx_offset += len;
            }
        }
        Strand::Minus => {
            for (exon_index, exon) in tx.exons.iter().enumerate().rev() {
                let len = exon.len();
                blocks.push(TranscriptProjectionBlock {
                    tx_start0: tx_offset,
                    tx_end0: tx_offset + len,
                    chrom: tx.chrom.clone(),
                    genome_start1: exon.start,
                    genome_end1: exon.end,
                    strand: tx.strand,
                    exon_index: exon_index as u32,
                });
                tx_offset += len;
            }
        }
    }
    blocks
}

fn build_region_spans(
    db: &AnnotationDb,
    transcript_index: usize,
    exons: &[TranscriptProjectionBlock],
) -> Result<Vec<TranscriptRegionSpan>> {
    let derived = db.get_or_derive_transcript_regions(transcript_index);
    let mut spans = Vec::new();
    for segment in &derived.region_segments {
        for exon in exons {
            if let Some((tx_start0, tx_end0)) = genomic_interval_to_tx_overlap(
                segment.interval,
                exon.genome_start1,
                exon.genome_end1,
                exon.tx_start0,
                exon.strand,
            ) {
                spans.push(TranscriptRegionSpan {
                    tx_start0,
                    tx_end0,
                    kind: segment.kind,
                    source: segment.source,
                });
            }
        }
    }
    spans.sort_by_key(|s| (s.tx_start0, s.tx_end0, region_rank(s.kind)));
    Ok(spans)
}

fn genomic_interval_to_tx_overlap(
    interval: GenomicInterval,
    exon_start1: u64,
    exon_end1: u64,
    exon_tx_start0: u64,
    strand: Strand,
) -> Option<(u64, u64)> {
    let ov_start = max(interval.start, exon_start1);
    let ov_end = min(interval.end, exon_end1);
    if ov_start > ov_end {
        return None;
    }
    match strand {
        Strand::Plus => Some((
            exon_tx_start0 + (ov_start - exon_start1),
            exon_tx_start0 + (ov_end - exon_start1) + 1,
        )),
        Strand::Minus => Some((
            exon_tx_start0 + (exon_end1 - ov_end),
            exon_tx_start0 + (exon_end1 - ov_start) + 1,
        )),
    }
}

fn region_rank(kind: RegionKind) -> u8 {
    match kind {
        RegionKind::Utr5 => 0,
        RegionKind::Cds => 1,
        RegionKind::Utr3 => 2,
        RegionKind::ExonOther => 3,
        RegionKind::Intron => 4,
        RegionKind::Intergenic => 5,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use annotate_lib::gtf::AnnotationDb;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_dir() -> Result<PathBuf> {
        let nanos = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "alignmark-transcript-{}-{}",
            std::process::id(),
            nanos
        ));
        fs::create_dir_all(&dir)?;
        Ok(dir)
    }

    fn write_fixture(dir: &Path) -> Result<(PathBuf, PathBuf)> {
        let mut seq = vec![b'N'; 80];
        seq[0..5].copy_from_slice(b"ACGTA");
        seq[10..15].copy_from_slice(b"TTGCA");
        seq[40..45].copy_from_slice(b"AACCG");
        seq[50..55].copy_from_slice(b"TTAAA");
        let seq_s = String::from_utf8(seq)?;
        let fasta = dir.join("ref.fa");
        fs::write(&fasta, format!(">chr1\n{}\n", seq_s))?;
        fs::write(dir.join("ref.fa.fai"), "chr1\t80\t6\t80\t81\n")?;

        let gtf = dir.join("genes.gtf");
        fs::write(
            &gtf,
            concat!(
                "chr1\ttest\tgene\t1\t20\t.\t+\t.\tgene_id \"g1\"; gene_name \"G1\"; gene_biotype \"protein_coding\";\n",
                "chr1\ttest\ttranscript\t1\t20\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx_plus\"; transcript_biotype \"protein_coding\";\n",
                "chr1\ttest\texon\t1\t5\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx_plus\"; exon_number \"1\";\n",
                "chr1\ttest\texon\t11\t15\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx_plus\"; exon_number \"2\";\n",
                "chr1\ttest\tCDS\t3\t5\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx_plus\";\n",
                "chr1\ttest\tthree_prime_utr\t11\t15\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx_plus\";\n",
                "chr1\ttest\tgene\t41\t55\t.\t-\t.\tgene_id \"g2\"; gene_name \"G2\"; gene_biotype \"protein_coding\";\n",
                "chr1\ttest\ttranscript\t41\t55\t.\t-\t.\tgene_id \"g2\"; transcript_id \"tx_minus\"; transcript_biotype \"protein_coding\";\n",
                "chr1\ttest\texon\t41\t45\t.\t-\t.\tgene_id \"g2\"; transcript_id \"tx_minus\"; exon_number \"1\";\n",
                "chr1\ttest\texon\t51\t55\t.\t-\t.\tgene_id \"g2\"; transcript_id \"tx_minus\"; exon_number \"2\";\n"
            ),
        )?;
        Ok((fasta, gtf))
    }

    #[test]
    fn materializes_plus_and_minus_transcripts() -> Result<()> {
        let dir = temp_dir()?;
        let (fasta, gtf) = write_fixture(&dir)?;
        let genome = GenomeReader::from_path(&fasta)?;
        let db = AnnotationDb::from_annotation_path(&gtf, true)?;

        let plus_idx = *db.transcript_id_to_index.get("tx_plus").unwrap();
        let plus = build_transcript_model(&genome, &db, plus_idx)?;
        assert_eq!(plus.sequence_string(), "ACGTATTGCA");
        assert_eq!(plus.exons.len(), 2);
        assert_eq!(
            plus.regions
                .iter()
                .filter(|r| r.kind == RegionKind::Utr3)
                .count(),
            1
        );

        let minus_idx = *db.transcript_id_to_index.get("tx_minus").unwrap();
        let minus = build_transcript_model(&genome, &db, minus_idx)?;
        assert_eq!(minus.sequence_string(), "TTTAACGGTT");
        assert_eq!(minus.exons[0].genome_start1, 51);
        assert_eq!(minus.exons[0].genome_end1, 55);

        fs::remove_dir_all(dir).ok();
        Ok(())
    }

    #[test]
    fn projects_transcript_intervals_across_exons() -> Result<()> {
        let dir = temp_dir()?;
        let (fasta, gtf) = write_fixture(&dir)?;
        let genome = GenomeReader::from_path(&fasta)?;
        let db = AnnotationDb::from_annotation_path(&gtf, true)?;

        let plus_idx = *db.transcript_id_to_index.get("tx_plus").unwrap();
        let plus = build_transcript_model(&genome, &db, plus_idx)?;
        let blocks = plus.project_interval(3, 8)?;
        assert_eq!(blocks.len(), 2);
        assert_eq!((blocks[0].genome_start1, blocks[0].genome_end1), (4, 5));
        assert_eq!((blocks[1].genome_start1, blocks[1].genome_end1), (11, 13));

        let minus_idx = *db.transcript_id_to_index.get("tx_minus").unwrap();
        let minus = build_transcript_model(&genome, &db, minus_idx)?;
        let blocks = minus.project_interval(0, 4)?;
        assert_eq!(blocks.len(), 1);
        assert_eq!((blocks[0].genome_start1, blocks[0].genome_end1), (52, 55));
        assert_eq!(blocks[0].strand, Strand::Minus);

        fs::remove_dir_all(dir).ok();
        Ok(())
    }
}
