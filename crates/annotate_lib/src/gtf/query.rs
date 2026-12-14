//! Site queries and chromosome interval index construction.

use super::{
    anyhow, classify_site_in_transcript, derive_transcript_regions, genomic_to_tx_pos, select_hits,
    tx_pos_distances, AnnotationDb, AnnotationHit, Arc, BTreeSet, BasicCOITree, ChromExonIndex,
    ChromSpanIndex, ExonHit, HashMap, Interval, Locus, RegionKind, RegionSource, Result,
    TranscriptDerived, TranscriptMode, TranscriptRecord, TranscriptSpanHit,
};
use coitrees::IntervalTree;
use rayon::prelude::*;

impl AnnotationDb {
    pub fn materialize_all_regions(&self) {
        (0..self.transcripts.len())
            .into_par_iter()
            .for_each(|tx_idx| {
                let _ = self.get_or_derive_transcript_regions(tx_idx);
            });
    }

    pub fn get_or_derive_transcript_regions(
        &self,
        transcript_index: usize,
    ) -> Arc<TranscriptDerived> {
        self.derived.transcript_regions[transcript_index]
            .get_or_init(|| {
                Arc::new(derive_transcript_regions(
                    &self.transcripts[transcript_index],
                ))
            })
            .clone()
    }

    pub fn query_site(&self, locus: &Locus, mode: TranscriptMode) -> Result<Vec<AnnotationHit>> {
        let pos_i32 = i32::try_from(locus.pos1).map_err(|_| {
            anyhow!(
                "site position {} overflows i32 required by coitrees",
                locus.pos1
            )
        })?;
        let resolved_chrom = self
            .chrom_alias
            .resolve(&locus.chrom)
            .unwrap_or(locus.chrom.as_str());
        let mut exon_hits = Vec::new();
        if let Some(tree) = self.exon_index_by_chrom.get(resolved_chrom) {
            tree.query(pos_i32, pos_i32, |node| exon_hits.push(node.metadata));
        }

        let exon_txs: BTreeSet<usize> = exon_hits.iter().map(|h| h.transcript_index).collect();
        let mut span_txs = BTreeSet::new();
        if let Some(tree) = self.transcript_span_index_by_chrom.get(resolved_chrom) {
            tree.query(pos_i32, pos_i32, |node| {
                span_txs.insert(node.metadata.transcript_index);
            });
        }

        let mut all_hits = Vec::new();
        for tx_idx in exon_txs.iter().copied() {
            let tx = &self.transcripts[tx_idx];
            let region_hit = classify_site_in_transcript(
                tx,
                &self.get_or_derive_transcript_regions(tx_idx),
                locus.pos1,
            )
            .unwrap_or((RegionKind::ExonOther, RegionSource::Fallback));
            let gene = &self.genes[tx.gene_index];
            let tx_pos = genomic_to_tx_pos(tx, locus.pos1);
            let (distance_to_start, distance_to_stop) = tx_pos
                .map(|p| tx_pos_distances(tx, p))
                .unwrap_or((None, None));
            all_hits.push(AnnotationHit {
                gene_id: Some(gene.gene_id.clone()),
                gene_name: gene.gene_name.clone(),
                transcript_id: Some(tx.transcript_id.clone()),
                transcript_index: Some(tx_idx),
                region: region_hit.0,
                region_source: region_hit.1,
                tx_pos,
                distance_to_start,
                distance_to_stop,
                transcript_window: None,
                selection_reason: None,
            });
        }

        for tx_idx in span_txs.into_iter() {
            if exon_txs.contains(&tx_idx) {
                continue;
            }
            let tx = &self.transcripts[tx_idx];
            let gene = &self.genes[tx.gene_index];
            all_hits.push(AnnotationHit {
                gene_id: Some(gene.gene_id.clone()),
                gene_name: gene.gene_name.clone(),
                transcript_id: Some(tx.transcript_id.clone()),
                transcript_index: Some(tx_idx),
                region: RegionKind::Intron,
                region_source: RegionSource::InferredFromTranscriptSpan,
                tx_pos: None,
                distance_to_start: None,
                distance_to_stop: None,
                transcript_window: None,
                selection_reason: None,
            });
        }

        if all_hits.is_empty() {
            return Ok(vec![AnnotationHit {
                gene_id: None,
                gene_name: None,
                transcript_id: None,
                transcript_index: None,
                region: RegionKind::Intergenic,
                region_source: RegionSource::Fallback,
                tx_pos: None,
                distance_to_start: None,
                distance_to_stop: None,
                transcript_window: None,
                selection_reason: None,
            }]);
        }

        Ok(select_hits(all_hits, &self.transcripts, mode))
    }
}

pub(super) fn build_exon_index(
    transcripts: &[TranscriptRecord],
) -> Result<HashMap<String, ChromExonIndex>> {
    let mut by_chrom: HashMap<String, Vec<Interval<ExonHit>>> = HashMap::new();
    for (tx_idx, tx) in transcripts.iter().enumerate() {
        for (exon_idx, exon) in tx.exons.iter().enumerate() {
            by_chrom
                .entry(tx.chrom.clone())
                .or_default()
                .push(Interval::new(
                    u64_to_i32(exon.start)?,
                    u64_to_i32(exon.end)?,
                    ExonHit {
                        transcript_index: tx_idx,
                        exon_index: exon_idx as u32,
                    },
                ));
        }
    }
    Ok(by_chrom
        .into_iter()
        .map(|(k, v)| (k, BasicCOITree::new(&v)))
        .collect())
}

pub(super) fn build_span_index(
    transcripts: &[TranscriptRecord],
) -> Result<HashMap<String, ChromSpanIndex>> {
    let mut by_chrom: HashMap<String, Vec<Interval<TranscriptSpanHit>>> = HashMap::new();
    for (tx_idx, tx) in transcripts.iter().enumerate() {
        by_chrom
            .entry(tx.chrom.clone())
            .or_default()
            .push(Interval::new(
                u64_to_i32(tx.tx_start)?,
                u64_to_i32(tx.tx_end)?,
                TranscriptSpanHit {
                    transcript_index: tx_idx,
                },
            ));
    }
    Ok(by_chrom
        .into_iter()
        .map(|(k, v)| (k, BasicCOITree::new(&v)))
        .collect())
}

fn u64_to_i32(v: u64) -> Result<i32> {
    i32::try_from(v).map_err(|_| anyhow!("coordinate {} overflows i32 required by coitrees", v))
}
