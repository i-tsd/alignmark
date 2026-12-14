//! Transcript hit ranking and representative transcript selection.

use super::{AnnotationHit, RegionKind, TranscriptMode, TranscriptRecord};

pub(super) fn select_hits(
    mut hits: Vec<AnnotationHit>,
    transcripts: &[TranscriptRecord],
    mode: TranscriptMode,
) -> Vec<AnnotationHit> {
    hits.sort_by(|a, b| {
        a.transcript_id
            .cmp(&b.transcript_id)
            .then(a.gene_id.cmp(&b.gene_id))
    });
    match mode {
        TranscriptMode::All => hits,
        TranscriptMode::LongestSpliced => {
            vec![pick_best_by_length(hits, transcripts, false, false)]
        }
        TranscriptMode::LongestSplicedNonPredicted => {
            vec![pick_best_by_length(hits, transcripts, true, false)]
        }
        TranscriptMode::LongestSpan => vec![pick_best_by_length(hits, transcripts, false, true)],
        TranscriptMode::Representative => vec![pick_best_representative(hits, transcripts, false)],
        TranscriptMode::CanonicalOrRepresentative => {
            vec![pick_best_representative(hits, transcripts, true)]
        }
    }
}

fn pick_best_by_length(
    hits: Vec<AnnotationHit>,
    transcripts: &[TranscriptRecord],
    prefer_non_predicted: bool,
    use_span: bool,
) -> AnnotationHit {
    let mut ranked: Vec<(bool, u64, String, AnnotationHit)> = hits
        .into_iter()
        .map(|hit| {
            let tx_idx = hit
                .transcript_index
                .expect("transcript_index must be present for transcript-backed hit");
            let tx = &transcripts[tx_idx];
            let tid = hit
                .transcript_id
                .clone()
                .unwrap_or_else(|| tx.transcript_id.clone());
            let len = if use_span {
                tx.genomic_span
            } else {
                tx.spliced_len
            };
            (!tx.is_predicted_like, len, tid, hit)
        })
        .collect();
    if prefer_non_predicted && ranked.iter().any(|x| x.0) {
        ranked.retain(|x| x.0);
    }
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then(a.2.cmp(&b.2)));
    ranked.into_iter().next().map(|x| x.3).unwrap()
}

fn pick_best_representative(
    hits: Vec<AnnotationHit>,
    transcripts: &[TranscriptRecord],
    canonical_first: bool,
) -> AnnotationHit {
    let tx_indices: Vec<usize> = hits.iter().filter_map(|hit| hit.transcript_index).collect();
    let any_non_predicted = tx_indices
        .iter()
        .any(|&idx| !transcripts[idx].is_predicted_like);
    let any_protein_coding = tx_indices
        .iter()
        .any(|&idx| transcripts[idx].is_protein_coding_like);
    let any_canonical = canonical_first
        && tx_indices
            .iter()
            .any(|&idx| transcripts[idx].canonical_priority > 0);

    let mut candidates: Vec<AnnotationHit> = hits;

    if any_canonical {
        let best_canonical = candidates
            .iter()
            .filter_map(|hit| {
                hit.transcript_index
                    .map(|idx| transcripts[idx].canonical_priority)
            })
            .max()
            .unwrap_or(0);
        candidates.retain(|hit| {
            hit.transcript_index
                .map(|idx| transcripts[idx].canonical_priority == best_canonical)
                .unwrap_or(false)
        });
    }

    let best_region = candidates
        .iter()
        .map(|hit| representative_region_priority(hit.region))
        .max()
        .unwrap_or(0);
    candidates.retain(|hit| representative_region_priority(hit.region) == best_region);

    if any_non_predicted
        && candidates.iter().any(|hit| {
            hit.transcript_index
                .map(|idx| !transcripts[idx].is_predicted_like)
                .unwrap_or(false)
        })
    {
        candidates.retain(|hit| {
            hit.transcript_index
                .map(|idx| !transcripts[idx].is_predicted_like)
                .unwrap_or(false)
        });
    }

    if any_protein_coding
        && candidates.iter().any(|hit| {
            hit.transcript_index
                .map(|idx| transcripts[idx].is_protein_coding_like)
                .unwrap_or(false)
        })
    {
        candidates.retain(|hit| {
            hit.transcript_index
                .map(|idx| transcripts[idx].is_protein_coding_like)
                .unwrap_or(false)
        });
    }

    candidates.sort_by(|a, b| {
        let tx_a = &transcripts[a
            .transcript_index
            .expect("transcript_index must be present for transcript-backed hit")];
        let tx_b = &transcripts[b
            .transcript_index
            .expect("transcript_index must be present for transcript-backed hit")];
        tx_b.spliced_len
            .cmp(&tx_a.spliced_len)
            .then(tx_b.genomic_span.cmp(&tx_a.genomic_span))
            .then(a.transcript_id.cmp(&b.transcript_id))
            .then(tx_a.source_order.cmp(&tx_b.source_order))
    });

    let mut best = candidates.into_iter().next().unwrap();
    best.selection_reason = Some(representative_selection_reason(
        &best,
        transcripts,
        canonical_first,
        any_canonical,
        best_region,
        any_non_predicted,
        any_protein_coding,
    ));
    best
}

fn representative_selection_reason(
    best: &AnnotationHit,
    transcripts: &[TranscriptRecord],
    canonical_first: bool,
    any_canonical: bool,
    best_region: u8,
    any_non_predicted: bool,
    any_protein_coding: bool,
) -> String {
    let tx_idx = best
        .transcript_index
        .expect("transcript_index must be present for transcript-backed hit");
    let tx = &transcripts[tx_idx];
    if canonical_first && any_canonical && tx.canonical_priority > 0 {
        return tx
            .canonical_reason
            .clone()
            .unwrap_or_else(|| "canonical".to_string());
    }
    if representative_region_priority(best.region) == best_region
        && !matches!(best.region, RegionKind::Intron | RegionKind::Intergenic)
    {
        return "representative_region_priority".to_string();
    }
    if any_non_predicted && !tx.is_predicted_like {
        return "representative_non_predicted".to_string();
    }
    if any_protein_coding && tx.is_protein_coding_like {
        return "representative_protein_coding_like".to_string();
    }
    "representative_longest_spliced".to_string()
}

fn representative_region_priority(kind: RegionKind) -> u8 {
    match kind {
        RegionKind::Cds => 5,
        RegionKind::Utr5 => 4,
        RegionKind::Utr3 => 3,
        RegionKind::ExonOther => 2,
        RegionKind::Intron => 1,
        RegionKind::Intergenic => 0,
    }
}
