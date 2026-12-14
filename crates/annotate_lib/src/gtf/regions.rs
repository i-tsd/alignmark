//! Transcript region derivation and genomic-to-transcript coordinate conversion.

use super::{
    GenomicInterval, RegionKind, RegionSegment, RegionSource, Strand, TranscriptDerived,
    TranscriptRecord,
};

pub(super) fn normalize_intervals(mut ivs: Vec<GenomicInterval>) -> Vec<GenomicInterval> {
    if ivs.is_empty() {
        return ivs;
    }
    ivs.sort_by_key(|iv| (iv.start, iv.end));
    let mut out = Vec::with_capacity(ivs.len());
    let mut cur = ivs[0];
    for iv in ivs.into_iter().skip(1) {
        if iv.start <= cur.end + 1 {
            cur.end = cur.end.max(iv.end);
        } else {
            out.push(cur);
            cur = iv;
        }
    }
    out.push(cur);
    out
}

fn subtract_intervals(base: &[GenomicInterval], cuts: &[GenomicInterval]) -> Vec<GenomicInterval> {
    if cuts.is_empty() {
        return base.to_vec();
    }
    let mut out = Vec::new();
    for b in base {
        let mut cursor = b.start;
        for c in cuts {
            if c.end < b.start || c.start > b.end {
                continue;
            }
            if cursor < c.start {
                out.push(GenomicInterval {
                    start: cursor,
                    end: c.start - 1,
                });
            }
            cursor = cursor.max(c.end.saturating_add(1));
            if cursor > b.end {
                break;
            }
        }
        if cursor <= b.end {
            out.push(GenomicInterval {
                start: cursor,
                end: b.end,
            });
        }
    }
    out.into_iter().filter(|iv| iv.start <= iv.end).collect()
}

pub(super) fn derive_transcript_regions(tx: &TranscriptRecord) -> TranscriptDerived {
    let mut segments = Vec::new();

    for iv in &tx.utr5_annotated {
        segments.push(RegionSegment {
            interval: *iv,
            kind: RegionKind::Utr5,
            source: RegionSource::Annotated,
        });
    }
    for iv in &tx.utr3_annotated {
        segments.push(RegionSegment {
            interval: *iv,
            kind: RegionKind::Utr3,
            source: RegionSource::Annotated,
        });
    }
    for iv in &tx.cds_parts {
        segments.push(RegionSegment {
            interval: *iv,
            kind: RegionKind::Cds,
            source: RegionSource::Annotated,
        });
    }

    if tx.utr5_annotated.is_empty() && tx.utr3_annotated.is_empty() {
        let inferred = if !tx.utr_unspecified.is_empty() {
            split_utr_by_strand(&tx.utr_unspecified, tx)
        } else if !tx.cds_parts.is_empty() {
            let nons = subtract_intervals(&tx.exons, &tx.cds_parts);
            split_utr_by_strand(&nons, tx)
        } else {
            (Vec::new(), Vec::new(), false)
        };

        let (utr5, utr3, from_cds) = inferred;
        let source = if from_cds {
            RegionSource::InferredFromCds
        } else {
            RegionSource::Annotated
        };
        for iv in utr5 {
            segments.push(RegionSegment {
                interval: iv,
                kind: RegionKind::Utr5,
                source,
            });
        }
        for iv in utr3 {
            segments.push(RegionSegment {
                interval: iv,
                kind: RegionKind::Utr3,
                source,
            });
        }
    }

    let used = normalize_intervals(segments.iter().map(|s| s.interval).collect());
    let exon_other = subtract_intervals(&tx.exons, &used);
    for iv in exon_other {
        segments.push(RegionSegment {
            interval: iv,
            kind: RegionKind::ExonOther,
            source: RegionSource::Fallback,
        });
    }

    segments.sort_by_key(|s| (s.interval.start, s.interval.end, region_rank(s.kind)));
    TranscriptDerived {
        region_segments: segments,
    }
}

fn split_utr_by_strand(
    intervals: &[GenomicInterval],
    tx: &TranscriptRecord,
) -> (Vec<GenomicInterval>, Vec<GenomicInterval>, bool) {
    if intervals.is_empty() {
        return (Vec::new(), Vec::new(), false);
    }
    let cds_start = match tx.cds_parts.iter().map(|iv| iv.start).min() {
        Some(v) => v,
        None => {
            return if !tx.utr_unspecified.is_empty() {
                (Vec::new(), intervals.to_vec(), false)
            } else {
                (Vec::new(), Vec::new(), false)
            };
        }
    };
    let cds_end = tx.cds_parts.iter().map(|iv| iv.end).max().unwrap();
    let mut left = Vec::new();
    let mut right = Vec::new();
    for iv in intervals {
        if iv.end < cds_start {
            left.push(*iv);
        } else if iv.start > cds_end {
            right.push(*iv);
        }
    }
    match tx.strand {
        Strand::Plus => (left, right, tx.utr_unspecified.is_empty()),
        Strand::Minus => (right, left, tx.utr_unspecified.is_empty()),
    }
}

pub(super) fn classify_site_in_transcript(
    _tx: &TranscriptRecord,
    derived: &TranscriptDerived,
    pos1: u64,
) -> Option<(RegionKind, RegionSource)> {
    for seg in &derived.region_segments {
        if seg.interval.contains(pos1) {
            return Some((seg.kind, seg.source));
        }
    }
    None
}

pub(super) fn genomic_to_tx_pos(tx: &TranscriptRecord, pos1: u64) -> Option<u64> {
    let mut offset = 0u64;
    match tx.strand {
        Strand::Plus => {
            for exon in &tx.exons {
                if exon.contains(pos1) {
                    return Some(offset + (pos1 - exon.start) + 1);
                }
                offset += exon.len();
            }
        }
        Strand::Minus => {
            for exon in tx.exons.iter().rev() {
                if exon.contains(pos1) {
                    return Some(offset + (exon.end - pos1) + 1);
                }
                offset += exon.len();
            }
        }
    }
    None
}

pub(super) fn tx_pos_distances(tx: &TranscriptRecord, tx_pos: u64) -> (Option<i64>, Option<i64>) {
    if tx_pos == 0 || tx_pos > tx.spliced_len {
        return (None, None);
    }
    let start = i64::try_from(tx_pos.saturating_sub(1)).ok();
    let stop = i64::try_from(tx.spliced_len.saturating_sub(tx_pos)).ok();
    (start, stop)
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
