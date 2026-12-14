//! Truth alignment placement, mate fields, and CIGAR construction.

use super::{MateRole, MateTemplate, MateTruthSamRecord};
use crate::quality::ReadAlignmentOp;
use crate::transcript::TranscriptProjectionBlock;
use annotate_lib::strand::reverse_complement;
use annotate_lib::types::Strand;
use anyhow::{bail, Result};
use std::cmp::{max, min};

pub fn build_truth_sam_record(
    mate: &MateTemplate,
    qual: &[u8],
    paired: bool,
) -> Result<MateTruthSamRecord> {
    let mut records = build_truth_sam_records_with_observations(
        std::slice::from_ref(mate),
        std::slice::from_ref(&mate.sequence),
        &[vec![ReadAlignmentOp {
            op: 'M',
            len: mate.sequence.len() as u64,
        }]],
        &[qual.to_vec()],
        paired,
    )?;
    Ok(records.remove(0))
}

pub fn build_truth_sam_records(
    mates: &[MateTemplate],
    qualities: &[Vec<u8>],
    paired: bool,
) -> Result<Vec<MateTruthSamRecord>> {
    let sequences: Vec<Vec<u8>> = mates.iter().map(|mate| mate.sequence.clone()).collect();
    let alignment_ops: Vec<Vec<ReadAlignmentOp>> = mates
        .iter()
        .map(|mate| {
            vec![ReadAlignmentOp {
                op: 'M',
                len: mate.sequence.len() as u64,
            }]
        })
        .collect();
    build_truth_sam_records_with_observations(mates, &sequences, &alignment_ops, qualities, paired)
}

pub fn build_truth_sam_records_with_sequences(
    mates: &[MateTemplate],
    sequences: &[Vec<u8>],
    qualities: &[Vec<u8>],
    paired: bool,
) -> Result<Vec<MateTruthSamRecord>> {
    let alignment_ops: Vec<Vec<ReadAlignmentOp>> = mates
        .iter()
        .map(|mate| {
            vec![ReadAlignmentOp {
                op: 'M',
                len: mate.sequence.len() as u64,
            }]
        })
        .collect();
    build_truth_sam_records_with_observations(mates, sequences, &alignment_ops, qualities, paired)
}

pub fn build_truth_sam_records_with_observations(
    mates: &[MateTemplate],
    sequences: &[Vec<u8>],
    alignment_ops: &[Vec<ReadAlignmentOp>],
    qualities: &[Vec<u8>],
    paired: bool,
) -> Result<Vec<MateTruthSamRecord>> {
    let placements: Vec<SamPlacement> = mates.iter().map(sam_placement).collect();
    let mut out = Vec::with_capacity(mates.len());
    for idx in 0..mates.len() {
        let mate_idx = if paired { Some(1 - idx) } else { None };
        out.push(build_truth_sam_record_inner(
            &mates[idx],
            &sequences[idx],
            &alignment_ops[idx],
            &qualities[idx],
            paired,
            &placements[idx],
            mate_idx.map(|j| &placements[j]),
        )?);
    }
    Ok(out)
}

#[derive(Debug, Clone)]
struct SamPlacement {
    ref_strand: Strand,
    rname: String,
    pos1: u64,
    ref_end1: u64,
}

fn sam_placement(mate: &MateTemplate) -> SamPlacement {
    let ref_strand = effective_ref_strand(mate);
    let blocks = blocks_in_sam_order(&mate.genomic_blocks);
    SamPlacement {
        ref_strand,
        rname: blocks[0].chrom.clone(),
        pos1: blocks[0].genome_start1,
        ref_end1: blocks[blocks.len() - 1].genome_end1,
    }
}

fn build_truth_sam_record_inner(
    mate: &MateTemplate,
    sequence: &[u8],
    alignment_ops: &[ReadAlignmentOp],
    qual: &[u8],
    paired: bool,
    placement: &SamPlacement,
    mate_placement: Option<&SamPlacement>,
) -> Result<MateTruthSamRecord> {
    let mut flag = 0_u16;
    if paired {
        flag |= 0x1;
        if mate_placement
            .map(|m| m.rname == placement.rname)
            .unwrap_or(false)
        {
            flag |= 0x2;
        }
        flag |= match mate.role {
            MateRole::R1 => 0x40,
            MateRole::R2 => 0x80,
        };
    }
    if matches!(placement.ref_strand, Strand::Minus) {
        flag |= 0x10;
    }
    if mate_placement
        .map(|m| matches!(m.ref_strand, Strand::Minus))
        .unwrap_or(false)
    {
        flag |= 0x20;
    }
    let (rnext, pnext, tlen) = if let Some(mate_placement) = mate_placement {
        let rnext = if mate_placement.rname == placement.rname {
            "=".to_string()
        } else {
            mate_placement.rname.clone()
        };
        let pnext = mate_placement.pos1;
        let template_start = min(placement.pos1, mate_placement.pos1);
        let template_end = max(placement.ref_end1, mate_placement.ref_end1);
        let span = (template_end - template_start + 1) as i64;
        let tlen = if placement.pos1 < mate_placement.pos1
            || (placement.pos1 == mate_placement.pos1 && matches!(mate.role, MateRole::R1))
        {
            span
        } else {
            -span
        };
        (rnext, pnext, tlen)
    } else {
        ("*".to_string(), 0, 0)
    };
    // Observations and error plans arrive in FASTQ orientation. SAM stores
    // SEQ/QUAL in reference orientation when FLAG 0x10 is set.
    let (sam_sequence, sam_qualities) = if placement.ref_strand == Strand::Minus {
        (
            reverse_complement(sequence),
            qual.iter().rev().copied().collect(),
        )
    } else {
        (sequence.to_vec(), qual.to_vec())
    };
    Ok(MateTruthSamRecord {
        qname: sam_qname(mate, paired),
        flag,
        rname: placement.rname.clone(),
        pos1: placement.pos1,
        mapq: 255,
        cigar: cigar_from_blocks_and_read_ops(mate, alignment_ops)?,
        rnext,
        pnext,
        tlen,
        seq: String::from_utf8_lossy(&sam_sequence).into_owned(),
        qual: String::from_utf8_lossy(&sam_qualities).into_owned(),
        tags: vec![
            ("XT".to_string(), format!("Z:{}", mate.tx_start0)),
            ("XE".to_string(), format!("Z:{}", mate.tx_end0)),
        ],
    })
}

pub(super) fn sam_qname(mate: &MateTemplate, paired: bool) -> String {
    if !paired {
        return mate.name.clone();
    }
    for suffix in [":r1", ":r2"] {
        if let Some(base) = mate.name.strip_suffix(suffix) {
            return base.to_string();
        }
    }
    mate.name.clone()
}

fn effective_ref_strand(mate: &MateTemplate) -> Strand {
    let tx_strand = mate.genomic_blocks[0].strand;
    if mate.reverse_complemented_from_insert {
        match tx_strand {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
        }
    } else {
        tx_strand
    }
}

fn blocks_in_sam_order(blocks: &[TranscriptProjectionBlock]) -> Vec<TranscriptProjectionBlock> {
    let mut out = blocks.to_vec();
    out.sort_by_key(|b| b.genome_start1);
    out
}

fn cigar_from_blocks_and_read_ops(
    mate: &MateTemplate,
    alignment_ops: &[ReadAlignmentOp],
) -> Result<String> {
    let blocks = blocks_in_sam_order(&mate.genomic_blocks);
    let mut ref_cursor = blocks[0].genome_start1;
    let mut block_idx = 0_usize;
    let mut cigar_ops: Vec<(char, u64)> = Vec::new();
    let ops: Vec<ReadAlignmentOp> = if effective_ref_strand(mate) == Strand::Minus {
        alignment_ops.iter().rev().copied().collect()
    } else {
        alignment_ops.to_vec()
    };
    for op in ops {
        match op.op {
            'M' | 'D' => {
                let mut remaining = op.len;
                while remaining > 0 {
                    while block_idx < blocks.len() && ref_cursor > blocks[block_idx].genome_end1 {
                        let intron = blocks[block_idx + 1]
                            .genome_start1
                            .saturating_sub(blocks[block_idx].genome_end1 + 1);
                        if intron > 0 {
                            push_cigar_op(&mut cigar_ops, 'N', intron);
                        }
                        block_idx += 1;
                        ref_cursor = blocks[block_idx].genome_start1;
                    }
                    let block = &blocks[block_idx];
                    let available = block.genome_end1 - ref_cursor + 1;
                    let take = remaining.min(available);
                    push_cigar_op(&mut cigar_ops, op.op, take);
                    ref_cursor += take;
                    remaining -= take;
                }
            }
            'I' => push_cigar_op(&mut cigar_ops, 'I', op.len),
            _ => bail!("unsupported read alignment op '{}'", op.op),
        }
    }
    Ok(cigar_ops
        .into_iter()
        .map(|(op, len)| format!("{len}{op}"))
        .collect::<Vec<_>>()
        .join(""))
}

fn push_cigar_op(ops: &mut Vec<(char, u64)>, op: char, len: u64) {
    if len == 0 {
        return;
    }
    if let Some(last) = ops.last_mut() {
        if last.0 == op {
            last.1 += len;
            return;
        }
    }
    ops.push((op, len));
}
