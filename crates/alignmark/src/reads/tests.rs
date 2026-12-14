use super::*;
use crate::quality::ReadAlignmentOp;

use crate::molecule::InsertTemplate;

fn converted_for_spliced_insert() -> ConvertedInsert {
    ConvertedInsert::without_conversion(InsertTemplate {
        transcript_index: 0,
        transcript_id: "tx".to_string(),
        isoform_id: "mature".to_string(),
        tx_start0: 0,
        tx_end0: 10,
        genomic_blocks: vec![
            TranscriptProjectionBlock {
                tx_start0: 0,
                tx_end0: 5,
                chrom: "chr1".to_string(),
                genome_start1: 1,
                genome_end1: 5,
                strand: Strand::Plus,
                exon_index: 0,
            },
            TranscriptProjectionBlock {
                tx_start0: 5,
                tx_end0: 10,
                chrom: "chr1".to_string(),
                genome_start1: 11,
                genome_end1: 15,
                strand: Strand::Plus,
                exon_index: 1,
            },
        ],
        sequence: b"ACGTATTGCA".to_vec(),
        covered_sites: Vec::new(),
    })
}

#[test]
fn extracts_r2_and_truth_cigar_across_exon() -> Result<()> {
    let converted = converted_for_spliced_insert();
    let mates = extract_mates(
        &converted,
        1,
        "none",
        ReadGeometry {
            layout: LibraryLayout::R2Only,
            read_len: 8,
        },
    )?;
    assert_eq!(mates.len(), 1);
    assert_eq!(mates[0].sequence, b"ACGTATTG");
    let rec = build_truth_sam_record(&mates[0], b"IIIIIIII", false)?;
    assert_eq!(rec.cigar, "5M5N3M");
    assert_eq!(rec.pos1, 1);
    Ok(())
}

#[test]
fn paired_end_r1_is_reverse_complement_of_insert_tail() -> Result<()> {
    let converted = converted_for_spliced_insert();
    let mates = extract_mates(
        &converted,
        7,
        "none",
        ReadGeometry {
            layout: LibraryLayout::PairedEnd,
            read_len: 4,
        },
    )?;
    assert_eq!(mates.len(), 2);
    assert_eq!(mates[0].role, MateRole::R1);
    assert_eq!(mates[0].sequence, b"TGCA");
    assert_eq!(mates[1].role, MateRole::R2);
    assert_eq!(mates[1].sequence, b"ACGT");
    Ok(())
}

#[test]
fn paired_truth_sam_records_have_mate_fields() -> Result<()> {
    let converted = converted_for_spliced_insert();
    let mates = extract_mates(
        &converted,
        7,
        "none",
        ReadGeometry {
            layout: LibraryLayout::PairedEnd,
            read_len: 4,
        },
    )?;
    let records = build_truth_sam_records(&mates, &[b"IIII".to_vec(), b"JJJJ".to_vec()], true)?;
    assert_eq!(records.len(), 2);
    assert_eq!(records[0].qname, records[1].qname);
    assert_eq!(records[0].flag, 83);
    assert_eq!(records[0].rname, "chr1");
    assert_eq!(records[0].pos1, 12);
    assert_eq!(records[0].cigar, "4M");
    assert_eq!(records[0].rnext, "=");
    assert_eq!(records[0].pnext, 1);
    assert_eq!(records[0].tlen, -15);

    assert_eq!(records[1].flag, 163);
    assert_eq!(records[1].pos1, 1);
    assert_eq!(records[1].pnext, 12);
    assert_eq!(records[1].tlen, 15);
    Ok(())
}

#[test]
fn truth_sam_orients_observed_bases_qualities_and_indels_together() -> Result<()> {
    // Two 3-base exons at 11..13 and 18..20. The asymmetric error
    // plan is expressed in FASTQ order, independently of genomic strand.
    for strand in [Strand::Plus, Strand::Minus] {
        for rc in [false, true] {
            let mut blocks = vec![
                TranscriptProjectionBlock {
                    tx_start0: 0,
                    tx_end0: 3,
                    chrom: "chr1".into(),
                    genome_start1: 11,
                    genome_end1: 13,
                    strand,
                    exon_index: 0,
                },
                TranscriptProjectionBlock {
                    tx_start0: 3,
                    tx_end0: 6,
                    chrom: "chr1".into(),
                    genome_start1: 18,
                    genome_end1: 20,
                    strand,
                    exon_index: 1,
                },
            ];
            if strand == Strand::Minus {
                blocks[0].tx_start0 = 3;
                blocks[0].tx_end0 = 6;
                blocks[1].tx_start0 = 0;
                blocks[1].tx_end0 = 3;
                blocks.reverse();
            }
            let mate = MateTemplate {
                role: if rc { MateRole::R1 } else { MateRole::R2 },
                name: "orientation".into(),
                transcript_id: "tx".into(),
                isoform_id: "mature".into(),
                sequence: b"ACGTAC".to_vec(),
                insert_start0: 0,
                insert_end0: 6,
                tx_start0: 0,
                tx_end0: 6,
                genomic_blocks: blocks,
                reverse_complemented_from_insert: rc,
            };
            let ops = vec![
                ReadAlignmentOp { op: 'M', len: 1 },
                ReadAlignmentOp { op: 'I', len: 1 },
                ReadAlignmentOp { op: 'M', len: 2 },
                ReadAlignmentOp { op: 'D', len: 1 },
                ReadAlignmentOp { op: 'M', len: 2 },
            ];
            let records = build_truth_sam_records_with_observations(
                &[mate],
                &[b"ACGATC".to_vec()],
                &[ops],
                &[b"123456".to_vec()],
                false,
            )?;
            let rec = &records[0];
            let reverse = (strand == Strand::Minus) != rc;
            assert_eq!(rec.flag & 16 != 0, reverse);
            assert_eq!(rec.pos1, 11);
            assert_eq!(rec.seq, if reverse { "GATCGT" } else { "ACGATC" });
            assert_eq!(rec.qual, if reverse { "654321" } else { "123456" });
            assert_eq!(
                rec.cigar,
                if reverse {
                    "2M1D4N2M1I1M"
                } else {
                    "1M1I2M4N1D2M"
                }
            );
        }
    }
    Ok(())
}

#[test]
fn truth_sam_cigar_includes_indels() -> Result<()> {
    let converted = converted_for_spliced_insert();
    let mates = extract_mates(
        &converted,
        1,
        "none",
        ReadGeometry {
            layout: LibraryLayout::R2Only,
            read_len: 4,
        },
    )?;
    let records = build_truth_sam_records_with_observations(
        &mates,
        &[b"ACTT".to_vec()],
        &[vec![
            ReadAlignmentOp { op: 'M', len: 1 },
            ReadAlignmentOp { op: 'I', len: 1 },
            ReadAlignmentOp { op: 'M', len: 1 },
            ReadAlignmentOp { op: 'D', len: 1 },
            ReadAlignmentOp { op: 'M', len: 1 },
        ]],
        &[b"IIII".to_vec()],
        false,
    )?;
    assert_eq!(records[0].cigar, "1M1I1M1D1M");
    assert_eq!(records[0].seq, "ACTT");
    Ok(())
}
