use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use annotate_lib::types::Strand;
use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use rust_htslib::bam::{self as hts_bam, Read};

pub(crate) type ReferenceBlock = (u64, u64);
pub(crate) type Junction = (u64, u64);
pub(crate) type CigarProjection = (Vec<ReferenceBlock>, Vec<Junction>, u64);

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SamAlignment {
    pub(crate) qname: String,
    pub(crate) mate: String,
    pub(crate) flag: u16,
    pub(crate) rname: String,
    pub(crate) pos1: u64,
    pub(crate) mapq: u8,
    pub(crate) cigar: String,
    pub(crate) unmapped: bool,
    pub(crate) strand: Strand,
    pub(crate) blocks: Vec<ReferenceBlock>,
    pub(crate) junctions: Vec<Junction>,
    pub(crate) ref_end1: u64,
}

impl SamAlignment {
    pub(crate) fn feature_strand(&self) -> Strand {
        if self.mate == "R1" {
            invert_strand(self.strand)
        } else {
            self.strand
        }
    }

    pub(crate) fn is_primary(&self) -> bool {
        self.flag & 0x100 == 0 && self.flag & 0x800 == 0
    }
}

pub(crate) fn validate_mate_filter(mate_filter: Option<&str>, arg_name: &str) -> Result<()> {
    if let Some(mate) = mate_filter {
        if mate != "R1" && mate != "R2" {
            bail!("{arg_name} must be R1 or R2, got {mate}");
        }
    }
    Ok(())
}

pub(crate) fn load_sam_alignments_filtered(
    path: &Path,
    mate_override: Option<&str>,
    mate_filter: Option<&str>,
    strip_rname_suffix: Option<&str>,
) -> Result<Vec<SamAlignment>> {
    if path.extension().is_some_and(|extension| extension == "bam") {
        return load_bam_alignments(path, mate_override, mate_filter, strip_rname_suffix);
    }
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut out = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line?;
        if let Some(aln) =
            parse_sam_alignment_line(&line, mate_override, mate_filter, strip_rname_suffix)?
        {
            out.push(aln);
        }
    }
    Ok(out)
}

pub(crate) fn load_sam_alignments_chunked(
    path: &Path,
    mate_override: Option<&str>,
    strip_rname_suffix: Option<&str>,
    chunk_size: usize,
) -> Result<Vec<SamAlignment>> {
    if path.extension().is_some_and(|extension| extension == "bam") {
        return load_bam_alignments(path, mate_override, None, strip_rname_suffix);
    }
    if path == Path::new("-") {
        let stdin = io::stdin();
        let mut reader = BufReader::new(stdin.lock());
        load_sam_alignments_chunked_from_reader(
            &mut reader,
            mate_override,
            None,
            strip_rname_suffix,
            chunk_size,
        )
    } else {
        let file =
            File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
        let mut reader = BufReader::new(file);
        load_sam_alignments_chunked_from_reader(
            &mut reader,
            mate_override,
            None,
            strip_rname_suffix,
            chunk_size,
        )
    }
}

fn load_bam_alignments(
    path: &Path,
    mate_override: Option<&str>,
    mate_filter: Option<&str>,
    strip_rname_suffix: Option<&str>,
) -> Result<Vec<SamAlignment>> {
    let mut reader = hts_bam::Reader::from_path(path)
        .with_context(|| format!("failed to open {}", path.display()))?;
    let header = reader.header().to_owned();
    let mut alignments = Vec::new();
    for record in reader.records() {
        let record = record?;
        let flag = record.flags();
        let inferred_mate = if flag & 0x40 != 0 { "R1" } else { "R2" };
        if mate_filter.is_some_and(|filter| filter != inferred_mate) {
            continue;
        }
        let mate = mate_override.unwrap_or(inferred_mate).to_string();
        let unmapped = flag & 0x4 != 0 || record.tid() < 0;
        let strand = if flag & 0x10 != 0 {
            Strand::Minus
        } else {
            Strand::Plus
        };
        let (rname, pos1, cigar, blocks, junctions, ref_end1) = if unmapped {
            (
                "*".to_string(),
                0,
                "*".to_string(),
                Vec::new(),
                Vec::new(),
                0,
            )
        } else {
            let rname = String::from_utf8_lossy(header.tid2name(record.tid() as u32)).into_owned();
            let rname = normalize_sam_rname(&rname, strip_rname_suffix);
            let pos1 = record.pos() as u64 + 1;
            let cigar = record.cigar().to_string();
            let (blocks, junctions, ref_end1) = alignment_blocks_from_cigar(pos1, &cigar)?;
            (rname, pos1, cigar, blocks, junctions, ref_end1)
        };
        alignments.push(SamAlignment {
            qname: String::from_utf8_lossy(record.qname()).into_owned(),
            mate,
            flag,
            rname,
            pos1,
            mapq: record.mapq(),
            cigar,
            unmapped,
            strand,
            blocks,
            junctions,
            ref_end1,
        });
    }
    Ok(alignments)
}

fn load_sam_alignments_chunked_from_reader(
    reader: &mut dyn BufRead,
    mate_override: Option<&str>,
    mate_filter: Option<&str>,
    strip_rname_suffix: Option<&str>,
    chunk_size: usize,
) -> Result<Vec<SamAlignment>> {
    let chunk_size = chunk_size.max(1);
    let mut out = Vec::new();
    let mut chunk = Vec::with_capacity(chunk_size);
    for line in reader.lines() {
        chunk.push(line?);
        if chunk.len() >= chunk_size {
            append_parsed_sam_chunk(
                &mut out,
                &chunk,
                mate_override,
                mate_filter,
                strip_rname_suffix,
            )?;
            chunk.clear();
        }
    }
    if !chunk.is_empty() {
        append_parsed_sam_chunk(
            &mut out,
            &chunk,
            mate_override,
            mate_filter,
            strip_rname_suffix,
        )?;
    }
    Ok(out)
}

fn append_parsed_sam_chunk(
    out: &mut Vec<SamAlignment>,
    lines: &[String],
    mate_override: Option<&str>,
    mate_filter: Option<&str>,
    strip_rname_suffix: Option<&str>,
) -> Result<()> {
    let mut parsed = lines
        .par_iter()
        .map(|line| parse_sam_alignment_line(line, mate_override, mate_filter, strip_rname_suffix))
        .collect::<Result<Vec<_>>>()?;
    out.reserve(parsed.len());
    out.extend(parsed.drain(..).flatten());
    Ok(())
}

fn parse_sam_alignment_line(
    line: &str,
    mate_override: Option<&str>,
    mate_filter: Option<&str>,
    strip_rname_suffix: Option<&str>,
) -> Result<Option<SamAlignment>> {
    if line.starts_with('@') || line.trim().is_empty() {
        return Ok(None);
    }
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 11 {
        bail!(
            "SAM alignment has {} fields; expected at least 11",
            fields.len()
        );
    }
    let flag: u16 = fields[1]
        .parse()
        .with_context(|| format!("invalid SAM FLAG {:?}", fields[1]))?;
    let unmapped = flag & 0x4 != 0 || fields[2] == "*" || fields[5] == "*";
    let inferred_mate = if flag & 0x40 != 0 { "R1" } else { "R2" };
    if mate_filter.is_some_and(|filter| filter != inferred_mate) {
        return Ok(None);
    }
    let mate = mate_override
        .map(str::to_string)
        .unwrap_or_else(|| inferred_mate.to_string());
    let strand = if flag & 0x10 != 0 {
        Strand::Minus
    } else {
        Strand::Plus
    };
    let pos1: u64 = fields[3]
        .parse()
        .with_context(|| format!("invalid SAM POS {:?}", fields[3]))?;
    let mapq: u8 = fields[4]
        .parse()
        .with_context(|| format!("invalid SAM MAPQ {:?}", fields[4]))?;
    let (blocks, junctions, ref_end1) = if unmapped {
        (Vec::new(), Vec::new(), pos1)
    } else {
        alignment_blocks_from_cigar(pos1, fields[5])?
    };
    Ok(Some(SamAlignment {
        qname: fields[0].to_string(),
        mate,
        flag,
        rname: normalize_sam_rname(fields[2], strip_rname_suffix),
        pos1,
        mapq,
        cigar: fields[5].to_string(),
        unmapped,
        strand,
        blocks,
        junctions,
        ref_end1,
    }))
}

fn normalize_sam_rname(rname: &str, strip_suffix: Option<&str>) -> String {
    if let Some(suffix) = strip_suffix {
        if !suffix.is_empty() {
            if let Some(stripped) = rname.strip_suffix(suffix) {
                return stripped.to_string();
            }
        }
    }
    rname.to_string()
}

pub(crate) fn alignment_blocks_from_cigar(pos1: u64, cigar: &str) -> Result<CigarProjection> {
    if pos1 == 0 {
        bail!("mapped SAM alignment has zero POS");
    }
    if cigar == "*" || cigar.is_empty() {
        bail!("mapped SAM alignment has missing CIGAR");
    }
    let mut ref_pos = pos1;
    let mut block_start = Some(pos1);
    let mut blocks = Vec::new();
    let mut junctions = Vec::new();
    let mut num = 0_u64;
    let mut have_digits = false;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            have_digits = true;
            num = num
                .checked_mul(10)
                .and_then(|n| n.checked_add(u64::from(b - b'0')))
                .ok_or_else(|| anyhow::anyhow!("CIGAR length overflows u64: {cigar}"))?;
            continue;
        }
        if !have_digits {
            bail!("CIGAR operation has no length in {cigar}");
        }
        if num == 0 {
            bail!("CIGAR operation has zero length in {cigar}");
        }
        match b as char {
            'M' | '=' | 'X' | 'D' => {
                if block_start.is_none() {
                    block_start = Some(ref_pos);
                }
                ref_pos = ref_pos.checked_add(num).ok_or_else(|| {
                    anyhow::anyhow!("CIGAR reference span overflows u64: {cigar}")
                })?;
            }
            'N' => {
                if let Some(start) = block_start.take() {
                    if ref_pos > start {
                        blocks.push((start, ref_pos - 1));
                    }
                }
                let junction_end = ref_pos
                    .checked_add(num - 1)
                    .ok_or_else(|| anyhow::anyhow!("CIGAR junction overflows u64: {cigar}"))?;
                junctions.push((ref_pos, junction_end));
                ref_pos = ref_pos.checked_add(num).ok_or_else(|| {
                    anyhow::anyhow!("CIGAR reference span overflows u64: {cigar}")
                })?;
                block_start = Some(ref_pos);
            }
            'I' | 'S' | 'H' | 'P' => {}
            op => bail!("unsupported CIGAR op {op} in {cigar}"),
        }
        num = 0;
        have_digits = false;
    }
    if have_digits {
        bail!("CIGAR ends with a length and no operation in {cigar}");
    }
    if let Some(start) = block_start {
        if ref_pos > start {
            blocks.push((start, ref_pos - 1));
        }
    }
    Ok((blocks, junctions, ref_pos.saturating_sub(1)))
}

fn invert_strand(strand: Strand) -> Strand {
    match strand {
        Strand::Plus => Strand::Minus,
        Strand::Minus => Strand::Plus,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_spliced_cigar_with_inclusive_junction_coordinates() {
        let (blocks, junctions, end1) = alignment_blocks_from_cigar(101, "5M20N7M").unwrap();
        assert_eq!(blocks, vec![(101, 105), (126, 132)]);
        assert_eq!(junctions, vec![(106, 125)]);
        assert_eq!(end1, 132);
    }
}
