//! Strict and loose GFF3 record decoding.

use super::{
    bail, extend_normalized_tags, gff, nonempty, open_text_reader, GffRecord, ParsedGffAttrs, Path,
    Result, Strand,
};
use anyhow::Context;
use gff::feature::record::Attributes as _;
use std::io::BufRead;

fn parse_gff_strand(strand: gff::feature::record::Strand) -> Result<Strand> {
    match strand {
        gff::feature::record::Strand::Forward => Ok(Strand::Plus),
        gff::feature::record::Strand::Reverse => Ok(Strand::Minus),
        gff::feature::record::Strand::None | gff::feature::record::Strand::Unknown => {
            Ok(Strand::Plus)
        }
    }
}

fn parse_gff_strand_char(raw: &str) -> Result<Strand> {
    match raw {
        "+" => Ok(Strand::Plus),
        "-" => Ok(Strand::Minus),
        "." | "?" => Ok(Strand::Plus),
        _ => bail!("invalid GFF3 strand: {raw}"),
    }
}

pub(super) fn parse_gff_records(path: &Path) -> Result<Vec<GffRecord>> {
    match load_gff_records_strict(path) {
        Ok(records) => Ok(records),
        Err(_strict_err) => load_gff_records_loose(path),
    }
}

fn load_gff_records_strict(path: &Path) -> Result<Vec<GffRecord>> {
    let reader = open_text_reader(path)
        .with_context(|| format!("failed to open GFF3: {}", path.display()))?;
    let mut gff_reader = gff::io::Reader::new(reader);
    let mut records = Vec::new();

    for (i, result) in gff_reader.record_bufs().enumerate() {
        let record = result.with_context(|| format!("failed to parse GFF3 record {}", i + 1))?;
        let ty = String::from_utf8_lossy(record.ty().as_ref()).into_owned();
        let chrom = String::from_utf8_lossy(record.reference_sequence_name().as_ref()).into_owned();
        let start = record.start().get() as u64;
        let end = record.end().get() as u64;
        let strand = parse_gff_strand(record.strand())?;
        let attrs = parse_gff_attrs_from_pairs(record.attributes().iter().map(|result| {
            result
                .map(|(key, value)| (key.as_ref().to_vec(), gff_attr_value_to_string(value)))
                .map_err(anyhow::Error::from)
        }))
        .with_context(|| format!("invalid GFF3 attributes at record {}", i + 1))?;
        records.push(GffRecord {
            source_order: i + 1,
            chrom,
            ty,
            start,
            end,
            strand,
            attrs,
        });
    }

    Ok(records)
}

fn load_gff_records_loose(path: &Path) -> Result<Vec<GffRecord>> {
    let mut reader = open_text_reader(path)
        .with_context(|| format!("failed to open GFF3: {}", path.display()))?;
    let mut line = String::new();
    let mut records = Vec::new();
    let mut source_order = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(['\n', '\n']);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        source_order += 1;
        records.push(parse_gff_record_loose_line(trimmed, source_order)?);
    }

    Ok(records)
}

fn parse_gff_record_loose_line(line: &str, source_order: usize) -> Result<GffRecord> {
    let cols: Vec<&str> = line.split('\t').collect();
    if cols.len() != 9 {
        bail!(
            "failed to parse GFF3 record {}: expected 9 columns, found {}",
            source_order,
            cols.len()
        );
    }

    let chrom = cols[0].to_owned();
    let ty = cols[2].to_owned();
    let start = cols[3]
        .parse::<u64>()
        .with_context(|| format!("failed to parse GFF3 record {} start", source_order))?;
    let end = cols[4]
        .parse::<u64>()
        .with_context(|| format!("failed to parse GFF3 record {} end", source_order))?;
    let strand = parse_gff_strand_char(cols[6])
        .with_context(|| format!("failed to parse GFF3 record {} strand", source_order))?;
    let attrs = parse_gff_attrs_loose(cols[8])
        .with_context(|| format!("invalid GFF3 attributes at record {}", source_order))?;

    Ok(GffRecord {
        source_order,
        chrom,
        ty,
        start,
        end,
        strand,
        attrs,
    })
}

fn parse_gff_attrs_loose(raw: &str) -> Result<ParsedGffAttrs> {
    let mut pairs: Vec<(Vec<u8>, String)> = Vec::new();
    let mut current_key: Option<Vec<u8>> = None;
    let mut current_value = String::new();

    for token in raw.split(';') {
        let token = token.trim();
        if token.is_empty() {
            continue;
        }
        if let Some((key, value)) = token.split_once('=') {
            if let Some(prev_key) = current_key.replace(key.as_bytes().to_vec()) {
                pairs.push((prev_key, std::mem::take(&mut current_value)));
            }
            current_value = value.to_owned();
        } else if current_key.is_some() {
            if !current_value.is_empty() {
                current_value.push_str("; ");
            }
            current_value.push_str(token);
        } else {
            bail!("invalid tag");
        }
    }

    if let Some(prev_key) = current_key {
        pairs.push((prev_key, current_value));
    }

    parse_gff_attrs_from_pairs(pairs.into_iter().map(Ok))
}

fn gff_attr_value_to_string(value: gff::feature::record::attributes::field::Value<'_>) -> String {
    if let Some(s) = value.as_string() {
        return String::from_utf8_lossy(s.as_ref()).into_owned();
    }

    let mut parts = Vec::new();
    for v in value.iter().flatten() {
        parts.push(String::from_utf8_lossy(v.as_ref()).into_owned());
    }
    parts.join(",")
}

fn parse_gff_attrs_from_pairs<I, K>(pairs: I) -> Result<ParsedGffAttrs>
where
    I: IntoIterator<Item = Result<(K, String)>>,
    K: AsRef<[u8]>,
{
    let mut out = ParsedGffAttrs::default();
    for pair in pairs {
        let (key_raw, value) = pair?;
        let key_raw = std::str::from_utf8(key_raw.as_ref())
            .context("GFF3 attribute key is not valid UTF-8")?;
        let key = percent_decode(key_raw);
        match key.as_str() {
            "ID" => out.id = nonempty(value),
            "Name" => out.name = nonempty(value),
            "Parent" => {
                out.parent_ids = value
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToOwned::to_owned)
                    .collect();
            }
            "Derives_from" => out.derives_from = nonempty(value),
            "gene_id" => out.gene_id = nonempty(value),
            "gene" => out.gene = nonempty(value),
            "gene_name" => out.gene_name = nonempty(value),
            "gene_biotype" => out.gene_biotype = nonempty(value),
            "gene_type" => out.gene_type = nonempty(value),
            "transcript_id" => out.transcript_id = nonempty(value),
            "transcript_name" => out.transcript_name = nonempty(value),
            "transcript_biotype" => out.transcript_biotype = nonempty(value),
            "transcript_type" => out.transcript_type = nonempty(value),
            "biotype" => out.biotype = nonempty(value),
            "locus_type" => out.locus_type = nonempty(value),
            "tag" => extend_normalized_tags(&mut out.tags, &value),
            "transcript_support_level" | "tsl" => out.transcript_support_level = nonempty(value),
            _ => {}
        }
    }
    Ok(out)
}

fn percent_decode(src: &str) -> String {
    let bytes = src.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            let h1 = bytes[i + 1];
            let h2 = bytes[i + 2];
            let value = (hex_value(h1), hex_value(h2));
            if let (Some(a), Some(b)) = value {
                out.push((a << 4) | b);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn hex_value(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}
