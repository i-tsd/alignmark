//! GTF record consumption and attribute parsing.

use super::{
    anyhow, bail, claim_id_source, classify_feature, extend_normalized_tags,
    extend_tags_from_slice, gene_like_feature_biotype, is_feature_with_transcript, is_gene_like,
    is_transcript_like, FeatureClass, GenomicInterval, HashMap, PartialGene, PartialTranscript,
    Result, Strand,
};
use anyhow::Context;

// These parser-state maps are updated together for each source record.
#[allow(clippy::too_many_arguments)]
pub(super) fn consume_gtf_line(
    line: &str,
    line_no: usize,
    source_order: usize,
    source_name: &str,
    genes: &mut HashMap<String, PartialGene>,
    transcripts: &mut HashMap<String, PartialTranscript>,
    gene_sources: &mut HashMap<String, String>,
    transcript_sources: &mut HashMap<String, String>,
) -> Result<()> {
    let cols: Vec<&str> = line.split('\t').collect();
    if cols.len() != 9 {
        bail!(
            "GTF line {} has {} columns, expected 9",
            line_no,
            cols.len()
        );
    }

    let chrom = cols[0].to_string();
    let ty = cols[2].to_string();
    let start: u64 = cols[3]
        .parse()
        .with_context(|| format!("invalid GTF start at line {}: {}", line_no, cols[3]))?;
    let end: u64 = cols[4]
        .parse()
        .with_context(|| format!("invalid GTF end at line {}: {}", line_no, cols[4]))?;
    let strand = parse_gtf_strand(cols[6], line_no)?;

    let attrs = parse_attrs(cols[8]);
    let gene_id = attrs.gene_id.clone().or_else(|| attrs.gene.clone());
    let transcript_id = attrs.transcript_id.clone();
    let gene_name = attrs
        .gene_name
        .clone()
        .or_else(|| attrs.gene.clone())
        .or_else(|| gene_id.clone());
    let transcript_name = attrs.transcript_name.clone();
    let gene_biotype = attrs
        .gene_biotype
        .clone()
        .or_else(|| attrs.gene_type.clone())
        .or_else(|| attrs.biotype.clone())
        .or_else(|| gene_like_feature_biotype(&ty));
    let transcript_biotype = attrs
        .transcript_biotype
        .clone()
        .or_else(|| attrs.transcript_type.clone())
        .or_else(|| attrs.biotype.clone())
        .or_else(|| gene_biotype.clone());

    if is_gene_like(&ty) {
        let gene_id = gene_id
            .ok_or_else(|| anyhow!("gene-like record missing gene_id at line {}", line_no))?;
        claim_id_source(gene_sources, &gene_id, source_name, "gene_id")?;
        let g = genes.entry(gene_id.clone()).or_default();
        g.gene_id = gene_id;
        if g.gene_name.is_none() {
            g.gene_name = gene_name;
        }
        if g.biotype.is_none() {
            g.biotype = gene_biotype;
        }
        g.chrom = Some(chrom);
        g.strand = Some(strand);
        g.start = Some(start);
        g.end = Some(end);
        return Ok(());
    }

    if is_transcript_like(&ty) {
        let gene_id = gene_id
            .ok_or_else(|| anyhow!("transcript-like record missing gene_id at line {}", line_no))?;
        let transcript_id = transcript_id.ok_or_else(|| {
            anyhow!(
                "transcript-like record missing transcript_id at line {}",
                line_no
            )
        })?;
        claim_id_source(gene_sources, &gene_id, source_name, "gene_id")?;
        claim_id_source(
            transcript_sources,
            &transcript_id,
            source_name,
            "transcript_id",
        )?;
        let g = genes.entry(gene_id.clone()).or_default();
        g.gene_id = gene_id.clone();
        if g.gene_name.is_none() {
            g.gene_name = gene_name.clone();
        }
        if g.biotype.is_none() {
            g.biotype = gene_biotype.clone();
        }
        if !g.transcript_ids.contains(&transcript_id) {
            g.transcript_ids.push(transcript_id.clone());
        }
        if g.chrom.is_none() {
            g.chrom = Some(chrom.clone());
        }
        if g.strand.is_none() {
            g.strand = Some(strand);
        }
        let t = transcripts.entry(transcript_id.clone()).or_default();
        t.transcript_id = transcript_id;
        if t.source_order.is_none() {
            t.source_order = Some(source_order);
        }
        t.transcript_name = transcript_name;
        t.feature_class = Some(ty);
        if t.biotype.is_none() {
            t.biotype = transcript_biotype;
        }
        extend_tags_from_slice(&mut t.tags, &attrs.tags);
        if t.transcript_support_level.is_none() {
            t.transcript_support_level = attrs.transcript_support_level.clone();
        }
        t.gene_id = gene_id;
        t.chrom = Some(chrom);
        t.strand = Some(strand);
        t.tx_start = Some(start);
        t.tx_end = Some(end);
        return Ok(());
    }

    if is_feature_with_transcript(&ty) {
        let gene_id = gene_id
            .ok_or_else(|| anyhow!("feature '{}' missing gene_id at line {}", ty, line_no))?;
        let transcript_id = transcript_id
            .ok_or_else(|| anyhow!("feature '{}' missing transcript_id at line {}", ty, line_no))?;
        claim_id_source(gene_sources, &gene_id, source_name, "gene_id")?;
        claim_id_source(
            transcript_sources,
            &transcript_id,
            source_name,
            "transcript_id",
        )?;
        let g = genes.entry(gene_id.clone()).or_default();
        g.gene_id = gene_id.clone();
        if g.gene_name.is_none() {
            g.gene_name = gene_name.clone();
        }
        if g.biotype.is_none() {
            g.biotype = gene_biotype.clone();
        }
        if !g.transcript_ids.contains(&transcript_id) {
            g.transcript_ids.push(transcript_id.clone());
        }
        if g.chrom.is_none() {
            g.chrom = Some(chrom.clone());
        }
        if g.strand.is_none() {
            g.strand = Some(strand);
        }
        let t = transcripts.entry(transcript_id.clone()).or_default();
        t.transcript_id = transcript_id;
        if t.source_order.is_none() {
            t.source_order = Some(source_order);
        }
        t.gene_id = gene_id;
        if t.transcript_name.is_none() {
            t.transcript_name = transcript_name;
        }
        if t.feature_class.is_none() {
            t.feature_class = Some("inferred_transcript".to_string());
        }
        if t.biotype.is_none() {
            t.biotype = transcript_biotype;
        }
        extend_tags_from_slice(&mut t.tags, &attrs.tags);
        if t.transcript_support_level.is_none() {
            t.transcript_support_level = attrs.transcript_support_level.clone();
        }
        if t.chrom.is_none() {
            t.chrom = Some(chrom);
        }
        if t.strand.is_none() {
            t.strand = Some(strand);
        }
        t.tx_start = Some(t.tx_start.map_or(start, |old| old.min(start)));
        t.tx_end = Some(t.tx_end.map_or(end, |old| old.max(end)));
        let iv = GenomicInterval { start, end };
        match classify_feature(&ty) {
            FeatureClass::Exon => t.exons.push(iv),
            FeatureClass::Cds => t.cds_parts.push(iv),
            FeatureClass::Utr5 => t.utr5_annotated.push(iv),
            FeatureClass::Utr3 => t.utr3_annotated.push(iv),
            FeatureClass::UtrUnspecified => t.utr_unspecified.push(iv),
            FeatureClass::Other => {}
        }
    }
    Ok(())
}

// GFF3 ingestion needs the same shared parser state as GTF ingestion.
#[allow(clippy::too_many_arguments)]
fn parse_gtf_strand(strand: &str, line_no: usize) -> Result<Strand> {
    match strand {
        "+" => Ok(Strand::Plus),
        "-" => Ok(Strand::Minus),
        other => bail!("unsupported GTF strand '{}' at line {}", other, line_no),
    }
}

#[derive(Debug, Default, Clone)]
struct ParsedAttrs {
    gene_id: Option<String>,
    gene: Option<String>,
    gene_name: Option<String>,
    gene_biotype: Option<String>,
    gene_type: Option<String>,
    transcript_id: Option<String>,
    transcript_name: Option<String>,
    transcript_biotype: Option<String>,
    transcript_type: Option<String>,
    biotype: Option<String>,
    tags: Vec<String>,
    transcript_support_level: Option<String>,
}

fn parse_attrs(raw: &str) -> ParsedAttrs {
    let mut out = ParsedAttrs::default();
    for field in raw.split(';') {
        let field = field.trim();
        if field.is_empty() {
            continue;
        }
        let mut parts = field.splitn(2, char::is_whitespace);
        let key = match parts.next() {
            Some(k) if !k.is_empty() => k,
            _ => continue,
        };
        let value = parts
            .next()
            .map(str::trim)
            .map(|s| s.trim_matches('"'))
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned);
        match key {
            "gene_id" => out.gene_id = value,
            "gene" => out.gene = value,
            "gene_name" => out.gene_name = value,
            "gene_biotype" => out.gene_biotype = value,
            "gene_type" => out.gene_type = value,
            "transcript_id" => out.transcript_id = value,
            "transcript_name" => out.transcript_name = value,
            "transcript_biotype" => out.transcript_biotype = value,
            "transcript_type" => out.transcript_type = value,
            "biotype" => out.biotype = value,
            "tag" => {
                if let Some(v) = value {
                    extend_normalized_tags(&mut out.tags, &v);
                }
            }
            "transcript_support_level" => out.transcript_support_level = value,
            _ => {}
        }
    }
    out
}
