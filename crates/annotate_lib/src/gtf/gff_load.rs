//! Two-pass GFF3 parent resolution and inferred transcript construction.

use super::{
    anyhow, claim_id_source, classify_feature, extend_tags_from_slice, gene_like_feature_biotype,
    is_feature_with_transcript, is_gene_like, is_transcript_like, FeatureClass, GenomicInterval,
    Gff3IngestSummary, GffAliasRegistry, GffRecord, HashMap, PartialGene, PartialTranscript,
    ResolvedParent, Result,
};

pub(super) fn consume_gff_record_pass1(
    record: &GffRecord,
    source_name: &str,
    genes: &mut HashMap<String, PartialGene>,
    transcripts: &mut HashMap<String, PartialTranscript>,
    gene_sources: &mut HashMap<String, String>,
    transcript_sources: &mut HashMap<String, String>,
    aliases: &mut GffAliasRegistry,
    summary: Option<&mut Gff3IngestSummary>,
) -> Result<()> {
    let mut summary = summary;
    let gene_public_id = record
        .attrs
        .gene_id
        .clone()
        .or_else(|| record.attrs.gene.clone())
        .or_else(|| record.attrs.id.clone())
        .or_else(|| record.attrs.name.clone());
    let gene_name = record
        .attrs
        .gene_name
        .clone()
        .or_else(|| record.attrs.gene.clone())
        .or_else(|| record.attrs.name.clone())
        .or_else(|| gene_public_id.clone());
    let transcript_name = record
        .attrs
        .transcript_name
        .clone()
        .or_else(|| record.attrs.name.clone());
    let transcript_public_id = record
        .attrs
        .transcript_id
        .clone()
        .or_else(|| record.attrs.id.clone());
    let gene_biotype = record
        .attrs
        .gene_biotype
        .clone()
        .or_else(|| record.attrs.gene_type.clone())
        .or_else(|| record.attrs.locus_type.clone())
        .or_else(|| record.attrs.biotype.clone())
        .or_else(|| gene_like_feature_biotype(&record.ty));
    let transcript_biotype = record
        .attrs
        .transcript_biotype
        .clone()
        .or_else(|| record.attrs.transcript_type.clone())
        .or_else(|| record.attrs.biotype.clone())
        .or_else(|| record.attrs.locus_type.clone())
        .or_else(|| gene_biotype.clone());

    if is_gene_like(&record.ty) {
        if let Some(stats) = summary.as_mut() {
            stats.gene_like_count += 1;
        }
        let gene_internal_id = record
            .attrs
            .id
            .clone()
            .or_else(|| gene_public_id.clone())
            .ok_or_else(|| anyhow!("gene-like GFF3 record missing ID/Name"))?;
        let gene_public_id = gene_public_id.unwrap_or_else(|| gene_internal_id.clone());
        claim_id_source(gene_sources, &gene_public_id, source_name, "gene_id")?;
        let g = genes.entry(gene_internal_id.clone()).or_default();
        g.internal_id = gene_internal_id.clone();
        if g.gene_id.is_empty() {
            g.gene_id = gene_public_id.clone();
        }
        if g.gene_name.is_none() {
            g.gene_name = gene_name;
        }
        if g.biotype.is_none() {
            g.biotype = gene_biotype;
        }
        g.chrom = Some(record.chrom.clone());
        g.strand = Some(record.strand);
        g.start = Some(record.start);
        g.end = Some(record.end);
        if let Some(stats) = summary.as_mut() {
            let registration = register_gff_alias(
                aliases,
                AliasKind::Gene,
                record.attrs.gene_id.as_deref(),
                &gene_internal_id,
            );
            apply_alias_registration(stats, AliasKind::Gene, registration);
            let registration = register_gff_alias(
                aliases,
                AliasKind::Gene,
                record.attrs.gene.as_deref(),
                &gene_internal_id,
            );
            apply_alias_registration(stats, AliasKind::Gene, registration);
        } else {
            register_gff_alias(
                aliases,
                AliasKind::Gene,
                record.attrs.gene_id.as_deref(),
                &gene_internal_id,
            );
            register_gff_alias(
                aliases,
                AliasKind::Gene,
                record.attrs.gene.as_deref(),
                &gene_internal_id,
            );
        }
        return Ok(());
    }

    if is_transcript_like(&record.ty) {
        if let Some(stats) = summary.as_mut() {
            stats.transcript_like_count += 1;
        }
        let transcript_internal_id = record
            .attrs
            .id
            .clone()
            .or_else(|| transcript_public_id.clone())
            .ok_or_else(|| anyhow!("transcript-like GFF3 record missing ID"))?;
        let transcript_public_id =
            transcript_public_id.unwrap_or_else(|| transcript_internal_id.clone());
        let gene_internal_id = resolve_gff_gene_internal_id(record, genes, aliases)
            .ok_or_else(|| anyhow!("transcript-like GFF3 record missing parent gene"))?;
        let gene_public_id = gene_public_id.unwrap_or_else(|| gene_internal_id.clone());
        claim_id_source(gene_sources, &gene_public_id, source_name, "gene_id")?;
        claim_id_source(
            transcript_sources,
            &transcript_public_id,
            source_name,
            "transcript_id",
        )?;
        let g = genes.entry(gene_internal_id.clone()).or_default();
        g.internal_id = gene_internal_id.clone();
        if g.gene_id.is_empty() {
            g.gene_id = gene_public_id.clone();
        }
        if g.gene_name.is_none() {
            g.gene_name = gene_name.clone();
        }
        if g.biotype.is_none() {
            g.biotype = gene_biotype.clone();
        }
        if g.chrom.is_none() {
            g.chrom = Some(record.chrom.clone());
        }
        if g.strand.is_none() {
            g.strand = Some(record.strand);
        }
        g.start = Some(g.start.map_or(record.start, |old| old.min(record.start)));
        g.end = Some(g.end.map_or(record.end, |old| old.max(record.end)));
        if !g.transcript_ids.contains(&transcript_internal_id) {
            g.transcript_ids.push(transcript_internal_id.clone());
        }

        let t = transcripts
            .entry(transcript_internal_id.clone())
            .or_default();
        t.internal_id = transcript_internal_id.clone();
        if t.transcript_id.is_empty() {
            t.transcript_id = transcript_public_id.clone();
        }
        if t.source_order.is_none() {
            t.source_order = Some(record.source_order);
        }
        if t.transcript_name.is_none() {
            t.transcript_name = transcript_name;
        }
        t.feature_class = Some(record.ty.clone());
        if t.biotype.is_none() {
            t.biotype = transcript_biotype;
        }
        extend_tags_from_slice(&mut t.tags, &record.attrs.tags);
        if t.transcript_support_level.is_none() {
            t.transcript_support_level = record.attrs.transcript_support_level.clone();
        }
        t.gene_id = gene_internal_id;
        t.chrom = Some(record.chrom.clone());
        t.strand = Some(record.strand);
        t.tx_start = Some(record.start);
        t.tx_end = Some(record.end);
        if let Some(stats) = summary.as_mut() {
            let registration = register_gff_alias(
                aliases,
                AliasKind::Transcript,
                record.attrs.transcript_id.as_deref(),
                &transcript_internal_id,
            );
            apply_alias_registration(stats, AliasKind::Transcript, registration);
        } else {
            register_gff_alias(
                aliases,
                AliasKind::Transcript,
                record.attrs.transcript_id.as_deref(),
                &transcript_internal_id,
            );
        }
    }

    Ok(())
}

// The second pass resolves feature parents against the pass-one alias registry.
#[allow(clippy::too_many_arguments)]
pub(super) fn consume_gff_record_pass2(
    record: &GffRecord,
    source_name: &str,
    genes: &mut HashMap<String, PartialGene>,
    transcripts: &mut HashMap<String, PartialTranscript>,
    gene_sources: &mut HashMap<String, String>,
    transcript_sources: &mut HashMap<String, String>,
    aliases: &GffAliasRegistry,
    summary: Option<&mut Gff3IngestSummary>,
) -> Result<()> {
    if !is_feature_with_transcript(&record.ty) {
        return Ok(());
    }

    let iv = GenomicInterval {
        start: record.start,
        end: record.end,
    };

    let mut summary = summary;
    if let Some(stats) = summary.as_mut() {
        if !record.attrs.parent_ids.is_empty() {
            stats.feature_with_parent_count += 1;
            stats.parent_edge_count += record.attrs.parent_ids.len();
        }
    }

    for parent_id in &record.attrs.parent_ids {
        let transcript_internal_id =
            match resolve_gff_parent(parent_id, genes, transcripts, aliases) {
                Some(ResolvedParent::TranscriptDirect(tx_id)) => {
                    if let Some(stats) = summary.as_mut() {
                        stats.resolved_direct_transcript_count += 1;
                    }
                    tx_id
                }
                Some(ResolvedParent::TranscriptAlias(tx_id)) => {
                    if let Some(stats) = summary.as_mut() {
                        stats.resolved_via_transcript_alias_count += 1;
                    }
                    tx_id
                }
                Some(ResolvedParent::GeneDirect(gene_id)) => {
                    if let Some(stats) = summary.as_mut() {
                        stats.resolved_direct_gene_count += 1;
                    }
                    let (tx_id, created_new) = ensure_inferred_transcript_for_gene(
                        &gene_id,
                        record,
                        source_name,
                        genes,
                        transcripts,
                        gene_sources,
                        transcript_sources,
                    )?;
                    if created_new {
                        if let Some(stats) = summary.as_mut() {
                            stats.inferred_transcript_count += 1;
                        }
                    }
                    tx_id
                }
                Some(ResolvedParent::GeneAlias(gene_id)) => {
                    if let Some(stats) = summary.as_mut() {
                        stats.resolved_via_gene_alias_count += 1;
                    }
                    let (tx_id, created_new) = ensure_inferred_transcript_for_gene(
                        &gene_id,
                        record,
                        source_name,
                        genes,
                        transcripts,
                        gene_sources,
                        transcript_sources,
                    )?;
                    if created_new {
                        if let Some(stats) = summary.as_mut() {
                            stats.inferred_transcript_count += 1;
                        }
                    }
                    tx_id
                }
                None => {
                    if let Some(stats) = summary.as_mut() {
                        stats.unresolved_parent_count += 1;
                    }
                    continue;
                }
            };

        let gene_internal_id = transcripts
            .get(&transcript_internal_id)
            .map(|t| t.gene_id.clone())
            .ok_or_else(|| {
                anyhow!(
                    "segment references unknown transcript '{}'",
                    transcript_internal_id
                )
            })?;

        let gene_public_id = genes
            .get(&gene_internal_id)
            .map(|g| g.gene_id.clone())
            .unwrap_or_else(|| gene_internal_id.clone());
        let transcript_public_id = transcripts
            .get(&transcript_internal_id)
            .map(|t| t.transcript_id.clone())
            .unwrap_or_else(|| transcript_internal_id.clone());

        claim_id_source(gene_sources, &gene_public_id, source_name, "gene_id")?;
        claim_id_source(
            transcript_sources,
            &transcript_public_id,
            source_name,
            "transcript_id",
        )?;
        let g = genes.entry(gene_internal_id.clone()).or_default();
        g.internal_id = gene_internal_id.clone();
        if g.gene_id.is_empty() {
            g.gene_id = gene_public_id;
        }
        if g.chrom.is_none() {
            g.chrom = Some(record.chrom.clone());
        }
        if g.strand.is_none() {
            g.strand = Some(record.strand);
        }
        g.start = Some(g.start.map_or(record.start, |old| old.min(record.start)));
        g.end = Some(g.end.map_or(record.end, |old| old.max(record.end)));
        if !g.transcript_ids.contains(&transcript_internal_id) {
            g.transcript_ids.push(transcript_internal_id.clone());
        }

        let t = transcripts
            .entry(transcript_internal_id.clone())
            .or_default();
        t.internal_id = transcript_internal_id.clone();
        if t.transcript_id.is_empty() {
            t.transcript_id = transcript_public_id;
        }
        if t.source_order.is_none() {
            t.source_order = Some(record.source_order);
        }
        if t.feature_class.is_none() {
            t.feature_class = Some("inferred_transcript".to_string());
        }
        extend_tags_from_slice(&mut t.tags, &record.attrs.tags);
        if t.transcript_support_level.is_none() {
            t.transcript_support_level = record.attrs.transcript_support_level.clone();
        }
        if t.chrom.is_none() {
            t.chrom = Some(record.chrom.clone());
        }
        if t.strand.is_none() {
            t.strand = Some(record.strand);
        }
        t.tx_start = Some(t.tx_start.map_or(record.start, |old| old.min(record.start)));
        t.tx_end = Some(t.tx_end.map_or(record.end, |old| old.max(record.end)));
        match classify_feature(&record.ty) {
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AliasKind {
    Gene,
    Transcript,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct AliasRegistration {
    inserted: bool,
    conflict: bool,
}

fn apply_alias_registration(
    stats: &mut Gff3IngestSummary,
    kind: AliasKind,
    registration: AliasRegistration,
) {
    if registration.inserted {
        match kind {
            AliasKind::Gene => stats.gene_alias_count += 1,
            AliasKind::Transcript => stats.transcript_alias_count += 1,
        }
    }
    if registration.conflict {
        stats.alias_conflict_count += 1;
    }
}

fn register_gff_alias(
    aliases: &mut GffAliasRegistry,
    kind: AliasKind,
    alias: Option<&str>,
    internal_id: &str,
) -> AliasRegistration {
    let Some(alias) = alias.filter(|alias| !alias.is_empty() && *alias != internal_id) else {
        return AliasRegistration {
            inserted: false,
            conflict: false,
        };
    };
    let map = match kind {
        AliasKind::Gene => &mut aliases.gene_alias_to_internal,
        AliasKind::Transcript => &mut aliases.transcript_alias_to_internal,
    };
    match map.get(alias) {
        Some(existing) if existing == internal_id => AliasRegistration {
            inserted: false,
            conflict: false,
        },
        Some(_) => AliasRegistration {
            inserted: false,
            conflict: true,
        },
        None => {
            map.insert(alias.to_string(), internal_id.to_string());
            AliasRegistration {
                inserted: true,
                conflict: false,
            }
        }
    }
}

fn resolve_gff_gene_internal_id(
    record: &GffRecord,
    genes: &HashMap<String, PartialGene>,
    aliases: &GffAliasRegistry,
) -> Option<String> {
    if let Some(parent_id) = record.attrs.parent_ids.first() {
        if genes.contains_key(parent_id) {
            return Some(parent_id.clone());
        }
        if let Some(internal_id) = aliases.gene_alias_to_internal.get(parent_id) {
            return Some(internal_id.clone());
        }
        return Some(parent_id.clone());
    }
    for candidate in [
        record.attrs.gene_id.as_deref(),
        record.attrs.gene.as_deref(),
    ] {
        let Some(candidate) = candidate.filter(|s| !s.is_empty()) else {
            continue;
        };
        if genes.contains_key(candidate) {
            return Some(candidate.to_string());
        }
        if let Some(internal_id) = aliases.gene_alias_to_internal.get(candidate) {
            return Some(internal_id.clone());
        }
        return Some(candidate.to_string());
    }
    None
}

fn resolve_gff_parent(
    parent_id: &str,
    genes: &HashMap<String, PartialGene>,
    transcripts: &HashMap<String, PartialTranscript>,
    aliases: &GffAliasRegistry,
) -> Option<ResolvedParent> {
    if transcripts.contains_key(parent_id) {
        return Some(ResolvedParent::TranscriptDirect(parent_id.to_string()));
    }
    if let Some(internal_id) = aliases.transcript_alias_to_internal.get(parent_id) {
        return Some(ResolvedParent::TranscriptAlias(internal_id.clone()));
    }
    if genes.contains_key(parent_id) {
        return Some(ResolvedParent::GeneDirect(parent_id.to_string()));
    }
    if let Some(internal_id) = aliases.gene_alias_to_internal.get(parent_id) {
        return Some(ResolvedParent::GeneAlias(internal_id.clone()));
    }
    None
}

fn ensure_inferred_transcript_for_gene(
    gene_internal_id: &str,
    record: &GffRecord,
    source_name: &str,
    genes: &mut HashMap<String, PartialGene>,
    transcripts: &mut HashMap<String, PartialTranscript>,
    gene_sources: &mut HashMap<String, String>,
    transcript_sources: &mut HashMap<String, String>,
) -> Result<(String, bool)> {
    let inferred_id = format!("{}::__GFF_INFERRED_TX__", gene_internal_id);
    let gene_public_id = genes
        .get(gene_internal_id)
        .map(|g| g.gene_id.clone())
        .filter(|id| !id.is_empty())
        .unwrap_or_else(|| gene_internal_id.to_string());
    claim_id_source(gene_sources, &gene_public_id, source_name, "gene_id")?;
    claim_id_source(
        transcript_sources,
        &inferred_id,
        source_name,
        "transcript_id",
    )?;
    let g = genes.entry(gene_internal_id.to_string()).or_default();
    g.internal_id = gene_internal_id.to_string();
    if g.gene_id.is_empty() {
        g.gene_id = gene_public_id;
    }
    if g.chrom.is_none() {
        g.chrom = Some(record.chrom.clone());
    }
    if g.strand.is_none() {
        g.strand = Some(record.strand);
    }
    g.start = Some(g.start.map_or(record.start, |old| old.min(record.start)));
    g.end = Some(g.end.map_or(record.end, |old| old.max(record.end)));
    if !g.transcript_ids.contains(&inferred_id) {
        g.transcript_ids.push(inferred_id.clone());
    }

    let created_new = !transcripts.contains_key(&inferred_id);
    let t = transcripts.entry(inferred_id.clone()).or_default();
    t.internal_id = inferred_id.clone();
    if t.transcript_id.is_empty() {
        t.transcript_id = inferred_id.clone();
    }
    if t.source_order.is_none() {
        t.source_order = Some(record.source_order);
    }
    if t.feature_class.is_none() {
        t.feature_class = Some("inferred_transcript".to_string());
    }
    extend_tags_from_slice(&mut t.tags, &record.attrs.tags);
    if t.transcript_support_level.is_none() {
        t.transcript_support_level = record.attrs.transcript_support_level.clone();
    }
    t.gene_id = gene_internal_id.to_string();
    if t.chrom.is_none() {
        t.chrom = Some(record.chrom.clone());
    }
    if t.strand.is_none() {
        t.strand = Some(record.strand);
    }
    t.tx_start = Some(t.tx_start.map_or(record.start, |old| old.min(record.start)));
    t.tx_end = Some(t.tx_end.map_or(record.end, |old| old.max(record.end)));
    Ok((inferred_id, created_new))
}
