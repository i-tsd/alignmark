//! Conversion of accumulated annotation records into the indexed database.

use super::query::{build_exon_index, build_span_index};
use super::{
    anyhow, bail, normalize_intervals, AnnotationDb, ChromAliasResolver, DerivedCache, GeneRecord,
    GenomicInterval, HashMap, OnceLock, PartialGene, PartialTranscript, Result, Strand,
    TranscriptRecord, TranscriptShellReason, TranscriptShellRecord,
};

pub(super) fn finalize_annotation_db(
    mut genes: HashMap<String, PartialGene>,
    mut transcripts: HashMap<String, PartialTranscript>,
    precompute_regions: bool,
) -> Result<AnnotationDb> {
    let mut gene_records = Vec::new();
    let mut gene_id_to_index = HashMap::new();
    let mut transcript_records = Vec::new();
    let mut transcript_shells = Vec::new();
    let mut transcript_id_to_index = HashMap::new();
    let mut gene_internal_to_index = HashMap::new();

    let mut gene_internal_ids: Vec<String> = genes.keys().cloned().collect();
    gene_internal_ids.sort();
    for gene_internal_id in gene_internal_ids {
        let pg = genes.remove(&gene_internal_id).unwrap();
        let public_gene_id = if pg.gene_id.is_empty() {
            gene_internal_id.clone()
        } else {
            pg.gene_id.clone()
        };
        let gene_index = gene_records.len();
        if gene_id_to_index
            .insert(public_gene_id.clone(), gene_index)
            .is_some()
        {
            bail!(
                "duplicate final gene_id '{}' after annotation normalization",
                public_gene_id
            );
        }
        gene_internal_to_index.insert(gene_internal_id.clone(), gene_index);
        gene_records.push(GeneRecord {
            gene_id: public_gene_id,
            gene_name: pg.gene_name.clone(),
            biotype: pg.biotype.clone(),
            chrom: pg.chrom.clone().unwrap_or_default(),
            strand: pg.strand.unwrap_or(Strand::Plus),
            start: pg.start.unwrap_or(1),
            end: pg.end.unwrap_or(1),
            transcript_indices: Vec::new(),
        });
    }

    let mut transcript_internal_ids: Vec<String> = transcripts.keys().cloned().collect();
    transcript_internal_ids.sort();
    for transcript_internal_id in transcript_internal_ids {
        let pt = transcripts.remove(&transcript_internal_id).unwrap();
        let public_transcript_id = if pt.transcript_id.is_empty() {
            transcript_internal_id.clone()
        } else {
            pt.transcript_id.clone()
        };
        let gene_index = *gene_internal_to_index.get(&pt.gene_id).ok_or_else(|| {
            anyhow!(
                "transcript '{}' references unknown gene '{}'",
                public_transcript_id,
                pt.gene_id
            )
        })?;
        let mut exons = normalize_intervals(pt.exons);
        let cds_parts = normalize_intervals(pt.cds_parts);
        let utr5_annotated = normalize_intervals(pt.utr5_annotated);
        let utr3_annotated = normalize_intervals(pt.utr3_annotated);
        let utr_unspecified = normalize_intervals(pt.utr_unspecified);
        let tx_start = pt.tx_start.unwrap_or_else(|| {
            exons
                .iter()
                .chain(cds_parts.iter())
                .map(|x| x.start)
                .min()
                .unwrap_or(1)
        });
        let tx_end = pt.tx_end.unwrap_or_else(|| {
            exons
                .iter()
                .chain(cds_parts.iter())
                .map(|x| x.end)
                .max()
                .unwrap_or(tx_start)
        });
        let strand = pt.strand.unwrap_or(Strand::Plus);
        let chrom = pt
            .chrom
            .unwrap_or_else(|| gene_records[gene_index].chrom.clone());
        let feature_class = pt
            .feature_class
            .clone()
            .unwrap_or_else(|| "inferred_transcript".to_string());
        let biotype = pt
            .biotype
            .clone()
            .or_else(|| gene_records[gene_index].biotype.clone());
        let source_order = pt.source_order.unwrap_or(usize::MAX);
        let (canonical_priority, canonical_reason) = canonical_priority_from_tags(&pt.tags);
        let is_protein_coding_like = is_protein_coding_like(pt.biotype.as_deref(), &feature_class);

        if exons.is_empty() && !cds_parts.is_empty() {
            exons = cds_parts.clone();
        }
        if exons.is_empty() && feature_allows_span_fallback(&feature_class) && tx_start <= tx_end {
            exons.push(GenomicInterval {
                start: tx_start,
                end: tx_end,
            });
        }

        if exons.is_empty() {
            transcript_shells.push(TranscriptShellRecord {
                transcript_id: public_transcript_id.clone(),
                transcript_name: pt.transcript_name.clone(),
                feature_class,
                biotype,
                source_order,
                gene_index,
                chrom,
                strand,
                tx_start,
                tx_end,
                shell_reason: TranscriptShellReason::NoExon,
            });
            continue;
        }

        exons.sort_by_key(|iv| (iv.start, iv.end));
        let spliced_len: u64 = exons.iter().map(|iv| iv.len()).sum();
        let genomic_span = tx_end.saturating_sub(tx_start) + 1;
        let record = TranscriptRecord {
            transcript_id: public_transcript_id.clone(),
            transcript_name: pt.transcript_name.clone(),
            feature_class,
            biotype,
            source_order,
            gene_index,
            chrom,
            strand,
            tx_start,
            tx_end,
            exons,
            cds_parts,
            utr5_annotated,
            utr3_annotated,
            utr_unspecified,
            spliced_len,
            genomic_span,
            exon_count: 0,
            is_predicted_like: is_predicted_like(&public_transcript_id),
            is_protein_coding_like,
            canonical_priority,
            canonical_reason,
        };
        let mut record = record;
        record.exon_count = record.exons.len() as u32;
        let tx_index = transcript_records.len();
        if transcript_id_to_index
            .insert(public_transcript_id, tx_index)
            .is_some()
        {
            bail!(
                "duplicate final transcript_id '{}' after annotation normalization",
                record.transcript_id
            );
        }
        gene_records[gene_index].transcript_indices.push(tx_index);
        transcript_records.push(record);
    }

    let mut chrom_alias = ChromAliasResolver::new();
    for tx in &transcript_records {
        chrom_alias.register_gtf_seqname(&tx.chrom);
    }
    for shell in &transcript_shells {
        chrom_alias.register_gtf_seqname(&shell.chrom);
    }
    for gene in &gene_records {
        chrom_alias.register_gtf_seqname(&gene.chrom);
    }

    let exon_index_by_chrom = build_exon_index(&transcript_records)?;
    let transcript_span_index_by_chrom = build_span_index(&transcript_records)?;
    let derived = DerivedCache {
        transcript_regions: (0..transcript_records.len())
            .map(|_| OnceLock::new())
            .collect(),
    };

    let db = AnnotationDb {
        genes: gene_records,
        transcripts: transcript_records,
        transcript_shells,
        gene_id_to_index,
        transcript_id_to_index,
        chrom_alias,
        exon_index_by_chrom,
        transcript_span_index_by_chrom,
        derived,
    };

    if precompute_regions {
        db.materialize_all_regions();
    }

    Ok(db)
}

fn feature_allows_span_fallback(feature_class: &str) -> bool {
    matches!(
        feature_class,
        "miRNA_primary_transcript"
            | "transcript_region"
            | "pseudogenic_transcript"
            | "tRNA"
            | "ncRNA"
    )
}
fn canonical_priority_from_tags(tags: &[String]) -> (u8, Option<String>) {
    if tags.iter().any(|tag| tag == "mane_select") {
        return (3, Some("mane_select".to_string()));
    }
    if tags.iter().any(|tag| tag == "ensembl_canonical") {
        return (2, Some("ensembl_canonical".to_string()));
    }
    if let Some(tag) = tags.iter().find(|tag| {
        matches!(tag.as_str(), "canonical" | "refseq_select" | "primary")
            || tag.contains("canonical")
    }) {
        return (1, Some(tag.clone()));
    }
    (0, None)
}

pub(super) fn is_protein_coding_like(biotype: Option<&str>, feature_class: &str) -> bool {
    if let Some(bt) = biotype {
        let bt = bt.to_ascii_lowercase();
        if bt == "protein_coding" || bt == "mrna" || bt == "protein coding" {
            return true;
        }
    }
    feature_class.eq_ignore_ascii_case("mrna")
}

pub(super) fn is_predicted_like(transcript_id: &str) -> bool {
    transcript_id.contains("XR") || transcript_id.contains("XM")
}
