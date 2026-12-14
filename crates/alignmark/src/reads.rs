//! Read geometry, sequence materialization, and shared error realizations.

use truth_sam::sam_qname;
mod truth_sam;
pub use truth_sam::{
    build_truth_sam_record, build_truth_sam_records, build_truth_sam_records_with_observations,
    build_truth_sam_records_with_sequences,
};

use std::cmp::{max, min};

use annotate_lib::strand::reverse_complement;
use annotate_lib::types::Strand;
use anyhow::{bail, Result};
use serde::Serialize;

use crate::fastq::FastqRecord;
use crate::molecule::{
    ConversionEvent, ConvertedInsert, CoveredSiteTruth, ModificationState, MoleculeBatchRecord,
};
use crate::quality::{
    apply_errors_with_reference_plan, ArtLikeIndelModel, ArtQualityProfile, SequencedRead,
    SequencingErrorEvent, SequencingErrorPlan,
};
use crate::transcript::TranscriptProjectionBlock;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MateRole {
    R1,
    R2,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum LibraryLayout {
    R2Only,
    PairedEnd,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct ReadGeometry {
    pub layout: LibraryLayout,
    pub read_len: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SequencingErrorVariant {
    pub output_suffix: Option<String>,
    pub substitution_rate: Option<f64>,
}

impl SequencingErrorVariant {
    pub fn art_profile() -> Self {
        Self {
            output_suffix: None,
            substitution_rate: None,
        }
    }

    pub fn fixed(output_suffix: impl Into<String>, substitution_rate: f64) -> Self {
        Self {
            output_suffix: Some(output_suffix.into()),
            substitution_rate: Some(substitution_rate),
        }
    }

    pub fn output_name(&self, conversion_name: &str) -> String {
        match &self.output_suffix {
            Some(suffix) => format!("{conversion_name}.{suffix}"),
            None => conversion_name.to_string(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct MateTemplate {
    pub role: MateRole,
    pub name: String,
    pub transcript_id: String,
    pub isoform_id: String,
    pub sequence: Vec<u8>,
    pub insert_start0: u64,
    pub insert_end0: u64,
    pub tx_start0: u64,
    pub tx_end0: u64,
    pub genomic_blocks: Vec<TranscriptProjectionBlock>,
    pub reverse_complemented_from_insert: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct MateTruthSamRecord {
    pub qname: String,
    pub flag: u16,
    pub rname: String,
    pub pos1: u64,
    pub mapq: u8,
    pub cigar: String,
    pub rnext: String,
    pub pnext: u64,
    pub tlen: i64,
    pub seq: String,
    pub qual: String,
    pub tags: Vec<(String, String)>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ConversionReadOutput {
    pub output_name: String,
    pub mate: MateTemplate,
    pub sequenced: SequencedRead,
    pub fastq: FastqRecord,
    pub truth_sam: MateTruthSamRecord,
    pub conversion_events: Vec<ConversionEvent>,
    pub covered_sites: Vec<CoveredSiteTruth>,
    pub sequencing_errors: Vec<SequencingErrorEvent>,
}

impl MateTruthSamRecord {
    pub fn to_sam_line(&self) -> String {
        let mut fields = vec![
            self.qname.clone(),
            self.flag.to_string(),
            self.rname.clone(),
            self.pos1.to_string(),
            self.mapq.to_string(),
            self.cigar.clone(),
            self.rnext.clone(),
            self.pnext.to_string(),
            self.tlen.to_string(),
            self.seq.clone(),
            self.qual.clone(),
        ];
        fields.extend(
            self.tags
                .iter()
                .map(|(tag, value)| format!("{tag}:{value}")),
        );
        fields.join("\t")
    }
}

pub fn extract_mates(
    converted: &ConvertedInsert,
    molecule_id: u64,
    output_name: &str,
    geometry: ReadGeometry,
) -> Result<Vec<MateTemplate>> {
    if geometry.read_len == 0 {
        bail!("read length must be positive");
    }
    if converted.sequence.is_empty() {
        bail!("cannot extract reads from an empty insert");
    }
    let mut out = Vec::new();
    if matches!(geometry.layout, LibraryLayout::PairedEnd) {
        out.push(extract_one_mate(
            converted,
            molecule_id,
            output_name,
            MateRole::R1,
            geometry.read_len,
        )?);
    }
    out.push(extract_one_mate(
        converted,
        molecule_id,
        output_name,
        MateRole::R2,
        geometry.read_len,
    )?);
    Ok(out)
}

pub fn materialize_molecule_reads(
    record: &MoleculeBatchRecord,
    geometry: ReadGeometry,
    qprof_r1: &ArtQualityProfile,
    qprof_r2: &ArtQualityProfile,
    rng: &mut crate::rng::AlignmarkRng,
) -> Result<Vec<ConversionReadOutput>> {
    materialize_molecule_reads_with_errors(
        record,
        geometry,
        qprof_r1,
        qprof_r2,
        ArtLikeIndelModel::default(),
        ArtLikeIndelModel::default(),
        rng,
    )
}

pub fn materialize_molecule_reads_with_errors(
    record: &MoleculeBatchRecord,
    geometry: ReadGeometry,
    qprof_r1: &ArtQualityProfile,
    qprof_r2: &ArtQualityProfile,
    indel_r1: ArtLikeIndelModel,
    indel_r2: ArtLikeIndelModel,
    rng: &mut crate::rng::AlignmarkRng,
) -> Result<Vec<ConversionReadOutput>> {
    materialize_molecule_reads_with_error_variants(
        record,
        geometry,
        (qprof_r1, qprof_r2),
        (indel_r1, indel_r2),
        &[SequencingErrorVariant::art_profile()],
        rng,
    )
}

pub fn materialize_molecule_reads_with_error_variants(
    record: &MoleculeBatchRecord,
    geometry: ReadGeometry,
    profiles: (&ArtQualityProfile, &ArtQualityProfile),
    indel_models: (ArtLikeIndelModel, ArtLikeIndelModel),
    error_variants: &[SequencingErrorVariant],
    rng: &mut crate::rng::AlignmarkRng,
) -> Result<Vec<ConversionReadOutput>> {
    let (qprof_r1, qprof_r2) = profiles;
    let (indel_r1, indel_r2) = indel_models;
    let paired = matches!(geometry.layout, LibraryLayout::PairedEnd);
    let mut out = Vec::new();
    let reference_insert = ConvertedInsert::without_conversion(record.template.clone());
    let reference_mates =
        extract_mates(&reference_insert, record.molecule_id, "reference", geometry)?;
    let mut shared_plans = Vec::with_capacity(reference_mates.len());
    for mate in &reference_mates {
        let profile = match mate.role {
            MateRole::R1 => qprof_r1,
            MateRole::R2 => qprof_r2,
        };
        let indel_model = match mate.role {
            MateRole::R1 => indel_r1,
            MateRole::R2 => indel_r2,
        };
        shared_plans.push((
            mate.sequence.clone(),
            SequencingErrorPlan::sample(mate.sequence.len(), profile, indel_model, rng)?,
        ));
    }
    for conversion_output in &record.outputs {
        for error_variant in error_variants {
            let output_name = error_variant.output_name(&conversion_output.output_name);
            let mates = extract_mates(
                &conversion_output.converted,
                record.molecule_id,
                &output_name,
                geometry,
            )?;
            let mut materialized = Vec::with_capacity(mates.len());
            let mut qualities = Vec::with_capacity(mates.len());
            for (mate, (reference_sequence, plan)) in mates.into_iter().zip(&shared_plans) {
                let sequenced = apply_errors_with_reference_plan(
                    &mate.sequence,
                    reference_sequence,
                    plan,
                    error_variant.substitution_rate,
                )?;
                let fastq = FastqRecord::new(
                    sam_qname(&mate, paired),
                    sequenced.sequence.clone(),
                    sequenced.qualities.clone(),
                );
                qualities.push(sequenced.qualities.clone());
                materialized.push((mate, sequenced, fastq));
            }
            let truth_sams = build_truth_sam_records_with_observations(
                &materialized
                    .iter()
                    .map(|(mate, _, _)| mate.clone())
                    .collect::<Vec<_>>(),
                &materialized
                    .iter()
                    .map(|(_, sequenced, _)| sequenced.sequence.clone())
                    .collect::<Vec<_>>(),
                &materialized
                    .iter()
                    .map(|(_, sequenced, _)| sequenced.alignment_ops.clone())
                    .collect::<Vec<_>>(),
                &qualities,
                paired,
            )?;
            for ((mate, sequenced, fastq), mut truth_sam) in
                materialized.into_iter().zip(truth_sams)
            {
                let modified_sites = conversion_output
                    .converted
                    .template
                    .covered_sites
                    .iter()
                    .filter(|site| {
                        mate.tx_start0 <= site.tx_pos0
                            && site.tx_pos0 < mate.tx_end0
                            && matches!(site.state, ModificationState::Modified)
                    })
                    .map(|site| site.site.site_id.as_str())
                    .collect::<Vec<_>>()
                    .join(",");
                truth_sam
                    .tags
                    .push(("XI".to_string(), format!("Z:{}", mate.isoform_id)));
                truth_sam
                    .tags
                    .push(("XM".to_string(), format!("Z:{modified_sites}")));
                out.push(ConversionReadOutput {
                    output_name: output_name.clone(),
                    mate,
                    conversion_events: conversion_output.converted.events.clone(),
                    covered_sites: conversion_output.converted.template.covered_sites.clone(),
                    sequencing_errors: sequenced.error_events.clone(),
                    sequenced,
                    fastq,
                    truth_sam,
                });
            }
        }
    }
    Ok(out)
}

fn extract_one_mate(
    converted: &ConvertedInsert,
    molecule_id: u64,
    output_name: &str,
    role: MateRole,
    read_len: usize,
) -> Result<MateTemplate> {
    let insert_len = converted.sequence.len();
    let take = read_len.min(insert_len);
    let (start, end, sequence, rc) = match role {
        MateRole::R2 => (0_usize, take, converted.sequence[..take].to_vec(), false),
        MateRole::R1 => {
            let start = insert_len - take;
            (
                start,
                insert_len,
                reverse_complement(&converted.sequence[start..insert_len]),
                true,
            )
        }
    };
    let tx_start0 = converted.template.tx_start0 + start as u64;
    let tx_end0 = converted.template.tx_start0 + end as u64;
    let genomic_blocks =
        project_template_interval(&converted.template.genomic_blocks, tx_start0, tx_end0)?;
    Ok(MateTemplate {
        role,
        name: format!(
            "am:{output_name}:mol:{molecule_id}:{}",
            match role {
                MateRole::R1 => "r1",
                MateRole::R2 => "r2",
            }
        ),
        transcript_id: converted.template.transcript_id.clone(),
        isoform_id: converted.template.isoform_id.clone(),
        sequence,
        insert_start0: start as u64,
        insert_end0: end as u64,
        tx_start0,
        tx_end0,
        genomic_blocks,
        reverse_complemented_from_insert: rc,
    })
}

fn project_template_interval(
    template_blocks: &[TranscriptProjectionBlock],
    tx_start0: u64,
    tx_end0: u64,
) -> Result<Vec<TranscriptProjectionBlock>> {
    if tx_start0 >= tx_end0 {
        bail!("read interval must be non-empty");
    }
    let mut out = Vec::new();
    for block in template_blocks {
        let ov_start = max(tx_start0, block.tx_start0);
        let ov_end = min(tx_end0, block.tx_end0);
        if ov_start >= ov_end {
            continue;
        }
        let delta_start = ov_start - block.tx_start0;
        let delta_end = ov_end - block.tx_start0;
        let (genome_start1, genome_end1) = match block.strand {
            Strand::Plus => (
                block.genome_start1 + delta_start,
                block.genome_start1 + delta_end - 1,
            ),
            Strand::Minus => (
                block.genome_end1 - delta_end + 1,
                block.genome_end1 - delta_start,
            ),
        };
        out.push(TranscriptProjectionBlock {
            tx_start0: ov_start,
            tx_end0: ov_end,
            chrom: block.chrom.clone(),
            genome_start1,
            genome_end1,
            strand: block.strand,
            exon_index: block.exon_index,
        });
    }
    if out.is_empty() {
        bail!("read interval did not overlap any genomic projection block");
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
