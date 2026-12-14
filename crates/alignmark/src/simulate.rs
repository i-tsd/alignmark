//! Simulation orchestration over one continuous, block-output molecule stream.

mod config;
mod labeling;
mod sites;
mod summary;

use config::{
    art_profile_paths, conversion_model_from_args, expression_mode_from_args,
    indel_models_from_args, insert_length_model_from_args, output_plans_from_args,
    sequencing_error_variants_from_args,
};
use sites::build_site_targeted_inserts;
use summary::{write_retention_summary, write_state_summary};

use crate::cli::{ArtPresetArg, LayoutArg, SimulateArgs};
use crate::output::{
    finish_output_writers, open_output_writers, write_json, write_materialized_outputs,
    ConversionOutputSummary,
};
use crate::truth_catalog::{
    write_catalog, write_origins, write_site_summary, SiteTruthAccumulator,
};
use alignmark::{
    materialize_molecule_reads_with_error_variants, ArtLikeIndelModel, ArtQualityProfile,
    ConversionModel, ExpressionMode, ExpressionProfile, InsertLengthModel, InsertPositionModel,
    InsertSampler, InsertTemplate, IntronRetentionSampler, LoadOptions, MoleculeBatchRecord,
    ReadGeometry, ReferenceTranscriptome, SimulationTranscriptome, SiteCatalog,
};
use annotate_lib::fasta::read_fasta_index_summary;
use anyhow::{bail, Context, Result};
use serde::Serialize;
use std::collections::{BTreeMap, HashMap};
use std::fs;

#[derive(Debug, Serialize)]
struct BlockSummary {
    block: u64,
    first_molecule: u64,
    molecules: u64,
    state_summary: String,
    site_summary: Option<String>,
    outputs: Vec<ConversionOutputSummary>,
}

#[derive(Debug, Serialize)]
struct SimulateSummary {
    alignmark_version: &'static str,
    seed: u64,
    molecules: u64,
    block_molecules: u64,
    output_dir: String,
    prefix: String,
    layout: LayoutArg,
    read_len: usize,
    conversion: Option<ConversionModel>,
    labeling_table: Option<String>,
    labeling_channel: Option<crate::cli::LabelingChannel>,
    labeling_summary: Option<String>,
    site_truth: Option<String>,
    modification_prior: Option<alignmark::modification_prior::ModificationPrior>,
    site_count: usize,
    art_preset: ArtPresetArg,
    art_r1_profile: String,
    art_r2_profile: String,
    substitution_rates: Vec<f64>,
    indel_r1: ArtLikeIndelModel,
    indel_r2: ArtLikeIndelModel,
    simulation_reference: alignmark::SimulationTranscriptomeSummary,
    expression_model: ExpressionMode,
    insert_length_model: InsertLengthModel,
    intron_retention_rate: Option<f64>,
    state_summary: String,
    site_summary: Option<String>,
    blocks: Vec<BlockSummary>,
}

pub(crate) fn simulate(args: SimulateArgs) -> Result<()> {
    fs::create_dir_all(&args.out_dir)?;

    let mut rng = alignmark::AlignmarkRng::new(args.seed);
    let reference = ReferenceTranscriptome::load(
        &args.genome,
        &args.annotation,
        LoadOptions {
            min_len: args.min_len,
            max_transcripts: args.max_transcripts,
            ..LoadOptions::default()
        },
    )?;
    let transcriptome =
        SimulationTranscriptome::from_reference(&reference, args.splice_state_table.as_deref())?;
    let retention_sampler = args
        .intron_retention_rate
        .map(|rate| IntronRetentionSampler::new(&reference, rate))
        .transpose()?;
    let expression_mode = expression_mode_from_args(&args)?;
    let source_expression =
        ExpressionProfile::build(&reference.transcripts, expression_mode.clone(), &mut rng)?;
    let source_weights: HashMap<&str, f64> = reference
        .transcripts
        .iter()
        .zip(&source_expression.weights)
        .map(|(transcript, weight)| (transcript.transcript_id.as_str(), *weight))
        .collect();
    let state_abundance = transcriptome
        .transcripts
        .iter()
        .map(|transcript| {
            source_weights[transcript.source_transcript_id.as_str()] * transcript.state_fraction
        })
        .collect::<Vec<_>>();
    let insert_length_model = insert_length_model_from_args(&args)?;
    let insert_sampler =
        InsertSampler::new(insert_length_model.clone(), InsertPositionModel::Uniform);
    let geometry = ReadGeometry {
        layout: args.layout.to_layout(),
        read_len: args.read_len,
    };
    let conversion_model = conversion_model_from_args(&args)?;
    let output_plans = output_plans_from_args(&args, conversion_model);
    let mut labeling = args
        .labeling_table
        .as_deref()
        .map(|path| labeling::Labeling::load(path, args.seed))
        .transpose()?;
    let unlabeled_plans = labeling::unlabeled_plans(&output_plans, args.labeling_channel);
    let error_variants = sequencing_error_variants_from_args(&args)?;

    let site_input = sites::prepare_sites(&args, &reference, &source_expression, &mut rng)?;
    let catalog = site_input
        .as_ref()
        .map(|sites| SiteCatalog::from_panel(sites, &transcriptome, args.conversion.unwrap()))
        .transpose()?;
    if let Some(catalog) = &catalog {
        write_catalog(
            args.out_dir
                .join(format!("{}.sites.catalog.tsv", args.prefix)),
            catalog,
            args.conversion_rate,
            args.modified_leak_rate,
        )?;
        write_origins(
            args.out_dir
                .join(format!("{}.sites.origins.tsv", args.prefix)),
            catalog,
        )?;
    }

    let (r1_profile_path, r2_profile_path) = art_profile_paths(&args)?;
    let qprof_r1 = ArtQualityProfile::from_path(&r1_profile_path)?;
    let qprof_r2 = ArtQualityProfile::from_path(&r2_profile_path)?;
    if args.read_len > qprof_r1.max_len() || args.read_len > qprof_r2.max_len() {
        bail!("read length exceeds ART profile length");
    }
    let (indel_r1, indel_r2) = indel_models_from_args(&args)?;
    let fasta = read_fasta_index_summary(&args.genome)
        .with_context(|| format!("failed to read {}.fai", args.genome.display()))?;
    let ref_names = fasta.contigs;
    let ref_lengths = ref_names
        .iter()
        .map(|name| fasta.contig_lengths[name])
        .collect::<Vec<_>>();

    let targeted_inserts = args
        .site_coverage
        .map(|coverage| {
            build_site_targeted_inserts(
                &transcriptome,
                catalog
                    .as_ref()
                    .ok_or_else(|| anyhow::anyhow!("--site-coverage requires --sites"))?,
                coverage,
                args.read_len,
                &insert_length_model,
                &mut rng,
            )
        })
        .transpose()?;
    let requested_molecules = targeted_inserts
        .as_ref()
        .map(|inserts| inserts.len() as u64)
        .unwrap_or(args.num_molecules);
    let block_molecules = args.block_molecules.unwrap_or(requested_molecules);
    let mut expression_by_insert_len = HashMap::new();
    let mut state_counts = vec![0_u64; transcriptome.transcripts.len()];
    let mut retention_counts = BTreeMap::new();
    let mut total_site_counts = catalog.as_ref().map(SiteTruthAccumulator::new);
    let mut blocks = Vec::new();
    let mut emitted = 0_u64;
    while emitted < requested_molecules {
        let block_index = blocks.len() as u64 + 1;
        let in_block = block_molecules.min(requested_molecules - emitted);
        let output_prefix = if args.block_molecules.is_some() {
            format!("{}.block_{block_index:06}", args.prefix)
        } else {
            args.prefix.clone()
        };
        let write_read_truth = args.write_read_truth
            || args
                .write_read_truth_through
                .is_some_and(|limit| emitted < limit);
        let mut writers = open_output_writers(
            &args,
            write_read_truth,
            &output_prefix,
            geometry.layout,
            &output_plans,
            &error_variants,
            (&ref_names, &ref_lengths),
        )?;
        let mut block_state_counts = vec![0_u64; transcriptome.transcripts.len()];
        let mut block_retention_counts = BTreeMap::new();
        let mut block_site_counts = catalog.as_ref().map(SiteTruthAccumulator::new);
        for offset in 0..in_block {
            let global_offset = emitted + offset;
            let (transcript_index, insert, retained_sequence, retained_intron_count) =
                if let Some(inserts) = &targeted_inserts {
                    let (index, insert) = inserts[global_offset as usize].clone();
                    (
                        index,
                        insert,
                        None,
                        transcriptome.transcripts[index].retained_intron_count,
                    )
                } else {
                    let insert_len = insert_length_model.sample_len(&mut rng)?;
                    let expression = match expression_by_insert_len.entry(insert_len) {
                        std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                        std::collections::hash_map::Entry::Vacant(entry) => {
                            let weights = if let Some(retention) = &retention_sampler {
                                retention.fragment_weights(
                                    &reference.transcripts,
                                    &source_expression.weights,
                                    insert_len,
                                )
                            } else {
                                transcriptome
                                    .transcripts
                                    .iter()
                                    .zip(&state_abundance)
                                    .map(|(transcript, abundance)| {
                                        let valid_starts =
                                            if transcript.model.spliced_len >= insert_len {
                                                transcript.model.spliced_len - insert_len + 1
                                            } else {
                                                0
                                            };
                                        abundance * valid_starts as f64
                                    })
                                    .collect()
                            };
                            entry.insert(ExpressionProfile::from_raw_weights(
                                expression_mode.clone(),
                                weights,
                            )?)
                        }
                    };
                    let index = expression.sample_transcript_index(&mut rng);
                    if let Some(retention) = &retention_sampler {
                        let retained = retention.sample(
                            index,
                            &reference.transcripts[index],
                            insert_len,
                            &mut rng,
                        )?;
                        (
                            index,
                            retained.insert,
                            Some(retained.sequence),
                            retained.retained_intron_count,
                        )
                    } else {
                        let insert = insert_sampler.sample_for_transcript_with_len(
                            &transcriptome.transcripts[index].model,
                            insert_len,
                            &mut rng,
                        )?;
                        (
                            index,
                            insert,
                            None,
                            transcriptome.transcripts[index].retained_intron_count,
                        )
                    }
                };
            let transcript = &transcriptome.transcripts[transcript_index];
            let dynamic_profile = retained_sequence
                .as_ref()
                .and_then(|_| catalog.as_ref()?.profile_for_insert(&insert));
            let template = if let Some(sequence) = retained_sequence {
                let isoform_id = if retained_intron_count == 0 {
                    "mature".to_string()
                } else {
                    format!("retained_{retained_intron_count}")
                };
                InsertTemplate::construct_from_sequence(
                    &transcript.source_transcript_id,
                    &insert,
                    isoform_id,
                    sequence,
                    dynamic_profile.as_ref(),
                    &mut rng,
                )
            } else {
                let profile = catalog
                    .as_ref()
                    .and_then(|catalog| catalog.profiles[transcript_index].as_ref());
                InsertTemplate::construct(
                    &transcript.model,
                    &insert,
                    &transcript.isoform_id,
                    profile,
                    &mut rng,
                )
            };
            if let Some(accumulator) = total_site_counts.as_mut() {
                accumulator.observe_molecule(&template.covered_sites);
            }
            if let Some(accumulator) = block_site_counts.as_mut() {
                accumulator.observe_molecule(&template.covered_sites);
            }
            let molecule_id = emitted + offset + 1;
            let label_state = labeling
                .as_mut()
                .map(|labeling| {
                    labeling.sample(&transcript.source_transcript_id, &template.isoform_id)
                })
                .transpose()?;
            let plans = if label_state == Some(false) {
                &unlabeled_plans
            } else {
                &output_plans
            };
            let batch = MoleculeBatchRecord::branch_outputs(molecule_id, template, plans, &mut rng);
            let outputs = materialize_molecule_reads_with_error_variants(
                &batch,
                geometry,
                (&qprof_r1, &qprof_r2),
                (indel_r1, indel_r2),
                &error_variants,
                &mut rng,
            )?;
            write_materialized_outputs(&mut writers, &outputs, label_state)?;
            block_state_counts[transcript_index] += 1;
            state_counts[transcript_index] += 1;
            *block_retention_counts
                .entry(retained_intron_count)
                .or_insert(0) += 1;
            *retention_counts.entry(retained_intron_count).or_insert(0) += 1;
        }
        let outputs = finish_output_writers(writers)?;
        let state_path = args
            .out_dir
            .join(format!("{output_prefix}.states.summary.tsv"));
        if let Some(retention) = &retention_sampler {
            write_retention_summary(
                &state_path,
                retention.rate(),
                &block_retention_counts,
                in_block,
            )?;
        } else {
            write_state_summary(
                &state_path,
                &transcriptome,
                &state_abundance,
                &block_state_counts,
                in_block,
            )?;
        }
        let site_path = if let (Some(catalog), Some(accumulator)) =
            (catalog.as_ref(), block_site_counts.as_ref())
        {
            let path = args
                .out_dir
                .join(format!("{output_prefix}.truth.site_summary.tsv"));
            write_site_summary(&path, catalog, accumulator)?;
            Some(path.display().to_string())
        } else {
            None
        };
        blocks.push(BlockSummary {
            block: block_index,
            first_molecule: emitted + 1,
            molecules: in_block,
            state_summary: state_path.display().to_string(),
            site_summary: site_path,
            outputs,
        });
        emitted += in_block;
    }

    let state_summary_path = args
        .out_dir
        .join(format!("{}.states.summary.tsv", args.prefix));
    if let Some(retention) = &retention_sampler {
        write_retention_summary(
            &state_summary_path,
            retention.rate(),
            &retention_counts,
            emitted,
        )?;
    } else {
        write_state_summary(
            &state_summary_path,
            &transcriptome,
            &state_abundance,
            &state_counts,
            emitted,
        )?;
    }
    let total_site_summary = if let (Some(catalog), Some(accumulator)) =
        (catalog.as_ref(), total_site_counts.as_ref())
    {
        let path = args
            .out_dir
            .join(format!("{}.truth.site_summary.tsv", args.prefix));
        write_site_summary(&path, catalog, accumulator)?;
        Some(path.display().to_string())
    } else {
        None
    };
    let labeling_summary = if let Some(labeling) = &labeling {
        let path = args
            .out_dir
            .join(format!("{}.labeling.summary.tsv", args.prefix));
        labeling.write_summary(&path)?;
        Some(path.display().to_string())
    } else {
        None
    };
    let summary = SimulateSummary {
        alignmark_version: env!("CARGO_PKG_VERSION"),
        seed: args.seed,
        molecules: emitted,
        block_molecules,
        output_dir: args.out_dir.display().to_string(),
        prefix: args.prefix.clone(),
        layout: args.layout,
        read_len: args.read_len,
        conversion: conversion_model,
        labeling_table: args
            .labeling_table
            .as_ref()
            .map(|path| path.display().to_string()),
        labeling_channel: labeling.as_ref().map(|_| args.labeling_channel),
        labeling_summary,
        site_truth: catalog.as_ref().map(|_| {
            args.out_dir
                .join(format!("{}.sites.catalog.tsv", args.prefix))
                .display()
                .to_string()
        }),
        modification_prior: args.modification_prior,
        site_count: catalog
            .as_ref()
            .map(|catalog| catalog.sites.len())
            .unwrap_or(0),
        art_preset: args.art_preset,
        art_r1_profile: r1_profile_path.display().to_string(),
        art_r2_profile: r2_profile_path.display().to_string(),
        substitution_rates: args.substitution_rates.clone(),
        indel_r1,
        indel_r2,
        simulation_reference: transcriptome.summary(),
        expression_model: expression_mode,
        insert_length_model,
        intron_retention_rate: args.intron_retention_rate,
        state_summary: state_summary_path.display().to_string(),
        site_summary: total_site_summary,
        blocks,
    };
    let summary_path = args.out_dir.join(format!("{}.summary.json", args.prefix));
    write_json(&summary_path, &summary, args.pretty_summary)?;
    if args.pretty_summary {
        println!("{}", serde_json::to_string_pretty(&summary)?);
    } else {
        println!("{}", serde_json::to_string(&summary)?);
    }
    Ok(())
}
