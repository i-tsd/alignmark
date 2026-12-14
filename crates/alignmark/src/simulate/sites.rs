//! Construct genomic site truth and optional targeted inserts.

use crate::cli::SimulateArgs;
use alignmark::{
    AlignmarkRng, ExpressionProfile, InsertLengthModel, ReferenceTranscriptome,
    SimulationTranscriptome, SiteCatalog, SitePanel,
};
use anyhow::{bail, Result};
use std::collections::BTreeMap;

pub(super) fn prepare_sites(
    args: &SimulateArgs,
    reference: &ReferenceTranscriptome,
    source_expression: &ExpressionProfile,
    rng: &mut AlignmarkRng,
) -> Result<Option<SitePanel>> {
    let sites = if let Some(path) = &args
        .sites
        .as_ref()
        .filter(|_| args.uniform_modified_fraction == 0.0)
    {
        Some(SitePanel::from_path(path)?)
    } else if args.modification_prior.is_some() || args.uniform_modified_fraction > 0.0 {
        let mut sites = BTreeMap::new();
        let include_non_exon = args.uniform_modified_fraction > 0.0;
        let retain_all =
            include_non_exon && args.intron_retention_rate.is_some_and(|rate| rate > 0.0);
        let configured = include_non_exon
            .then(|| {
                args.splice_state_table
                    .as_deref()
                    .map(alignmark::load_splice_state_table)
                    .transpose()
            })
            .transpose()?
            .flatten()
            .unwrap_or_default();
        let genome = include_non_exon
            .then(|| annotate_lib::fasta::GenomeReader::from_path(&args.genome))
            .transpose()?;
        let mut sources = Vec::new();
        for (transcript, weight) in reference.transcripts.iter().zip(&source_expression.weights) {
            if *weight == 0.0 {
                continue;
            }
            sources.push(if let Some(genome) = &genome {
                alignmark::splice_state::modification_template(
                    transcript,
                    configured.get(&transcript.transcript_id).map(Vec::as_slice),
                    retain_all,
                    genome,
                )?
            } else {
                transcript.clone()
            });
        }
        let source_refs = sources.iter().collect::<Vec<_>>();
        for site in alignmark::modification_prior::site_probabilities(
            &source_refs,
            args.conversion.unwrap(),
            args.modification_prior,
            args.uniform_modified_fraction,
            rng,
        ) {
            sites.insert((site.chrom.clone(), site.pos1, site.strand), site);
        }
        if let Some(path) = &args.sites {
            for site in SitePanel::from_path(path)?.rows() {
                sites.insert((site.chrom.clone(), site.pos1, site.strand), site.clone());
            }
        }
        Some(SitePanel::from_sites(sites.into_values().collect()))
    } else {
        None
    };
    Ok(sites)
}

pub(super) fn build_site_targeted_inserts(
    transcriptome: &SimulationTranscriptome,
    catalog: &SiteCatalog,
    coverage: u32,
    read_len: usize,
    length_model: &InsertLengthModel,
    rng: &mut alignmark::AlignmarkRng,
) -> Result<Vec<(usize, alignmark::SampledInsert)>> {
    let InsertLengthModel::Fixed { len: insert_len } = length_model else {
        bail!("--site-coverage requires --insert-model fixed");
    };
    let mut inserts = Vec::new();
    for (index, profile) in catalog.profiles.iter().enumerate() {
        let Some(profile) = profile else {
            continue;
        };
        let transcript = &transcriptome.transcripts[index].model;
        if transcript.spliced_len < *insert_len {
            continue;
        }
        for site in &profile.sites {
            let lower = site
                .tx_pos0
                .saturating_add(1)
                .saturating_sub(read_len as u64);
            let upper = site
                .tx_pos0
                .min(transcript.spliced_len.saturating_sub(*insert_len));
            if lower > upper {
                continue;
            }
            for _ in 0..coverage {
                let start = lower + rng.uniform_usize((upper - lower + 1) as usize) as u64;
                let end = start + *insert_len;
                inserts.push((
                    index,
                    alignmark::SampledInsert {
                        transcript_index: transcript.transcript_index,
                        transcript_id: transcript.transcript_id.clone(),
                        tx_start0: start,
                        tx_end0: end,
                        len: *insert_len,
                        center_u: (start as f64 + *insert_len as f64 / 2.0)
                            / transcript.spliced_len as f64,
                        genomic_blocks: transcript.project_interval(start, end)?,
                    },
                ));
            }
        }
    }
    if inserts.is_empty() {
        bail!("site truth produced no targetable inserts");
    }
    Ok(inserts)
}
