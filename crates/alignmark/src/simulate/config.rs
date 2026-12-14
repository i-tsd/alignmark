//! Translate CLI options into simulation models and runtime inputs.

use crate::cli::{ExpressionArg, InsertLengthArg, SimulateArgs};
use alignmark::{
    ArtLikeIndelModel, ConversionMode, ConversionModel, ConversionOutputPlan, ExpressionMode,
    InsertLengthModel, SecondaryConversion, SequencingErrorVariant,
};
use anyhow::{bail, Context, Result};
use std::collections::HashSet;
use std::path::PathBuf;

pub(super) fn conversion_model_from_args(args: &SimulateArgs) -> Result<Option<ConversionModel>> {
    let Some(direction) = args.conversion else {
        if args.secondary_conversion.is_some() {
            bail!("--secondary-conversion requires --conversion");
        }
        return Ok(None);
    };
    validate_rate(args.conversion_rate, "--conversion-rate")?;
    validate_rate(args.modified_leak_rate, "--modified-leak-rate")?;
    validate_rate(
        args.uniform_modified_fraction,
        "--uniform-modified-fraction",
    )?;
    let secondary = args
        .secondary_conversion
        .map(|secondary_direction| SecondaryConversion {
            direction: secondary_direction,
            rate: args.secondary_conversion_rate,
        });
    if let Some(secondary) = secondary {
        if secondary.direction.from_base() == direction.from_base() {
            bail!("primary and secondary conversions must use different source bases");
        }
        validate_rate(
            args.secondary_conversion_rate,
            "--secondary-conversion-rate",
        )?;
    }
    Ok(Some(ConversionModel {
        primary_direction: direction,
        primary_rate: args.conversion_rate,
        modified_leak_rate: args.modified_leak_rate,
        uniform_modified_fraction: args.uniform_modified_fraction,
        secondary,
    }))
}

pub(super) fn output_plans_from_args(
    args: &SimulateArgs,
    conversion: Option<ConversionModel>,
) -> Vec<ConversionOutputPlan> {
    let mut outputs = Vec::new();
    if conversion.is_none() || args.include_unconverted {
        outputs.push(ConversionOutputPlan::none("none"));
    }
    if let Some(model) = conversion {
        outputs.push(ConversionOutputPlan {
            name: model.primary_direction.label_lower(),
            conversion: ConversionMode::Directional { model },
        });
    }
    outputs
}

pub(super) fn expression_mode_from_args(args: &SimulateArgs) -> Result<ExpressionMode> {
    match args.expression_model {
        ExpressionArg::Uniform => Ok(ExpressionMode::Uniform),
        ExpressionArg::Lognormal => Ok(ExpressionMode::ParametricLogNormal {
            mu: args.expression_lognormal_mu,
            sigma: args.expression_lognormal_sigma,
        }),
        ExpressionArg::Table => Ok(ExpressionMode::Table {
            source: args
                .expression_table
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("table expression requires --expression-table"))?
                .display()
                .to_string(),
        }),
    }
}

pub(super) fn insert_length_model_from_args(args: &SimulateArgs) -> Result<InsertLengthModel> {
    match args.insert_model {
        InsertLengthArg::Fixed => Ok(InsertLengthModel::Fixed {
            len: args.insert_len,
        }),
        InsertLengthArg::Lognormal => Ok(InsertLengthModel::LogNormal {
            mu: args
                .insert_lognormal_mu
                .unwrap_or_else(|| (args.insert_len.max(1) as f64).ln()),
            sigma: args.insert_lognormal_sigma,
        }),
        InsertLengthArg::ShiftedGamma => Ok(InsertLengthModel::ShiftedGamma {
            offset: args.insert_gamma_offset,
            shape: args.insert_gamma_shape,
            scale: args.insert_gamma_scale,
            min_len: args.insert_min_len,
            max_len: args.insert_max_len.unwrap_or(args.read_len as u64),
        }),
        InsertLengthArg::Table => {
            InsertLengthModel::from_table(args.insert_length_table.as_deref().ok_or_else(|| {
                anyhow::anyhow!("table insert model requires --insert-length-table")
            })?)
        }
    }
}

pub(super) fn sequencing_error_variants_from_args(
    args: &SimulateArgs,
) -> Result<Vec<SequencingErrorVariant>> {
    if args.substitution_rates.is_empty() {
        return Ok(vec![SequencingErrorVariant::art_profile()]);
    }
    let mut seen = HashSet::new();
    args.substitution_rates
        .iter()
        .map(|rate| {
            validate_rate(*rate, "--substitution-rates")?;
            if !seen.insert(rate.to_bits()) {
                bail!("duplicate substitution rate {rate}");
            }
            Ok(SequencingErrorVariant::fixed(
                format!("suberr_{}", rate.to_string().replace('.', "p")),
                *rate,
            ))
        })
        .collect()
}

pub(super) fn art_profile_paths(args: &SimulateArgs) -> Result<(PathBuf, PathBuf)> {
    match (&args.art_r1_profile, &args.art_r2_profile) {
        (Some(r1), Some(r2)) => return Ok((r1.clone(), r2.clone())),
        (Some(_), None) | (None, Some(_)) => {
            bail!("--art-r1-profile and --art-r2-profile must be provided together")
        }
        (None, None) => {}
    }
    let directory = args
        .art_profile_dir
        .clone()
        .or_else(|| std::env::var_os("ALIGNMARK_ART_PROFILE_DIR").map(PathBuf::from))
        .context("provide --art-profile-dir, ALIGNMARK_ART_PROFILE_DIR, or both --art-r1-profile and --art-r2-profile")?;
    Ok(args.art_preset.to_profile_preset().profile_paths(directory))
}

pub(super) fn indel_models_from_args(
    args: &SimulateArgs,
) -> Result<(ArtLikeIndelModel, ArtLikeIndelModel)> {
    let (mut r1, mut r2) = args.art_preset.to_profile_preset().default_indel_models();
    if let Some(rate) = args.ins_rate {
        r1.insertion_rate = rate;
    }
    if let Some(rate) = args.del_rate {
        r1.deletion_rate = rate;
    }
    if let Some(rate) = args.ins_rate2.or(args.ins_rate) {
        r2.insertion_rate = rate;
    }
    if let Some(rate) = args.del_rate2.or(args.del_rate) {
        r2.deletion_rate = rate;
    }
    for rate in [
        r1.insertion_rate,
        r1.deletion_rate,
        r2.insertion_rate,
        r2.deletion_rate,
    ] {
        validate_rate(rate, "indel rate")?;
    }
    Ok((r1, r2))
}

pub(super) fn validate_rate(rate: f64, name: &str) -> Result<()> {
    if !rate.is_finite() || !(0.0..=1.0).contains(&rate) {
        bail!("{name} must be in [0,1]");
    }
    Ok(())
}
