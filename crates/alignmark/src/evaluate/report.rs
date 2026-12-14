//! Per-read diagnostics and aggregate evaluation tables.

use super::features::{
    classify_alignment_indices, feature_indices_for_tid, overlapping_feature_indices, FeatureIndex,
};
use super::{EvalClassificationCounts, EvalCountKey, EvalSummaryGroupKey, TruthReadInfo};
use crate::output::create_bufwriter;
use crate::sam::SamAlignment;
use anyhow::Result;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;
use std::path::Path;

pub(super) fn write_read_diagnostics(
    path: &Path,
    truth_items: &[((String, String), TruthReadInfo)],
    truth_by_key: &HashMap<(String, String), SamAlignment>,
    found_by_key: &HashMap<(String, String), SamAlignment>,
    features: &FeatureIndex,
    junction_fuzz: u64,
) -> Result<()> {
    let mut writer = create_bufwriter(path)?;
    writeln!(
        writer,
        "qname\tmate\ttruth_tid\ttruth_is_spliced\tn_seqerr\tn_primary_conversion\tn_secondary_conversion\
\ttruth_rname\ttruth_pos1\ttruth_cigar\
\tfound_mapped\tfound_rname\tfound_pos1\tfound_mapq\tfound_cigar\tfound_is_spliced\
\ttruth_tx_n\ttruth_ext_tx_n\tfound_tx_n\ttx_tp\ttx_fn\ttx_fp_raw\ttx_fp_weighted\
\ttruth_tid_found\ttruth_tx\tfound_tx\tfp_tx"
    )?;
    for ((qname, mate), info) in truth_items {
        let Some(truth_aln) = truth_by_key.get(&(qname.clone(), mate.clone())) else {
            continue;
        };
        let found_aln = found_by_key.get(&(qname.clone(), mate.clone()));
        let true_features = feature_indices_for_tid(features, &info.transcript_id);
        let found_overlap_features = found_aln
            .map(|aln| overlapping_feature_indices(features, aln, junction_fuzz))
            .unwrap_or_default();
        let truth_class =
            classify_alignment_indices(truth_aln, features, true_features, junction_fuzz);
        let mut truth_ext_class = truth_class.clone();
        truth_ext_class.extend_from(classify_alignment_indices(
            truth_aln,
            features,
            &found_overlap_features,
            junction_fuzz,
        ));
        let found_class = found_aln
            .map(|aln| {
                classify_alignment_indices(aln, features, &found_overlap_features, junction_fuzz)
            })
            .unwrap_or_default();
        let tx_tp = truth_class.tx.intersection(&found_class.tx).count();
        let tx_fn = truth_class.tx.difference(&found_class.tx).count();
        let fp_tx: BTreeSet<_> = found_class
            .tx
            .difference(&truth_ext_class.tx)
            .cloned()
            .collect();
        let found_mapped = found_aln.is_some_and(|aln| !aln.unmapped);
        let (found_rname, found_pos1, found_mapq, found_cigar, found_is_spliced) =
            if let Some(aln) = found_aln {
                (
                    aln.rname.as_str(),
                    aln.pos1,
                    aln.mapq,
                    aln.cigar.as_str(),
                    !aln.junctions.is_empty(),
                )
            } else {
                ("*", 0, 0, "*", false)
            };
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\
\t{}\t{}\t{}\
\t{}\t{}\t{}\t{}\t{}\t{}\
\t{}\t{}\t{}\t{}\t{}\t{}\t{}\
\t{}\t{}\t{}\t{}",
            qname,
            mate,
            info.transcript_id,
            u8::from(info.is_spliced),
            info.n_seqerr,
            info.n_primary_conversion,
            info.n_secondary_conversion,
            truth_aln.rname,
            truth_aln.pos1,
            truth_aln.cigar,
            u8::from(found_mapped),
            found_rname,
            found_pos1,
            found_mapq,
            found_cigar,
            u8::from(found_is_spliced),
            truth_class.tx.len(),
            truth_ext_class.tx.len(),
            found_class.tx.len(),
            tx_tp,
            tx_fn,
            fp_tx.len(),
            u8::from(!fp_tx.is_empty()),
            u8::from(found_class.tx.contains(&info.transcript_id)),
            join_set(&truth_class.tx),
            join_set(&found_class.tx),
            join_set(&fp_tx),
        )?;
    }
    Ok(())
}

fn join_set(values: &BTreeSet<String>) -> String {
    values
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .join(",")
}

pub(super) fn write_eval_counts(path: &Path, counts: &BTreeMap<EvalCountKey, f64>) -> Result<()> {
    let mut writer = create_bufwriter(path)?;
    writeln!(
        writer,
        "class_type\tmq_fil\tfid\tmate\tprimary_conversion_bin\tsecondary_conversion_bin\tseqerr_bin\tclassification\tcount"
    )?;
    for (key, count) in counts {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            key.class_type,
            key.mq_fil,
            key.fid,
            key.mate,
            key.primary_conversion_bin,
            key.secondary_conversion_bin,
            key.seqerr_bin,
            key.classification,
            count
        )?;
    }
    Ok(())
}

pub(super) fn write_eval_summary(path: &Path, counts: &BTreeMap<EvalCountKey, f64>) -> Result<()> {
    let mut grouped: BTreeMap<EvalSummaryGroupKey, EvalClassificationCounts> = BTreeMap::new();
    for (key, count) in counts {
        let gkey = (
            key.class_type.clone(),
            key.mq_fil,
            key.mate.clone(),
            key.primary_conversion_bin.clone(),
            key.secondary_conversion_bin.clone(),
            key.seqerr_bin.clone(),
        );
        *grouped
            .entry(gkey)
            .or_default()
            .entry(key.classification.clone())
            .or_insert(0.0) += count;
    }
    let mut writer = create_bufwriter(path)?;
    writeln!(
        writer,
        "class_type\tmq_fil\tmate\tprimary_conversion_bin\tsecondary_conversion_bin\tseqerr_bin\tTP\tFP\tFP_raw\tFN\tprecision\trecall\tF1"
    )?;
    for (
        (class_type, mq_fil, mate, primary_conversion_bin, secondary_conversion_bin, seqerr_bin),
        vals,
    ) in grouped
    {
        let tp = *vals.get("TP").unwrap_or(&0.0);
        let fp = *vals.get("FP").unwrap_or(&0.0);
        let fp_raw = *vals.get("FP_raw").unwrap_or(&0.0);
        let fn_ = *vals.get("FN").unwrap_or(&0.0);
        let precision = if tp + fp > 0.0 {
            tp / (tp + fp)
        } else {
            f64::NAN
        };
        let recall = if tp + fn_ > 0.0 {
            tp / (tp + fn_)
        } else {
            f64::NAN
        };
        let f1 = if 2.0 * tp + fp + fn_ > 0.0 {
            2.0 * tp / (2.0 * tp + fp + fn_)
        } else {
            f64::NAN
        };
        writeln!(
            writer,
            "{class_type}\t{mq_fil}\t{mate}\t{primary_conversion_bin}\t{secondary_conversion_bin}\t{seqerr_bin}\t{tp}\t{fp}\t{fp_raw}\t{fn_}\t{precision}\t{recall}\t{f1}"
        )?;
    }
    Ok(())
}
