//! Read evaluation orchestration and feature recovery counts.

mod features;
mod report;

use features::{
    build_features, classify_alignment_indices, feature_indices_for_tid,
    overlapping_feature_indices, FeatureIndex,
};
use report::{write_eval_counts, write_eval_summary, write_read_diagnostics};

use crate::cli::EvaluateArgs;
use crate::sam::{
    load_sam_alignments_chunked, load_sam_alignments_filtered, validate_mate_filter, SamAlignment,
};
use alignmark::{LoadOptions, ReferenceTranscriptome};
use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

#[derive(Debug, Clone)]
struct TruthReadInfo {
    qname: String,
    mate: String,
    transcript_id: String,
    is_spliced: bool,
    n_seqerr: u64,
    n_primary_conversion: u64,
    n_secondary_conversion: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct EvalCountKey {
    class_type: String,
    mq_fil: u8,
    fid: String,
    mate: String,
    primary_conversion_bin: String,
    secondary_conversion_bin: String,
    seqerr_bin: String,
    classification: String,
}

type EvalSummaryGroupKey = (String, u8, String, String, String, String);
type EvalClassificationCounts = BTreeMap<String, f64>;

struct ScoreContext<'a> {
    truth_by_key: &'a HashMap<(String, String), SamAlignment>,
    found_by_key: &'a HashMap<(String, String), SamAlignment>,
    features: &'a FeatureIndex,
    junction_fuzz: u64,
    min_mapq: u8,
    detailed_counts: bool,
}

struct CountContext<'a> {
    counts: &'a mut BTreeMap<EvalCountKey, f64>,
    class_type: &'a str,
    mq_fil: u8,
    info: &'a TruthReadInfo,
    detailed_counts: bool,
}

pub(crate) fn evaluate(args: EvaluateArgs) -> Result<()> {
    let started = Instant::now();
    fs::create_dir_all(&args.out_dir)
        .with_context(|| format!("failed to create output dir {}", args.out_dir.display()))?;
    let threads = args.threads.max(1);
    let alignment_chunk_size = args.alignment_chunk_size.max(1);
    eprintln!("[evaluate] load reference");
    let transcriptome = ReferenceTranscriptome::load(
        &args.genome,
        &args.annotation,
        LoadOptions {
            min_len: args.min_len,
            max_transcripts: args.max_transcripts,
            ..LoadOptions::default()
        },
    )?;
    eprintln!(
        "[evaluate] build feature index ({:.1}s)",
        started.elapsed().as_secs_f64()
    );
    let features = FeatureIndex::build(build_features(&transcriptome));
    eprintln!(
        "[evaluate] load truth reads ({:.1}s)",
        started.elapsed().as_secs_f64()
    );
    let truth_reads = load_truth_reads(&args.truth_reads, args.truth_mate.as_deref())?;
    validate_mate_filter(args.alignment_mate.as_deref(), "--alignment-mate")?;
    eprintln!(
        "[evaluate] load truth alignments ({:.1}s)",
        started.elapsed().as_secs_f64()
    );
    let truth_alignments = load_sam_alignments_filtered(
        &args.truth_alignments,
        None,
        args.truth_mate.as_deref(),
        None,
    )
    .with_context(|| {
        format!(
            "failed to load truth alignments {}",
            args.truth_alignments.display()
        )
    })?;
    eprintln!(
        "[evaluate] load input alignments ({:.1}s)",
        started.elapsed().as_secs_f64()
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("failed to initialize evaluator thread pool")?;
    let found_alignments = pool
        .install(|| {
            load_sam_alignments_chunked(
                &args.alignments,
                args.alignment_mate.as_deref(),
                args.strip_rname_suffix.as_deref(),
                alignment_chunk_size,
            )
        })
        .with_context(|| {
            format!(
                "failed to load input alignments {}",
                args.alignments.display()
            )
        })?;

    eprintln!(
        "[evaluate] build alignment maps ({:.1}s)",
        started.elapsed().as_secs_f64()
    );
    let mut found_by_key: HashMap<(String, String), SamAlignment> = HashMap::new();
    for aln in found_alignments {
        if aln.flag & 0x100 != 0 || aln.flag & 0x800 != 0 {
            continue;
        }
        found_by_key
            .entry((aln.qname.clone(), aln.mate.clone()))
            .or_insert(aln);
    }
    let truth_by_key: HashMap<(String, String), SamAlignment> = truth_alignments
        .into_iter()
        .map(|aln| ((aln.qname.clone(), aln.mate.clone()), aln))
        .collect();

    for (qname, mate) in truth_reads.keys() {
        if !truth_by_key.contains_key(&(qname.clone(), mate.clone())) {
            anyhow::bail!(
                "truth read qname={qname:?}, mate={mate:?} is missing from truth alignments {}",
                args.truth_alignments.display()
            );
        }
    }

    eprintln!(
        "[evaluate] score {} truth reads ({:.1}s)",
        truth_reads.len(),
        started.elapsed().as_secs_f64()
    );
    let truth_items: Vec<((String, String), TruthReadInfo)> = truth_reads.into_iter().collect();
    let progress_interval = args.progress_interval.max(1);
    let scored = AtomicU64::new(0);
    let score_context = ScoreContext {
        truth_by_key: &truth_by_key,
        found_by_key: &found_by_key,
        features: &features,
        junction_fuzz: args.junction_fuzz,
        min_mapq: args.min_mapq,
        detailed_counts: args.write_counts,
    };
    let counts = pool.install(|| {
        truth_items
            .par_chunks(10_000)
            .map(|chunk| {
                let mut local_counts = BTreeMap::new();
                for ((qname, mate), info) in chunk {
                    score_truth_read(&mut local_counts, qname, mate, info, &score_context);
                }
                let previous = scored.fetch_add(chunk.len() as u64, Ordering::Relaxed);
                let current = previous + chunk.len() as u64;
                if current / progress_interval > previous / progress_interval {
                    let elapsed = started.elapsed().as_secs_f64();
                    eprintln!(
                        "[evaluate] scored {current}/{} truth reads ({:.0} reads/s total, {:.1}s)",
                        truth_items.len(),
                        current as f64 / elapsed,
                        elapsed
                    );
                }
                local_counts
            })
            .reduce(BTreeMap::new, merge_counts)
    });

    let counts_path = args.out_dir.join(format!("{}.counts.tsv", args.prefix));
    if args.write_counts {
        eprintln!(
            "[evaluate] write detailed counts ({:.1}s)",
            started.elapsed().as_secs_f64()
        );
        write_eval_counts(&counts_path, &counts)?;
    }
    let summary_path = args.out_dir.join(format!("{}.summary.tsv", args.prefix));
    eprintln!(
        "[evaluate] write summary ({:.1}s)",
        started.elapsed().as_secs_f64()
    );
    write_eval_summary(&summary_path, &counts)?;
    let read_diagnostics_path = args.out_dir.join(format!("{}.reads.tsv", args.prefix));
    if args.write_read_diagnostics {
        eprintln!(
            "[evaluate] write per-read diagnostics ({:.1}s)",
            started.elapsed().as_secs_f64()
        );
        write_read_diagnostics(
            &read_diagnostics_path,
            &truth_items,
            &truth_by_key,
            &found_by_key,
            &features,
            args.junction_fuzz,
        )?;
    }
    if args.write_counts {
        println!(
            "{{\"counts\":\"{}\",\"summary\":\"{}\",\"reads\":{}}}",
            counts_path.display(),
            summary_path.display(),
            if args.write_read_diagnostics {
                format!("\"{}\"", read_diagnostics_path.display())
            } else {
                "null".to_string()
            }
        );
    } else {
        println!(
            "{{\"counts\":null,\"summary\":\"{}\",\"reads\":{}}}",
            summary_path.display(),
            if args.write_read_diagnostics {
                format!("\"{}\"", read_diagnostics_path.display())
            } else {
                "null".to_string()
            }
        );
    }
    eprintln!("[evaluate] done ({:.1}s)", started.elapsed().as_secs_f64());
    Ok(())
}

fn score_truth_read(
    counts: &mut BTreeMap<EvalCountKey, f64>,
    qname: &str,
    mate: &str,
    info: &TruthReadInfo,
    context: &ScoreContext<'_>,
) {
    let key = (qname.to_string(), mate.to_string());
    let truth_aln = &context.truth_by_key[&key];
    let found_aln = context.found_by_key.get(&key);
    let true_features = feature_indices_for_tid(context.features, &info.transcript_id);
    let found_overlap_features = found_aln
        .map(|aln| overlapping_feature_indices(context.features, aln, context.junction_fuzz))
        .unwrap_or_default();
    let truth_class = classify_alignment_indices(
        truth_aln,
        context.features,
        true_features,
        context.junction_fuzz,
    );
    // Shared features supported by the truth alignment are exempt from FP only.
    let mut truth_ext_class = truth_class.clone();
    truth_ext_class.extend_from(classify_alignment_indices(
        truth_aln,
        context.features,
        &found_overlap_features,
        context.junction_fuzz,
    ));
    let found_class_raw = found_aln
        .map(|aln| {
            classify_alignment_indices(
                aln,
                context.features,
                &found_overlap_features,
                context.junction_fuzz,
            )
        })
        .unwrap_or_default();
    let found_class_mq = found_aln
        .filter(|aln| !aln.unmapped && aln.mapq >= context.min_mapq)
        .map(|aln| {
            classify_alignment_indices(
                aln,
                context.features,
                &found_overlap_features,
                context.junction_fuzz,
            )
        })
        .unwrap_or_default();
    for (mq_fil, found_class) in [(0_u8, found_class_raw), (1_u8, found_class_mq)] {
        for class_type in ["tx", "fx", "don", "acc", "spl"] {
            let mut count_context = CountContext {
                counts,
                class_type,
                mq_fil,
                info,
                detailed_counts: context.detailed_counts,
            };
            add_set_counts(
                &mut count_context,
                truth_class.get(class_type),
                truth_ext_class.get(class_type),
                found_class.get(class_type),
            );
        }
    }
}

fn merge_counts(
    mut left: BTreeMap<EvalCountKey, f64>,
    right: BTreeMap<EvalCountKey, f64>,
) -> BTreeMap<EvalCountKey, f64> {
    for (key, value) in right {
        *left.entry(key).or_insert(0.0) += value;
    }
    left
}

fn add_set_counts(
    context: &mut CountContext<'_>,
    truth: &BTreeSet<String>,
    truth_ext: &BTreeSet<String>,
    found: &BTreeSet<String>,
) {
    for fid in truth.intersection(found) {
        increment_count(context, fid, "TP", 1.0);
    }
    for fid in truth.difference(found) {
        increment_count(context, fid, "FN", 1.0);
    }
    let fp: Vec<&String> = found.difference(truth_ext).collect();
    if !fp.is_empty() {
        // Each read contributes at most one weighted FP per feature class.
        let weight = 1.0 / fp.len() as f64;
        for fid in fp {
            increment_count(context, fid, "FP", weight);
            increment_count(context, fid, "FP_raw", 1.0);
        }
    }
}

fn increment_count(context: &mut CountContext<'_>, fid: &str, classification: &str, value: f64) {
    let key = EvalCountKey {
        class_type: context.class_type.to_string(),
        mq_fil: context.mq_fil,
        fid: if context.detailed_counts {
            fid.to_string()
        } else {
            "*".to_string()
        },
        mate: context.info.mate.clone(),
        primary_conversion_bin: count_bin(context.info.n_primary_conversion, "primary_conversion"),
        secondary_conversion_bin: count_bin(
            context.info.n_secondary_conversion,
            "secondary_conversion",
        ),
        seqerr_bin: count_bin(context.info.n_seqerr, "seqerr"),
        classification: classification.to_string(),
    };
    *context.counts.entry(key).or_insert(0.0) += value;
}

fn count_bin(count: u64, prefix: &str) -> String {
    match count {
        0 => format!("{prefix}0"),
        1 => format!("{prefix}1"),
        _ => format!("{prefix}2p"),
    }
}

fn load_truth_reads(
    path: &Path,
    mate_filter: Option<&str>,
) -> Result<HashMap<(String, String), TruthReadInfo>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut out = HashMap::new();
    validate_mate_filter(mate_filter, "--truth-mate")?;
    for (idx, line) in BufReader::new(file).lines().enumerate() {
        let line = line?;
        if idx == 0 && line.starts_with("read_id\t") {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 18 {
            bail!("bad truth reads row {} in {}", idx + 1, path.display());
        }
        let mate = fields[4].to_string();
        if mate_filter.is_some_and(|filter| filter != mate) {
            continue;
        }
        let info = TruthReadInfo {
            qname: fields[1].to_string(),
            mate,
            transcript_id: fields[5].to_string(),
            is_spliced: fields[13] == "1",
            n_seqerr: fields[14].parse()?,
            n_primary_conversion: fields[15].parse()?,
            n_secondary_conversion: fields[16].parse()?,
        };
        out.insert((info.qname.clone(), info.mate.clone()), info);
    }
    Ok(out)
}
