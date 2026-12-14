use crate::cli::EvaluateSiteArgs;
use anyhow::{Context, Result};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

#[derive(Debug)]
struct TruthSite {
    p_modified: f64,
    region: String,
    molecule_count: u64,
    modified_count: u64,
}

#[derive(Debug)]
struct SiteCall {
    p: String,
    coverage: String,
    called: bool,
    eligibility: String,
    filter_status: String,
}

#[derive(Debug)]
struct Metrics {
    precision: Option<f64>,
    recall: Option<f64>,
    empirical_fdr: Option<f64>,
    sites_in_truth: u64,
    sites_called_in_truth: u64,
    sites_uncalled_in_truth: u64,
    sites_not_emitted_in_truth: u64,
    sites_eligibility_failed_in_truth: u64,
    sites_tested_not_called_in_truth: u64,
    tp: u64,
    fp: u64,
    fn_count: u64,
    tn: u64,
    call_min_ratio: f64,
}

pub(crate) fn evaluate_site(args: EvaluateSiteArgs) -> Result<()> {
    fs::create_dir_all(&args.out_dir)?;
    let mut catalog = read_catalog(&args.catalog)?;
    for path in &args.truth_counts {
        for row in read_tsv(path)? {
            let row = row?;
            if let Some(site) = catalog.get_mut(&row["site_id"]) {
                site.molecule_count += row["molecule_count"].parse::<u64>()?;
                site.modified_count += row["modified_count"].parse::<u64>()?;
            }
        }
    }
    let calls = read_calls(&args.calls)?;
    let negative_observed = catalog
        .values()
        .filter(|site| site.p_modified <= args.call_min_ratio)
        .count()
        + calls
            .keys()
            .filter(|site_id| !catalog.contains_key(*site_id))
            .count();
    anyhow::ensure!(
        args.negative_sites_total >= negative_observed as u64,
        "--negative-sites-total ({}) is smaller than the {} distinct negative sites in the catalog and calls",
        args.negative_sites_total,
        negative_observed
    );
    let status_path = args.out_dir.join(format!("{}.statuses.tsv", args.prefix));
    let metrics_path = args.out_dir.join(format!("{}.metrics.tsv", args.prefix));
    let mut writer = BufWriter::new(File::create(&status_path)?);
    writeln!(writer, "site_id\tsite_status\tis_in_truth\tis_called\tis_zero_coverage\teligibility\tfilter_status\ttruth_p\ttruth_label\tcoverage\tp\tregion\tin_universe\tis_in_catalog\ttruth_molecule_count\ttruth_modified_count\tsampled_truth_p\tsampled_bias")?;

    let mut tp = 0_u64;
    let mut fp = 0_u64;
    let mut fn_count = 0_u64;
    let mut sites_called_in_truth = 0_u64;
    let mut sites_not_emitted_in_truth = 0_u64;
    let mut sites_eligibility_failed_in_truth = 0_u64;
    let mut sites_tested_not_called_in_truth = 0_u64;

    {
        let mut observe = |site_id: &str,
                           truth: Option<&TruthSite>,
                           call: Option<&SiteCall>|
         -> Result<()> {
            let truth_p = truth.map_or(0.0, |site| site.p_modified);
            let positive = truth_p > args.call_min_ratio;
            let called = call.is_some_and(|site| site.called);
            if called && positive {
                tp += 1;
            } else if called {
                fp += 1;
            } else if positive {
                fn_count += 1;
            }

            let coverage = call.map_or("NA", |site| site.coverage.as_str());
            let p = call.map_or("NA", |site| site.p.as_str());
            let filter_status =
                call.map_or("below_pileup_support", |site| site.filter_status.as_str());
            let in_truth = positive;
            if in_truth {
                sites_called_in_truth += u64::from(called);
                sites_not_emitted_in_truth += u64::from(call.is_none());
                sites_eligibility_failed_in_truth +=
                    u64::from(filter_status == "eligibility_failed");
                sites_tested_not_called_in_truth += u64::from(filter_status == "tested_not_called");
            }
            let site_status = if called {
                "called"
            } else if call.is_none() {
                "not_emitted"
            } else if coverage == "0" {
                "zero_coverage"
            } else {
                "uncalled"
            };
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t1\t{}\t{}\t{}\t{}\t{}",
                site_id,
                site_status,
                u8::from(in_truth),
                u8::from(called),
                u8::from(coverage == "0"),
                call.map_or("false", |site| site.eligibility.as_str()),
                filter_status,
                truth_p,
                if positive { "positive" } else { "negative" },
                coverage,
                p,
                truth.map_or("background", |site| site.region.as_str()),
                u8::from(truth.is_some()),
                truth.map_or(0, |site| site.molecule_count),
                truth.map_or(0, |site| site.modified_count),
                metric(truth.and_then(|site| fraction(site.modified_count, site.molecule_count))),
                metric(
                    truth
                        .and_then(|site| fraction(site.modified_count, site.molecule_count))
                        .and_then(|sampled| p
                            .parse::<f64>()
                            .ok()
                            .map(|estimate| estimate - sampled))
                ),
            )?;
            Ok(())
        };
        for (site_id, call) in &calls {
            observe(site_id, catalog.get(site_id), Some(call))?;
        }
        for (site_id, truth) in &catalog {
            if !calls.contains_key(site_id) {
                observe(site_id, Some(truth), None)?;
            }
        }
    }
    writer.flush()?;

    let sites_in_truth = tp + fn_count;
    let metrics = Metrics {
        precision: fraction(tp, tp + fp),
        recall: fraction(tp, tp + fn_count),
        empirical_fdr: fraction(fp, tp + fp),
        sites_in_truth,
        sites_called_in_truth,
        sites_uncalled_in_truth: sites_in_truth - sites_called_in_truth,
        sites_not_emitted_in_truth,
        sites_eligibility_failed_in_truth,
        sites_tested_not_called_in_truth,
        tp,
        fp,
        fn_count,
        tn: args.negative_sites_total - fp,
        call_min_ratio: args.call_min_ratio,
    };
    write_metrics(&metrics_path, &metrics)?;
    Ok(())
}

fn read_calls(path: &Path) -> Result<BTreeMap<String, SiteCall>> {
    let mut calls = BTreeMap::new();
    for row in read_tsv(path)? {
        let row = row?;
        let site_id = &row["site_id"];
        anyhow::ensure!(
            !calls.contains_key(site_id),
            "duplicate caller site_id {site_id:?} in {}",
            path.display()
        );
        calls.insert(
            site_id.clone(),
            SiteCall {
                p: value_or_na(&row["p"]),
                coverage: value_or_na(&row["coverage"]),
                called: row["called"] == "true",
                eligibility: row["eligibility"].clone(),
                filter_status: row["filter_status"].clone(),
            },
        );
    }
    Ok(calls)
}

fn fraction(numerator: u64, denominator: u64) -> Option<f64> {
    (denominator > 0).then_some(numerator as f64 / denominator as f64)
}

fn read_catalog(path: &Path) -> Result<BTreeMap<String, TruthSite>> {
    read_tsv(path)?
        .map(|row| {
            let row = row?;
            Ok((
                row["site_id"].clone(),
                TruthSite {
                    p_modified: row["p_modified"].parse()?,
                    region: row["region"].clone(),
                    molecule_count: 0,
                    modified_count: 0,
                },
            ))
        })
        .collect()
}

fn value_or_na(value: &str) -> String {
    if value.is_empty() {
        "NA".to_string()
    } else {
        value.to_string()
    }
}

fn read_tsv(path: &Path) -> Result<impl Iterator<Item = Result<BTreeMap<String, String>>>> {
    let mut lines = BufReader::new(
        File::open(path).with_context(|| format!("failed to open {}", path.display()))?,
    )
    .lines();
    let header: Vec<String> = lines
        .next()
        .unwrap()?
        .split('\t')
        .map(str::to_string)
        .collect();
    Ok(lines.map(move |line| {
        let values: Vec<String> = line?.split('\t').map(str::to_string).collect();
        Ok(header.iter().cloned().zip(values).collect())
    }))
}

fn write_metrics(path: &Path, metrics: &Metrics) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(writer, "precision\trecall\tempirical_fdr\tsites_in_truth\tsites_called_in_truth\tsites_uncalled_in_truth\tsites_not_emitted_in_truth\tsites_eligibility_failed_in_truth\tsites_tested_not_called_in_truth\ttp\tfp\tfn\ttn\tcall_min_ratio")?;
    writeln!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        metric(metrics.precision),
        metric(metrics.recall),
        metric(metrics.empirical_fdr),
        metrics.sites_in_truth,
        metrics.sites_called_in_truth,
        metrics.sites_uncalled_in_truth,
        metrics.sites_not_emitted_in_truth,
        metrics.sites_eligibility_failed_in_truth,
        metrics.sites_tested_not_called_in_truth,
        metrics.tp,
        metrics.fp,
        metrics.fn_count,
        metrics.tn,
        metrics.call_min_ratio,
    )?;
    Ok(())
}

fn metric(value: Option<f64>) -> String {
    value.map_or_else(|| "NA".to_string(), |number| number.to_string())
}
