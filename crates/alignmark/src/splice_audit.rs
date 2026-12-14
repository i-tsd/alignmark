use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use annotate_lib::fasta::GenomeReader;
use annotate_lib::gtf::AnnotationDb;
use annotate_lib::strand::reverse_complement;
use anyhow::{bail, Context, Result};
use clap::{ArgAction, Args};
use serde::Serialize;

use crate::sam::{
    load_sam_alignments_chunked, load_sam_alignments_filtered, validate_mate_filter, SamAlignment,
};

#[derive(Debug, Args)]
pub(crate) struct AuditSpliceArgs {
    #[arg(long, help_heading = "I/O")]
    genome: PathBuf,
    #[arg(long, help_heading = "I/O")]
    annotation: PathBuf,
    #[arg(long, help_heading = "I/O")]
    truth_sam: PathBuf,
    #[arg(long, help_heading = "I/O")]
    sam: PathBuf,
    #[arg(
        long,
        default_value = "alignmark_splice_audit_out",
        help_heading = "I/O"
    )]
    out_dir: PathBuf,
    #[arg(long, default_value = "splice_audit", help_heading = "I/O")]
    prefix: String,
    #[arg(
        long,
        help = "Optional annotation used at indexing time to report junction support.",
        help_heading = "Index"
    )]
    index_annotation: Option<PathBuf>,
    #[arg(long, default_value_t = 5, help_heading = "Evaluation")]
    junction_fuzz: u64,
    #[arg(long, default_value_t = 0, help_heading = "Evaluation")]
    min_mapq: u8,
    #[arg(long, help_heading = "Evaluation")]
    truth_mate: Option<String>,
    #[arg(long, help_heading = "Evaluation")]
    sam_mate: Option<String>,
    #[arg(long, help_heading = "Evaluation")]
    strip_rname_suffix: Option<String>,
    #[arg(long, default_value_t = 100_000, help_heading = "Performance")]
    sam_chunk_size: usize,
    #[arg(
        long,
        default_value_t = true,
        action = ArgAction::Set,
        help_heading = "Output"
    )]
    write_events: bool,
}

#[derive(Debug, Serialize)]
struct AuditOutput {
    events: Option<String>,
    summary: String,
    truth_alignments: usize,
    primary_mapper_alignments: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct JunctionKey {
    chrom: String,
    strand: char,
    start1: u64,
    end1: u64,
}

impl JunctionKey {
    fn from_alignment(genome: &GenomeReader, aln: &SamAlignment, start1: u64, end1: u64) -> Self {
        Self {
            chrom: canonical_chrom(genome, &aln.rname),
            strand: aln.feature_strand().as_char(),
            start1,
            end1,
        }
    }
}

#[derive(Debug, Default)]
struct JunctionCatalog {
    keys: HashSet<JunctionKey>,
}

impl JunctionCatalog {
    fn from_annotation(genome: &GenomeReader, path: &Path) -> Result<Self> {
        let db = AnnotationDb::from_annotation_path(path, false)
            .with_context(|| format!("failed to load annotation {}", path.display()))?;
        let mut keys = HashSet::new();
        for tx in &db.transcripts {
            let mut exons: Vec<_> = tx.exons.iter().collect();
            exons.sort_by_key(|exon| exon.start);
            for pair in exons.windows(2) {
                let left = pair[0];
                let right = pair[1];
                let start1 = left.end.saturating_add(1);
                let end1 = right.start.saturating_sub(1);
                if start1 > end1 {
                    continue;
                }
                keys.insert(JunctionKey {
                    chrom: canonical_chrom(genome, &tx.chrom),
                    strand: tx.strand.as_char(),
                    start1,
                    end1,
                });
            }
        }
        Ok(Self { keys })
    }

    fn contains(&self, key: &JunctionKey) -> bool {
        self.keys.contains(key)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct SummaryKey {
    category: String,
    motif: String,
    annotation_known: String,
    index_known: String,
    intron_bin: String,
    anchor_bin: String,
}

pub(crate) fn run(args: AuditSpliceArgs) -> Result<()> {
    validate_mate_filter(args.truth_mate.as_deref(), "--truth-mate")?;
    validate_mate_filter(args.sam_mate.as_deref(), "--sam-mate")?;
    fs::create_dir_all(&args.out_dir)
        .with_context(|| format!("failed to create {}", args.out_dir.display()))?;

    let genome = GenomeReader::from_path(&args.genome)
        .with_context(|| format!("failed to open genome FASTA {}", args.genome.display()))?;
    let annotation = JunctionCatalog::from_annotation(&genome, &args.annotation)?;
    let index_annotation = args
        .index_annotation
        .as_deref()
        .map(|path| JunctionCatalog::from_annotation(&genome, path))
        .transpose()?;

    let truth_alignments =
        load_sam_alignments_filtered(&args.truth_sam, None, args.truth_mate.as_deref(), None)?;
    let mapper_alignments = load_sam_alignments_chunked(
        &args.sam,
        args.sam_mate.as_deref(),
        args.strip_rname_suffix.as_deref(),
        args.sam_chunk_size,
    )?;

    let truth_by_key: HashMap<(String, String), SamAlignment> = truth_alignments
        .into_iter()
        .filter(|aln| aln.is_primary())
        .map(|aln| ((aln.qname.clone(), aln.mate.clone()), aln))
        .collect();
    let mut mapper_by_key = HashMap::new();
    for aln in mapper_alignments {
        if aln.is_primary() {
            mapper_by_key
                .entry((aln.qname.clone(), aln.mate.clone()))
                .or_insert(aln);
        }
    }

    let events_path = args.out_dir.join(format!("{}.events.tsv", args.prefix));
    let mut events_writer = args
        .write_events
        .then(|| create_writer(&events_path))
        .transpose()?;
    if let Some(writer) = events_writer.as_mut() {
        writeln!(
            writer,
            "qname\tmate\tcategory\ttruth_spliced\ttruth_chrom\ttruth_strand\ttruth_intron_start1\
\ttruth_intron_end1\tobserved_chrom\tobserved_strand\tobserved_intron_start1\
\tobserved_intron_end1\tintron_length\tleft_anchor\tright_anchor\tmapq\tmotif\
\tannotation_known\tindex_known"
        )?;
    }

    let mut summary = BTreeMap::new();
    for ((qname, mate), truth) in &truth_by_key {
        let mapper = mapper_by_key.get(&(qname.clone(), mate.clone()));
        let observed = mapper
            .filter(|aln| !aln.unmapped && aln.mapq >= args.min_mapq)
            .map(|aln| &aln.junctions)
            .cloned()
            .unwrap_or_default();
        let mut truth_matched = vec![false; truth.junctions.len()];

        if let Some(mapper) = mapper.filter(|aln| !aln.unmapped && aln.mapq >= args.min_mapq) {
            for (obs_idx, &(start1, end1)) in observed.iter().enumerate() {
                let mut matched_truth_idx = None;
                if same_alignment_space(&genome, mapper, truth) {
                    for (truth_idx, &(truth_start1, truth_end1)) in
                        truth.junctions.iter().enumerate()
                    {
                        if !truth_matched[truth_idx]
                            && junction_matches(
                                start1,
                                end1,
                                truth_start1,
                                truth_end1,
                                args.junction_fuzz,
                            )
                        {
                            matched_truth_idx = Some(truth_idx);
                            break;
                        }
                    }
                }
                let category = if let Some(idx) = matched_truth_idx {
                    truth_matched[idx] = true;
                    "true_positive"
                } else if truth.junctions.is_empty() {
                    "spurious_on_unspliced_truth"
                } else {
                    "wrong_junction"
                };
                let matched_truth_junction = matched_truth_idx.map(|idx| truth.junctions[idx]);
                let (left_anchor, right_anchor) = anchors_for_junction(&mapper.blocks, obs_idx);
                write_event(
                    events_writer.as_mut(),
                    &mut summary,
                    &genome,
                    &annotation,
                    index_annotation.as_ref(),
                    qname,
                    mate,
                    category,
                    truth,
                    Some(mapper),
                    matched_truth_junction,
                    Some((start1, end1)),
                    left_anchor,
                    right_anchor,
                )?;
            }
        }

        for (truth_idx, &(start1, end1)) in truth.junctions.iter().enumerate() {
            if !truth_matched[truth_idx] {
                let (left_anchor, right_anchor) = anchors_for_junction(&truth.blocks, truth_idx);
                write_event(
                    events_writer.as_mut(),
                    &mut summary,
                    &genome,
                    &annotation,
                    index_annotation.as_ref(),
                    qname,
                    mate,
                    "missed_truth_junction",
                    truth,
                    mapper,
                    Some((start1, end1)),
                    None,
                    left_anchor,
                    right_anchor,
                )?;
            }
        }
    }

    let summary_path = args.out_dir.join(format!("{}.summary.tsv", args.prefix));
    let mut summary_writer = create_writer(&summary_path)?;
    writeln!(
        summary_writer,
        "category\tmotif\tannotation_known\tindex_known\tintron_bin\tanchor_bin\tcount"
    )?;
    for (key, count) in summary {
        writeln!(
            summary_writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            key.category,
            key.motif,
            key.annotation_known,
            key.index_known,
            key.intron_bin,
            key.anchor_bin,
            count
        )?;
    }

    let output = AuditOutput {
        events: args.write_events.then(|| events_path.display().to_string()),
        summary: summary_path.display().to_string(),
        truth_alignments: truth_by_key.len(),
        primary_mapper_alignments: mapper_by_key.len(),
    };
    println!("{}", serde_json::to_string(&output)?);
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_event(
    writer: Option<&mut BufWriter<File>>,
    summary: &mut BTreeMap<SummaryKey, u64>,
    genome: &GenomeReader,
    annotation: &JunctionCatalog,
    index_annotation: Option<&JunctionCatalog>,
    qname: &str,
    mate: &str,
    category: &str,
    truth: &SamAlignment,
    mapper: Option<&SamAlignment>,
    truth_junction: Option<(u64, u64)>,
    observed_junction: Option<(u64, u64)>,
    left_anchor: u64,
    right_anchor: u64,
) -> Result<()> {
    let event_alignment = if observed_junction.is_some() {
        mapper.unwrap_or(truth)
    } else {
        truth
    };
    let (start1, end1) = observed_junction.or(truth_junction).ok_or_else(|| {
        anyhow::anyhow!("splice audit event must provide a truth or observed junction")
    })?;
    let key = JunctionKey::from_alignment(genome, event_alignment, start1, end1);
    let motif = motif_label(genome, &key)?;
    let annotation_known = annotation.contains(&key);
    let index_known = index_annotation.is_some_and(|catalog| catalog.contains(&key));
    *summary
        .entry(SummaryKey {
            category: category.to_string(),
            motif: motif.clone(),
            annotation_known: yes_no(annotation_known).to_string(),
            index_known: yes_no(index_known).to_string(),
            intron_bin: intron_bin(end1.saturating_sub(start1).saturating_add(1)).to_string(),
            anchor_bin: anchor_bin(left_anchor.min(right_anchor)).to_string(),
        })
        .or_insert(0) += 1;

    if let Some(writer) = writer {
        let (truth_start1, truth_end1) = truth_junction
            .map(|(start, end)| (start.to_string(), end.to_string()))
            .unwrap_or_else(|| (".".to_string(), ".".to_string()));
        let (observed_start1, observed_end1) = observed_junction
            .map(|(start, end)| (start.to_string(), end.to_string()))
            .unwrap_or_else(|| (".".to_string(), ".".to_string()));
        let (observed_chrom, observed_strand, mapq) = mapper
            .map(|aln| {
                (
                    aln.rname.as_str(),
                    aln.feature_strand().as_char(),
                    aln.mapq.to_string(),
                )
            })
            .unwrap_or((".", '.', ".".to_string()));
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            qname,
            mate,
            category,
            u8::from(!truth.junctions.is_empty()),
            truth.rname,
            truth.feature_strand().as_char(),
            truth_start1,
            truth_end1,
            observed_chrom,
            observed_strand,
            observed_start1,
            observed_end1,
            end1.saturating_sub(start1).saturating_add(1),
            left_anchor,
            right_anchor,
            mapq,
            motif,
            yes_no(annotation_known),
            yes_no(index_known),
        )?;
    }
    Ok(())
}

fn create_writer(path: &Path) -> Result<BufWriter<File>> {
    File::create(path)
        .map(BufWriter::new)
        .with_context(|| format!("failed to create {}", path.display()))
}

fn same_alignment_space(genome: &GenomeReader, left: &SamAlignment, right: &SamAlignment) -> bool {
    canonical_chrom(genome, &left.rname) == canonical_chrom(genome, &right.rname)
        && left.feature_strand() == right.feature_strand()
}

fn canonical_chrom(genome: &GenomeReader, chrom: &str) -> String {
    genome.resolve_chrom(chrom).unwrap_or(chrom).to_string()
}

fn junction_matches(
    observed_start1: u64,
    observed_end1: u64,
    truth_start1: u64,
    truth_end1: u64,
    fuzz: u64,
) -> bool {
    coord_diff(observed_start1, truth_start1) + coord_diff(observed_end1, truth_end1) <= fuzz
}

fn anchors_for_junction(blocks: &[(u64, u64)], junction_index: usize) -> (u64, u64) {
    let left = blocks
        .get(junction_index)
        .map(|&(start, end)| end.saturating_sub(start).saturating_add(1))
        .unwrap_or(0);
    let right = blocks
        .get(junction_index + 1)
        .map(|&(start, end)| end.saturating_sub(start).saturating_add(1))
        .unwrap_or(0);
    (left, right)
}

fn motif_label(genome: &GenomeReader, key: &JunctionKey) -> Result<String> {
    if key.start1 == 0 || key.end1 < key.start1.saturating_add(3) {
        return Ok("invalid".to_string());
    }
    let donor = genome.fetch_seq(
        &key.chrom,
        usize::try_from(key.start1 - 1)?,
        usize::try_from(key.start1)?,
    )?;
    let acceptor = genome.fetch_seq(
        &key.chrom,
        usize::try_from(key.end1 - 2)?,
        usize::try_from(key.end1 - 1)?,
    )?;
    let (donor, acceptor) = if key.strand == '+' {
        (donor, acceptor)
    } else {
        (reverse_complement(&acceptor), reverse_complement(&donor))
    };
    if donor.len() != 2 || acceptor.len() != 2 {
        bail!(
            "failed to extract 2-bp splice motif for {}:{}-{}",
            key.chrom,
            key.start1,
            key.end1
        );
    }
    let donor = String::from_utf8_lossy(&donor);
    let acceptor = String::from_utf8_lossy(&acceptor);
    Ok(classify_motif(&donor, &acceptor))
}

fn coord_diff(a: u64, b: u64) -> u64 {
    a.max(b) - a.min(b)
}

fn yes_no(value: bool) -> &'static str {
    if value {
        "yes"
    } else {
        "no"
    }
}

fn intron_bin(length: u64) -> &'static str {
    match length {
        0..=100 => "le100",
        101..=1_000 => "101_1k",
        1_001..=10_000 => "1k_10k",
        10_001..=100_000 => "10k_100k",
        _ => "gt100k",
    }
}

fn anchor_bin(anchor: u64) -> &'static str {
    match anchor {
        0 => "0",
        1..=4 => "1_4",
        5..=7 => "5_7",
        8..=11 => "8_11",
        _ => "ge12",
    }
}

fn classify_motif(donor: &str, acceptor: &str) -> String {
    match (donor, acceptor) {
        ("GT", "AG") => "canonical".to_string(),
        ("GC", "AG") => "gcag".to_string(),
        ("AT", "AC") => "atac".to_string(),
        _ => format!("noncanonical:{donor}-{acceptor}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn junction_matching_uses_total_boundary_distance() {
        assert!(junction_matches(101, 200, 103, 202, 4));
        assert!(!junction_matches(101, 200, 104, 202, 4));
    }

    #[test]
    fn anchor_bins_are_stable_at_decision_boundaries() {
        assert_eq!(anchor_bin(4), "1_4");
        assert_eq!(anchor_bin(5), "5_7");
        assert_eq!(anchor_bin(8), "8_11");
        assert_eq!(anchor_bin(12), "ge12");
    }

    #[test]
    fn motif_classification_names_the_supported_rare_classes() {
        assert_eq!(classify_motif("GT", "AG"), "canonical");
        assert_eq!(classify_motif("GC", "AG"), "gcag");
        assert_eq!(classify_motif("AT", "AC"), "atac");
        assert_eq!(classify_motif("CT", "AC"), "noncanonical:CT-AC");
    }
}
