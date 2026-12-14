//! Annotation source orchestration, format detection, and compressed text input.

use super::{
    bail, consume_gff_record_pass1, consume_gff_record_pass2, consume_gtf_line,
    finalize_annotation_db, parse_gff_records, AnnotationDb, AnnotationFormat,
    AnnotationFormatKind, AnnotationLoadReport, BTreeSet, BufRead, BufReader, File,
    Gff3IngestSummary, GffAliasRegistry, HashMap, MultiGzDecoder, PartialGene, PartialTranscript,
    Path, PathBuf, Result,
};
use anyhow::Context;

impl AnnotationDb {
    pub fn from_gtf_path<P: AsRef<Path>>(path: P, precompute_regions: bool) -> Result<Self> {
        Self::from_annotation_paths([path.as_ref().to_path_buf()], precompute_regions)
    }

    pub fn from_gff3_path<P: AsRef<Path>>(path: P, precompute_regions: bool) -> Result<Self> {
        Self::from_annotation_paths([path.as_ref().to_path_buf()], precompute_regions)
    }

    pub fn from_annotation_path<P: AsRef<Path>>(path: P, precompute_regions: bool) -> Result<Self> {
        Ok(Self::from_annotation_path_with_report(path, precompute_regions)?.0)
    }

    pub fn from_annotation_path_with_report<P: AsRef<Path>>(
        path: P,
        precompute_regions: bool,
    ) -> Result<(Self, AnnotationLoadReport)> {
        Self::from_annotation_paths_with_report([path.as_ref().to_path_buf()], precompute_regions)
    }

    pub fn from_annotation_paths<I, P>(paths: I, precompute_regions: bool) -> Result<Self>
    where
        I: IntoIterator<Item = P>,
        P: AsRef<Path>,
    {
        Ok(Self::from_annotation_paths_with_report(paths, precompute_regions)?.0)
    }

    pub fn from_annotation_paths_with_report<I, P>(
        paths: I,
        precompute_regions: bool,
    ) -> Result<(Self, AnnotationLoadReport)>
    where
        I: IntoIterator<Item = P>,
        P: AsRef<Path>,
    {
        let path_bufs: Vec<PathBuf> = paths
            .into_iter()
            .map(|p| p.as_ref().to_path_buf())
            .collect();
        if path_bufs.is_empty() {
            bail!("at least one annotation path is required");
        }
        let mut seen_inputs = BTreeSet::new();
        for path in &path_bufs {
            let key = path.display().to_string();
            if !seen_inputs.insert(key.clone()) {
                bail!(
                    "duplicate annotation input path provided more than once: {}",
                    key
                );
            }
        }

        let mut genes: HashMap<String, PartialGene> = HashMap::new();
        let mut transcripts: HashMap<String, PartialTranscript> = HashMap::new();
        let mut gene_sources: HashMap<String, String> = HashMap::new();
        let mut transcript_sources: HashMap<String, String> = HashMap::new();
        let mut gff_paths: Vec<PathBuf> = Vec::new();
        let mut source_order = 0usize;

        for path in &path_bufs {
            match detect_annotation_format(path.as_path())? {
                AnnotationFormat::Gtf => {
                    let reader = open_text_reader(path).with_context(|| {
                        format!("failed to open annotation: {}", path.display())
                    })?;
                    let source_name = path.display().to_string();
                    for (line_no, line) in reader.lines().enumerate() {
                        let line = line.with_context(|| {
                            format!(
                                "failed to read GTF line {} from {}",
                                line_no + 1,
                                path.display()
                            )
                        })?;
                        if line.is_empty() || line.starts_with('#') {
                            continue;
                        }
                        source_order += 1;
                        consume_gtf_line(
                            &line,
                            line_no + 1,
                            source_order,
                            &source_name,
                            &mut genes,
                            &mut transcripts,
                            &mut gene_sources,
                            &mut transcript_sources,
                        )
                        .with_context(|| {
                            format!(
                                "failed to parse GTF line {} from {}",
                                line_no + 1,
                                path.display()
                            )
                        })?;
                    }
                }
                AnnotationFormat::Gff3 => gff_paths.push(path.clone()),
            }
        }

        let mut report = AnnotationLoadReport {
            format_kind: if gff_paths.is_empty() {
                AnnotationFormatKind::Gtf
            } else {
                AnnotationFormatKind::Gff3
            },
            gff3: if gff_paths.is_empty() {
                None
            } else {
                Some(Gff3IngestSummary::default())
            },
        };
        let mut aliases = GffAliasRegistry::default();

        for path in &gff_paths {
            let records = parse_gff_records(path)
                .with_context(|| format!("failed to load annotation: {}", path.display()))?;
            let source_name = path.display().to_string();
            for record in &records {
                consume_gff_record_pass1(
                    record,
                    &source_name,
                    &mut genes,
                    &mut transcripts,
                    &mut gene_sources,
                    &mut transcript_sources,
                    &mut aliases,
                    report.gff3.as_mut(),
                )
                .with_context(|| {
                    format!(
                        "failed during GFF3 pass1 for {} record {}",
                        path.display(),
                        record.source_order
                    )
                })?;
            }
        }
        for path in &gff_paths {
            let records = parse_gff_records(path)
                .with_context(|| format!("failed to load annotation: {}", path.display()))?;
            let source_name = path.display().to_string();
            for record in &records {
                consume_gff_record_pass2(
                    record,
                    &source_name,
                    &mut genes,
                    &mut transcripts,
                    &mut gene_sources,
                    &mut transcript_sources,
                    &aliases,
                    report.gff3.as_mut(),
                )
                .with_context(|| {
                    format!(
                        "failed during GFF3 pass2 for {} record {}",
                        path.display(),
                        record.source_order
                    )
                })?;
            }
        }

        let db = finalize_annotation_db(genes, transcripts, precompute_regions)?;
        if let Some(gff3) = report.gff3.as_mut() {
            gff3.final_gene_count = db.genes.len();
            gff3.final_transcript_count = db.transcripts.len();
            gff3.zero_exon_shell_count = db.transcript_shells.len();
        }
        Ok((db, report))
    }
}
pub(super) fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path)?;
    if path
        .extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
    {
        let decoder = MultiGzDecoder::new(file);
        Ok(Box::new(BufReader::new(decoder)))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

pub fn sniff_annotation_format<P: AsRef<Path>>(path: P) -> Result<AnnotationFormatKind> {
    Ok(detect_annotation_format(path.as_ref())?.into())
}

fn detect_annotation_format(path: &Path) -> Result<AnnotationFormat> {
    let mut reader = open_text_reader(path)?;
    let mut line = String::new();
    for _ in 0..32 {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with("##gff-version 3") {
            return Ok(AnnotationFormat::Gff3);
        }
        if trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() != 9 {
            continue;
        }
        let attrs = cols[8];
        if attrs.contains("ID=") || attrs.contains("Parent=") {
            return Ok(AnnotationFormat::Gff3);
        }
        if attrs.contains("gene_id ") || attrs.contains("transcript_id ") {
            return Ok(AnnotationFormat::Gtf);
        }
    }
    Ok(match path.to_string_lossy().to_ascii_lowercase() {
        s if s.ends_with(".gff")
            || s.ends_with(".gff3")
            || s.ends_with(".gff.gz")
            || s.ends_with(".gff3.gz") =>
        {
            AnnotationFormat::Gff3
        }
        _ => AnnotationFormat::Gtf,
    })
}
