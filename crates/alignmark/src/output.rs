use crate::cli::{SimulateArgs, TruthFormat};
use alignmark::{
    ConversionEventKind, ConversionOutputPlan, LibraryLayout, MateRole, ModificationState,
    SequencingErrorKind, SequencingErrorVariant,
};
use anyhow::{Context, Result};
use flate2::write::GzEncoder;
use flate2::Compression;
use rust_htslib::bam::{self as hts_bam, header::HeaderRecord};
use serde::Serialize;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

#[derive(Debug, Serialize)]
pub(crate) struct ConversionOutputSummary {
    pub(crate) output_name: String,
    pub(crate) substitution_rate: Option<f64>,
    pub(crate) fastq_r1: Option<String>,
    pub(crate) fastq_r2: String,
    pub(crate) truth_path: String,
    pub(crate) truth_reads: Option<String>,
    pub(crate) truth_sites: Option<String>,
    pub(crate) reads_r1: u64,
    pub(crate) reads_r2: u64,
    pub(crate) sam_records: u64,
    pub(crate) template_bases: u64,
    pub(crate) substitution_opportunities: u64,
    pub(crate) substitution_errors: u64,
    pub(crate) insertion_errors: u64,
    pub(crate) deletion_errors: u64,
}

enum TruthWriter {
    Sam(BufWriter<File>),
    Bam(hts_bam::Writer),
}

impl TruthWriter {
    fn write_record(&mut self, record: &alignmark::MateTruthSamRecord) -> Result<()> {
        match self {
            Self::Sam(writer) => writeln!(writer, "{}", record.to_sam_line())?,
            Self::Bam(writer) => {
                let record =
                    hts_bam::Record::from_sam(writer.header(), record.to_sam_line().as_bytes())?;
                writer.write(&record)?;
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<()> {
        match self {
            Self::Sam(mut writer) => writer.flush()?,
            Self::Bam(writer) => drop(writer),
        }
        Ok(())
    }
}

pub(crate) struct ConversionOutputWriters {
    summary: ConversionOutputSummary,
    fastq_r1: Option<GzEncoder<BufWriter<File>>>,
    fastq_r2: GzEncoder<BufWriter<File>>,
    truth_writer: TruthWriter,
    truth_reads: Option<BufWriter<File>>,
    truth_sites: Option<BufWriter<File>>,
}

pub(crate) fn open_output_writers(
    args: &SimulateArgs,
    write_read_truth: bool,
    output_prefix: &str,
    layout: LibraryLayout,
    plans: &[ConversionOutputPlan],
    error_variants: &[SequencingErrorVariant],
    reference: (&[String], &[usize]),
) -> Result<BTreeMap<String, ConversionOutputWriters>> {
    let (ref_names, ref_lengths) = reference;
    let mut outputs = BTreeMap::new();
    for plan in plans {
        for error_variant in error_variants {
            let output_name = error_variant.output_name(&plan.name);
            let stem = format!("{output_prefix}.{output_name}");
            let fastq_r1_path = matches!(layout, LibraryLayout::PairedEnd)
                .then(|| args.out_dir.join(format!("{stem}.R1.fastq.gz")));
            let fastq_r2_path = args.out_dir.join(format!("{stem}.R2.fastq.gz"));
            let truth_reads_path = args.out_dir.join(format!("{stem}.truth.reads.tsv"));
            let truth_sites_path = args.out_dir.join(format!("{stem}.truth.sites.tsv"));
            let fastq_r1 = fastq_r1_path
                .as_ref()
                .map(|path| create_gzip_writer(path))
                .transpose()?;
            let fastq_r2 = create_gzip_writer(&fastq_r2_path)?;
            let (truth_path, truth_writer) = match args.truth_format {
                TruthFormat::Sam => {
                    let path = args.out_dir.join(format!("{stem}.truth.sam"));
                    let mut writer = create_bufwriter(&path)?;
                    write_sam_header(&mut writer, ref_names, ref_lengths)?;
                    (path.display().to_string(), TruthWriter::Sam(writer))
                }
                TruthFormat::Bam => {
                    let path = args.out_dir.join(format!("{stem}.truth.bam"));
                    (
                        path.display().to_string(),
                        TruthWriter::Bam(open_bam_writer(&path, ref_names, ref_lengths)?),
                    )
                }
            };
            let (truth_reads, truth_sites) = if write_read_truth {
                let mut reads = create_bufwriter(&truth_reads_path)?;
                writeln!(reads, "read_id\tqname\tmolecule_id\toutput\tmate\ttranscript_id\tchrom\tstrand\tpos1\tend1\tcigar\ttx_start0\ttx_end0\tis_spliced\tn_seqerr\tn_primary_converted\tn_secondary_converted\tn_modified_retained\tisoform_id\tlabel_state")?;
                let mut sites = create_bufwriter(&truth_sites_path)?;
                writeln!(sites, "read_id\toutput\tmate\tsite_id\ttranscript_id\ttx_pos0\tchrom\tgenomic_pos1\ttranscript_strand\tp_modified\tmolecule_state\tconversion_event\tobserved_base\tquery_pos0\tbaseq")?;
                (Some(reads), Some(sites))
            } else {
                (None, None)
            };
            outputs.insert(
                output_name.clone(),
                ConversionOutputWriters {
                    summary: ConversionOutputSummary {
                        output_name,
                        substitution_rate: error_variant.substitution_rate,
                        fastq_r1: fastq_r1_path.map(|path| path.display().to_string()),
                        fastq_r2: fastq_r2_path.display().to_string(),
                        truth_path,
                        truth_reads: write_read_truth
                            .then(|| truth_reads_path.display().to_string()),
                        truth_sites: write_read_truth
                            .then(|| truth_sites_path.display().to_string()),
                        reads_r1: 0,
                        reads_r2: 0,
                        sam_records: 0,
                        template_bases: 0,
                        substitution_opportunities: 0,
                        substitution_errors: 0,
                        insertion_errors: 0,
                        deletion_errors: 0,
                    },
                    fastq_r1,
                    fastq_r2,
                    truth_writer,
                    truth_reads,
                    truth_sites,
                },
            );
        }
    }
    Ok(outputs)
}

pub(crate) fn finish_output_writers(
    writers: BTreeMap<String, ConversionOutputWriters>,
) -> Result<Vec<ConversionOutputSummary>> {
    let mut summaries = Vec::new();
    for (_, mut writer) in writers {
        writer.fastq_r2.try_finish()?;
        if let Some(fastq_r1) = writer.fastq_r1.as_mut() {
            fastq_r1.try_finish()?;
        }
        writer.truth_writer.finish()?;
        if let Some(mut output) = writer.truth_reads {
            output.flush()?;
        }
        if let Some(mut output) = writer.truth_sites {
            output.flush()?;
        }
        summaries.push(writer.summary);
    }
    Ok(summaries)
}

pub(crate) fn write_materialized_outputs(
    writers: &mut BTreeMap<String, ConversionOutputWriters>,
    outputs: &[alignmark::ConversionReadOutput],
    label_state: Option<bool>,
) -> Result<()> {
    for output in outputs {
        let writer = writers.get_mut(&output.output_name).unwrap();
        writer.truth_writer.write_record(&output.truth_sam)?;
        match output.mate.role {
            MateRole::R1 => {
                let fastq = writer.fastq_r1.as_mut().unwrap();
                output.fastq.write_to(fastq)?;
                writer.summary.reads_r1 += 1;
            }
            MateRole::R2 => {
                output.fastq.write_to(&mut writer.fastq_r2)?;
                writer.summary.reads_r2 += 1;
            }
        }
        if let Some(truth_reads) = writer.truth_reads.as_mut() {
            write_truth_read_row(truth_reads, output, label_state)?;
        }
        if let Some(truth_sites) = writer.truth_sites.as_mut() {
            write_truth_site_rows(truth_sites, output)?;
        }
        writer.summary.sam_records += 1;
        writer.summary.template_bases += output.mate.sequence.len() as u64;
        let deletions = output
            .sequencing_errors
            .iter()
            .filter(|event| event.kind == SequencingErrorKind::Deletion)
            .count() as u64;
        writer.summary.substitution_opportunities += output.mate.sequence.len() as u64 - deletions;
        for event in &output.sequencing_errors {
            match event.kind {
                SequencingErrorKind::Substitution => writer.summary.substitution_errors += 1,
                SequencingErrorKind::Insertion => writer.summary.insertion_errors += 1,
                SequencingErrorKind::Deletion => writer.summary.deletion_errors += 1,
            }
        }
    }
    Ok(())
}

fn write_truth_site_rows(
    writer: &mut impl Write,
    output: &alignmark::ConversionReadOutput,
) -> Result<()> {
    for covered in &output.covered_sites {
        if covered.tx_pos0 < output.mate.tx_start0 || covered.tx_pos0 >= output.mate.tx_end0 {
            continue;
        }
        let event = output
            .conversion_events
            .iter()
            .find(|event| event.tx_pos0 == covered.tx_pos0);
        let event_label = event
            .map(|event| match event.kind {
                ConversionEventKind::Converted => "converted",
                ConversionEventKind::RetainedModified => "retained_modified",
                ConversionEventKind::LeakConverted => "leak_converted",
                ConversionEventKind::Unconverted => "unconverted",
                ConversionEventKind::SecondaryConverted => "secondary_converted",
            })
            .unwrap_or("no_conversion");
        let state = match covered.state {
            ModificationState::Modified => "modified",
            ModificationState::Unmodified => "unmodified",
        };
        let (chrom, genomic_pos1, strand) =
            project_transcript_site(&output.mate.genomic_blocks, covered.tx_pos0)?;
        let (base, query_pos0, baseq) =
            observed_site_fields(&output.mate, &output.sequenced, covered.insert_offset0);
        writeln!(
            writer,
            "{}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            output.mate.name,
            output.output_name,
            output.mate.role,
            covered.site_id(),
            output.mate.transcript_id,
            covered.tx_pos0,
            chrom,
            genomic_pos1,
            strand,
            covered.site.p_modified,
            state,
            event_label,
            base,
            query_pos0,
            baseq,
        )?;
    }
    Ok(())
}

fn observed_site_fields(
    mate: &alignmark::MateTemplate,
    sequenced: &alignmark::SequencedRead,
    insert_offset0: u64,
) -> (String, String, String) {
    let Some(relative) = insert_offset0.checked_sub(mate.insert_start0) else {
        return ("NA".into(), "NA".into(), "NA".into());
    };
    let relative = relative as usize;
    let Some(template_offset) = (if mate.reverse_complemented_from_insert {
        mate.sequence.len().checked_sub(relative + 1)
    } else {
        Some(relative)
    }) else {
        return ("NA".into(), "NA".into(), "NA".into());
    };
    let mut template_cursor = 0_usize;
    let mut read_cursor = 0_usize;
    for op in &sequenced.alignment_ops {
        match op.op {
            'M' => {
                let len = op.len as usize;
                if (template_cursor..template_cursor + len).contains(&template_offset) {
                    let query = read_cursor + template_offset - template_cursor;
                    return (
                        String::from_utf8_lossy(&[sequenced.sequence[query]]).into_owned(),
                        query.to_string(),
                        sequenced.qualities[query].saturating_sub(33).to_string(),
                    );
                }
                template_cursor += len;
                read_cursor += len;
            }
            'D' => {
                let len = op.len as usize;
                if (template_cursor..template_cursor + len).contains(&template_offset) {
                    return ("NA".into(), "NA".into(), "NA".into());
                }
                template_cursor += len;
            }
            'I' => read_cursor += op.len as usize,
            _ => return ("NA".into(), "NA".into(), "NA".into()),
        }
    }
    ("NA".into(), "NA".into(), "NA".into())
}

fn project_transcript_site(
    blocks: &[alignmark::TranscriptProjectionBlock],
    tx_pos0: u64,
) -> Result<(&str, u64, char)> {
    let block = blocks
        .iter()
        .find(|block| block.tx_start0 <= tx_pos0 && tx_pos0 < block.tx_end0)
        .unwrap();
    let offset = tx_pos0 - block.tx_start0;
    let pos1 = if block.strand.as_char() == '+' {
        block.genome_start1 + offset
    } else {
        block.genome_end1 - offset
    };
    Ok((&block.chrom, pos1, block.strand.as_char()))
}

fn write_truth_read_row(
    writer: &mut impl Write,
    output: &alignmark::ConversionReadOutput,
    label_state: Option<bool>,
) -> Result<()> {
    let molecule_id = output
        .mate
        .name
        .split(":mol:")
        .nth(1)
        .unwrap()
        .split(':')
        .next()
        .unwrap();
    let mate = match output.mate.role {
        MateRole::R1 => "R1",
        MateRole::R2 => "R2",
    };
    let covered = output.conversion_events.iter().filter(|event| {
        output.mate.insert_start0 <= event.insert_offset0
            && event.insert_offset0 < output.mate.insert_end0
    });
    let mut converted = 0_u64;
    let mut secondary = 0_u64;
    let mut retained = 0_u64;
    for event in covered {
        match event.kind {
            ConversionEventKind::Converted | ConversionEventKind::LeakConverted => converted += 1,
            ConversionEventKind::SecondaryConverted => secondary += 1,
            ConversionEventKind::RetainedModified => retained += 1,
            ConversionEventKind::Unconverted => {}
        }
    }
    let strand = if output.truth_sam.flag & 0x10 != 0 {
        "-"
    } else {
        "+"
    };
    let end1 = sam_reference_end(output.truth_sam.pos1, &output.truth_sam.cigar)?;
    writeln!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        output.mate.name,
        output.truth_sam.qname,
        molecule_id,
        output.output_name,
        mate,
        output.mate.transcript_id,
        output.truth_sam.rname,
        strand,
        output.truth_sam.pos1,
        end1,
        output.truth_sam.cigar,
        output.mate.tx_start0,
        output.mate.tx_end0,
        u8::from(output.truth_sam.cigar.contains('N')),
        output.sequencing_errors.len(),
        converted,
        secondary,
        retained,
        output.mate.isoform_id,
        match label_state {
            Some(true) => "1",
            Some(false) => "0",
            None => "NA",
        },
    )?;
    Ok(())
}

fn sam_reference_end(pos1: u64, cigar: &str) -> Result<u64> {
    let mut number = 0_u64;
    let mut consumed = 0_u64;
    for byte in cigar.bytes() {
        if byte.is_ascii_digit() {
            number = number * 10 + u64::from(byte - b'0');
        } else {
            if matches!(byte as char, 'M' | 'D' | 'N' | '=' | 'X') {
                consumed += number;
            }
            number = 0;
        }
    }
    Ok(if consumed == 0 {
        pos1
    } else {
        pos1 + consumed - 1
    })
}

pub(crate) fn create_bufwriter(path: &Path) -> Result<BufWriter<File>> {
    File::create(path)
        .map(BufWriter::new)
        .with_context(|| format!("failed to create {}", path.display()))
}

fn create_gzip_writer(path: &Path) -> Result<GzEncoder<BufWriter<File>>> {
    Ok(GzEncoder::new(create_bufwriter(path)?, Compression::new(1)))
}

fn write_sam_header(
    writer: &mut impl Write,
    ref_names: &[String],
    ref_lengths: &[usize],
) -> Result<()> {
    writeln!(writer, "@HD\tVN:1.6\tSO:unknown")?;
    for (name, length) in ref_names.iter().zip(ref_lengths) {
        writeln!(writer, "@SQ\tSN:{name}\tLN:{length}")?;
    }
    writeln!(
        writer,
        "@PG\tID:alignmark\tPN:alignmark\tVN:{}",
        env!("CARGO_PKG_VERSION")
    )?;
    Ok(())
}

fn open_bam_writer(
    path: &Path,
    ref_names: &[String],
    ref_lengths: &[usize],
) -> Result<hts_bam::Writer> {
    let mut header = hts_bam::Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "unknown"),
    );
    for (name, length) in ref_names.iter().zip(ref_lengths) {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", name)
                .push_tag(b"LN", length),
        );
    }
    header.push_record(
        HeaderRecord::new(b"PG")
            .push_tag(b"ID", "alignmark")
            .push_tag(b"PN", "alignmark")
            .push_tag(b"VN", env!("CARGO_PKG_VERSION")),
    );
    hts_bam::Writer::from_path(path, &header, hts_bam::Format::Bam)
        .with_context(|| format!("failed to create {}", path.display()))
}

pub(crate) fn write_json(path: &Path, value: &impl Serialize, pretty: bool) -> Result<()> {
    let mut writer = create_bufwriter(path)?;
    if pretty {
        serde_json::to_writer_pretty(&mut writer, value)?;
    } else {
        serde_json::to_writer(&mut writer, value)?;
    }
    writer.write_all(b"\n")?;
    writer.flush()?;
    Ok(())
}
