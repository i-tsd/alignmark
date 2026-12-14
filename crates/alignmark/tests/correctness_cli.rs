use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT: AtomicU64 = AtomicU64::new(0);

struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "alignmark-cli-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_alignmark"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }
    fn reference(&self, strand: &str) {
        self.write("ref.fa", &format!(">chr1\n{}\n", "A".repeat(500)));
        self.write("ref.gtf", &format!(
            "chr1\ttest\texon\t1\t100\t.\t{strand}\t.\tgene_id \"g\"; transcript_id \"tx\";\nchr1\ttest\texon\t201\t400\t.\t{strand}\t.\tgene_id \"g\"; transcript_id \"tx\";\n"
        ));
    }
    fn sam(&self, name: &str, flag: u16, pos: u64, cigar: &str) {
        self.write(name, &format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\nq\t{flag}\tchr1\t{pos}\t60\t{cigar}\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\n"));
    }
    fn evaluate(&self) -> Output {
        self.run(&[
            "evaluate",
            "--genome",
            "ref.fa",
            "--annotation",
            "ref.gtf",
            "--truth-reads",
            "truth.tsv",
            "--truth-alignments",
            "truth.sam",
            "--alignments",
            "found.sam",
            "--out-dir",
            "out",
            "--junction-fuzz",
            "0",
        ])
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
fn failure(output: Output, expected: &str) {
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(expected), "{stderr}");
}

#[test]
fn simulation_rejects_zero_blocks_and_conflicting_splice_options() {
    let f = Fixture::new();
    failure(
        f.run(&[
            "simulate",
            "--genome",
            "missing",
            "--annotation",
            "missing",
            "--block-molecules",
            "0",
        ]),
        "invalid value '0'",
    );
    failure(
        f.run(&[
            "simulate",
            "--genome",
            "missing",
            "--annotation",
            "missing",
            "--intron-retention-rate",
            "0.5",
            "--splice-state-table",
            "missing",
        ]),
        "cannot be used with",
    );
}

#[test]
fn site_input_rejects_duplicates_and_insufficient_negative_universe() {
    let f = Fixture::new();
    f.write(
        "catalog.tsv",
        "site_id\tp_modified\tregion\np\t1\texon\nn\t0\texon\n",
    );
    let header = "site_id\tp\tcoverage\tcalled\teligibility\tfilter_status\n";
    f.write(
        "calls.tsv",
        &format!("{header}p\t1\t10\ttrue\ttrue\tcalled\np\t1\t10\ttrue\ttrue\tcalled\n"),
    );
    let args = [
        "evaluate-site",
        "--catalog",
        "catalog.tsv",
        "--calls",
        "calls.tsv",
        "--negative-sites-total",
        "1",
        "--out-dir",
        "out",
    ];
    failure(f.run(&args), "duplicate caller site_id \"p\"");
    f.write(
        "calls.tsv",
        &format!("{header}x\t1\t10\ttrue\ttrue\tcalled\ny\t1\t10\ttrue\ttrue\tcalled\n"),
    );
    failure(f.run(&args), "3 distinct negative sites");
    f.write(
        "calls.tsv",
        &format!("{header}p\t1\t10\ttrue\ttrue\tcalled\n"),
    );
    let output = f.run(&args);
    assert!(output.status.success(), "{:?}", output);
    let statuses = fs::read_to_string(f.0.join("out/site_eval.statuses.tsv")).unwrap();
    assert!(statuses.lines().any(|line| line
        .starts_with("p\tcalled\t1\t1\t0\ttrue\tcalled\t1\tpositive\t10\t1\texon\t1\t1\t")));
    let metrics = fs::read_to_string(f.0.join("out/site_eval.metrics.tsv")).unwrap();
    assert_eq!(
        metrics.lines().nth(1).unwrap(),
        "1\t1\t0\t1\t1\t0\t0\t0\t0\t1\t0\t0\t1\t0.1"
    );
}

#[test]
fn independent_junction_endpoints_and_missing_truth_join() {
    for strand in ["+", "-"] {
        for (pos, cigar, correct_plus) in [(91, "10M200N10M", "don"), (81, "10M110N10M", "acc")] {
            let f = Fixture::new();
            f.reference(strand);
            let flag = if strand == "+" { 0 } else { 16 };
            f.sam("truth.sam", flag, 91, "10M100N10M");
            f.sam("found.sam", flag, pos, cigar);
            f.write("truth.tsv", "read_id\tqname\tmolecule_id\toutput\tmate\ttranscript_id\tchrom\tstrand\tpos1\tend1\tcigar\ttx_start0\ttx_end0\tis_spliced\tn_seqerr\tn_primary_converted\tn_secondary_converted\tn_modified_retained\nq\tq\t1\tnone\tR2\ttx\tchr1\t+\t91\t210\t10M100N10M\t90\t110\t1\t0\t0\t0\t0\n");
            let output = f.evaluate();
            assert!(output.status.success(), "{:?}", output);
            let correct = if strand == "+" {
                correct_plus
            } else if correct_plus == "don" {
                "acc"
            } else {
                "don"
            };
            let summary = fs::read_to_string(f.0.join("out/eval.summary.tsv")).unwrap();
            assert_eq!(
                summary
                    .lines()
                    .skip(1)
                    .filter(|line| {
                        ["don", "acc", "spl"].contains(&line.split('\t').next().unwrap())
                    })
                    .count(),
                6
            );
            for line in summary.lines().skip(1) {
                let fields: Vec<_> = line.split('\t').collect();
                if ["don", "acc", "spl"].contains(&fields[0]) {
                    let expected = if fields[0] == correct {
                        ("1", "0")
                    } else {
                        ("0", "1")
                    };
                    assert_eq!((fields[6], fields[9]), expected, "{line}");
                }
            }
            f.write("truth.sam", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n");
            failure(
                f.evaluate(),
                "qname=\"q\", mate=\"R2\" is missing from truth alignments",
            );
        }
    }
}
