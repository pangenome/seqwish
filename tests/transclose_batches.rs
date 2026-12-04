// Graphs of inputs longer than one transitive closure batch (-B): aligned bases must share a graph base
use std::process::Command;

/// Run the seqwish binary and return the total length of the GFA segments
fn graph_bp(name: &str, fasta: &str, paf: &str, batch: &str) -> usize {
    let dir = std::env::temp_dir().join(format!("seqwish_batches_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("t.fa"), fasta).unwrap();
    std::fs::write(dir.join("t.paf"), paf).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_seqwish"))
        .current_dir(&dir)
        .args(["-s", "t.fa", "-p", "t.paf", "-B", batch, "-g", "t.gfa"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let gfa = std::fs::read_to_string(dir.join("t.gfa")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    gfa.lines()
        .filter(|line| line.starts_with("S\t"))
        .map(|line| line.split('\t').nth(2).unwrap().len())
        .sum()
}

/// The first base of `a` is not in the closure of the batch that holds the alignment
#[test]
fn alignment_away_from_sequence_start() {
    let fasta = ">a\nCCTGAAGTCTGATTACAGGCTTAACGGTCA\n>b\nGATTACAGGCTTAACGGTCA\n";
    let paf = "a\t30\t10\t30\t+\tb\t20\t0\t20\t20\t20\t60\tcg:Z:20=\n";
    assert_eq!(graph_bp("start", fasta, paf, "5"), 30);
}

/// An aligned run starts outside the closure of a batch that holds its later bases
#[test]
fn alignment_run_crossing_batches() {
    let fasta = ">s0\nACCTAGGCAGAGAATGCTATAGATTGGAACTTGGTGTCTACGGCATTATAATTCCATCCC\n\
                 >s1\nATCCTAGGCAGAGAATATATGGATTGGAACTTGTCTACGGCATTATAATCCTATCCC\n\
                 >s2\nACCTAGGCAGAGAATGTATGGATTGGAACTTGGTGTCTACGGGATTATAATATCCATCCC\n\
                 >s3\nACCTAGGCAGAAAATGTAATGGATTGGAACTTGGTGTCTACGGCATTATAATTCCATCCC\n";
    let paf = "s1\t57\t14\t29\t+\ts2\t60\t13\t28\t14\t15\t60\tcg:Z:2=1X12=\n\
               s2\t60\t0\t60\t+\ts3\t60\t0\t60\t57\t61\t60\tcg:Z:11=1X5=1D25=1X8=1I8=\n";
    assert_eq!(graph_bp("crossing", fasta, paf, "100"), 166);
}
