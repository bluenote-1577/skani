use assert_cmd::prelude::*; 
use reflection::Reflection;
use std::collections::HashMap;
use tsv::*;
 // Used for writing assertions
use serial_test::serial;
use std::process::Command; // Run programs
                           //
#[derive(Default, Clone, Debug, PartialEq)]
pub struct AniResult{
    pub ani: f32,
    pub align_fraction_query: f32,
    pub align_fraction_ref: f32,
    pub ref_file: String,
    pub query_file: String,
    pub query_contig: String,
    pub ref_contig: String,
}

fn run_skani<'a>(args: &'a [&str], stderr: bool) -> String{
    let mut cmd = Command::cargo_bin("skani").unwrap();
    let out = cmd
        .args(args)
        .output();
    let out_line;
    if stderr{
        out_line = std::str::from_utf8(&out.as_ref().unwrap().stderr).unwrap().to_string();
    }
    else{
        out_line = std::str::from_utf8(&out.as_ref().unwrap().stdout).unwrap().to_string();
    }
    return out_line
}

fn get_result_from_out(tsv_res : &str) -> Vec<AniResult>{
    let lines : Vec<&str> = tsv_res.lines().collect();
    let mut ret = vec![];
    for line in &lines[1..]{
        let line = line.split('\t').collect::<Vec<&str>>();
        if line.len() < 7{
            return ret;
        }
        ret.push(AniResult{
            ani: line[2].parse::<f32>().unwrap(),
            align_fraction_query: line[4].parse::<f32>().unwrap(),
            align_fraction_ref: line[3].parse::<f32>().unwrap(),
            ref_file: line[0].to_string(),
            query_file: line[1].to_string(),
            query_contig: line[5].to_string(),
            ref_contig: line[6].to_string(),
        });
    }
    ret
}

#[test]
fn fast_test_small_genomes() {
    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/viruses.fna"], false);
    let results = get_result_from_out(&out_line);
    assert!(results[0].ani > 99.0);
    assert!(results[0].ani < 99.9);
    assert!(results[1].ani > 99.9);

    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/viruses.fna", "--faster-small"], false);
    let results = get_result_from_out(&out_line);

    assert!(results[0].ani > 99.0);
    assert!(results[0].ani < 99.9);
    assert!(results[1].ani > 99.9);

    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/o157_reads.fastq"], false);
    let results = get_result_from_out(&out_line);
    println!("o157_reads, number of results without faster-small: {}", results.len());

    let out_line = run_skani(&["triangle", "-t", "1", "-i", "-E", "--small-genomes", "./test_files/o157_reads.fastq"], false);
    let results1 = get_result_from_out(&out_line);

    let out_line = run_skani(&["triangle","-t", "1",  "-i", "-E", "-c", "30", "-m", "200", "--faster-small", "./test_files/o157_reads.fastq"], false);
    let results2 = get_result_from_out(&out_line);

    assert!(results1 == results2);


    let out_line = run_skani(&["triangle", "-i", "-E", "--faster-small", "./test_files/o157_reads.fastq"], false);
    let results = get_result_from_out(&out_line);
    println!("o157_reads, number of results WITH faster-small: {}", results.len());
}

#[test]
fn test_diag_triangle(){
    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/viruses.fna", "--diagonal"], false);
    let results = get_result_from_out(&out_line);
    assert!(results[0].ani == 100.0);

    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/viruses.fna", "--diagonal", "--detailed"], false);
    let results = get_result_from_out(&out_line);
    assert!(results[0].ani == 100.0);

}

#[test]
fn fast_test_screen(){

    //Screening doesn't matter when -m is too high for markers to exist. But we should still get
    //results
    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/o157_reads.fastq", "-s","95", "-m", "1000000"], false);
    let results_s95 = get_result_from_out(&out_line);
    println!("rescue small heuristic with screen {}", results_s95.len());

    let out_line = run_skani(&["triangle", "-i", "-E", "./test_files/o157_reads.fastq", "-m", "10000000"], false);
    let results_nos = get_result_from_out(&out_line);
    println!("rescue small heuristic no screen {}", results_nos.len());

    let out_line = run_skani(&["dist", "--qi",  "./test_files/o157_reads.fastq", "./test_files/e.coli-EC590.fasta", "--faster-small"], false);
    let results = get_result_from_out(&out_line);
    println!("dist no rescue, no screen {}", results.len());

    let out_line = run_skani(&["dist", "--qi",  "./test_files/o157_reads.fastq", "./test_files/e.coli-EC590.fasta"], false);
    let results = get_result_from_out(&out_line);
    println!("dist rescue, no screen {}", results.len());

    let out_line = run_skani(&["dist", "--qi",  "./test_files/o157_reads.fastq", "./test_files/e.coli-EC590.fasta", "-s", "95", "--faster-small"], false);
    let results_s95_faster = get_result_from_out(&out_line);
    println!("no rescue, screen {}", results_s95_faster.len());

    let out_line = run_skani(&["dist", "--qi",  "./test_files/o157_reads.fastq", "./test_files/e.coli-EC590.fasta", "--faster-small", "-m",  "10000000000"], false);
    let results_s95_faster_large = get_result_from_out(&out_line);
    println!("no rescue, screen, 0 markers {}", results_s95_faster_large.len());

    assert!(results_s95.len() == results_nos.len());
    assert!(results_s95.len() > 0);
    assert!(results_s95_faster_large.len() == 0);
}

#[test]
fn fast_show_degenerate_inputs(){
    let out_line = run_skani(&["dist", "file_that_doesn't_exist", "file_that_doesn't_exist"], true);
    assert!(out_line.contains("WARN"));
    println!("{}", out_line);

    let out_line = run_skani(&["dist", "./test_files/query_list.txt", "./test_files/viruses.fna"], true);
    assert!(out_line.contains("WARN"));
    println!("{}", out_line);

    let out_line = run_skani(&["dist", "./test_files/query_list.txt", "list.txt"], true);
    assert!(out_line.contains("WARN"));
    println!("{}", out_line);

    let out_line = run_skani(&["dist", "./test_files/empty_fasta.fa", "./test_files/empty_fasta.fa"], true);
    assert!(out_line.contains("WARN"));
    println!("{}", out_line);

    let out_line = run_skani(&["dist", "--qi", "--ri", "./test_files/empty_fasta.fa", "./test_files/empty_fasta.fa"], true);
    assert!(out_line.contains("WARN"));
    println!("{}", out_line);

    //Ns don't get sketched. 
    let out_line = run_skani(&["dist", "./test_files/all_ns.fa", "./test_files/all_ns.fa"], true);
    println!("{}", out_line);
    let results = get_result_from_out(&out_line);
    assert!(results.len() == 0);

}

#[test]
fn test_dist_and_search_n_distinct_query_files_same_contig_name() {
    use std::collections::HashSet;
    use std::fs;

    let tmp_dir = std::env::temp_dir().join(format!(
        "skani_test_same_contig_name_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();

    // Generate two distinct deterministic 50 kb sequences.
    let make_seq = |mut state: u64, len: usize| -> String {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut s = Vec::with_capacity(len);
        for _ in 0..len {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            s.push(bases[((state >> 32) & 3) as usize]);
        }
        String::from_utf8(s).unwrap()
    };
    let seq1 = make_seq(101, 50_000);
    let seq2 = make_seq(202, 50_000);

    let r1 = tmp_dir.join("ref_1.fa");
    let r2 = tmp_dir.join("ref_2.fa");
    let q1 = tmp_dir.join("q1.fa");
    let q2 = tmp_dir.join("q2.fa");
    let multi_q = tmp_dir.join("multi_q.fa");
    let db_dir = tmp_dir.join("db");

    fs::write(&r1, format!(">ref_1\n{}\n", seq1)).unwrap();
    fs::write(&r2, format!(">ref_2\n{}\n", seq2)).unwrap();
    // Both distinct query files share the exact same first contig header ">contig_1".
    fs::write(&q1, format!(">contig_1\n{}\n", seq1)).unwrap();
    fs::write(&q2, format!(">contig_1\n{}\n", seq2)).unwrap();
    // Single multi-contig query file with distinct contig names (for --qi).
    fs::write(
        &multi_q,
        format!(">ctg_a\n{}\n>ctg_b\n{}\n", seq1, seq2),
    )
    .unwrap();

    let r1_s = r1.to_str().unwrap();
    let r2_s = r2.to_str().unwrap();
    let q1_s = q1.to_str().unwrap();
    let q2_s = q2.to_str().unwrap();
    let multi_q_s = multi_q.to_str().unwrap();
    let db_s = db_dir.to_str().unwrap();

    // 1. skani dist -n 1: both q1.fa and q2.fa must be reported.
    let dist_out = run_skani(&["dist", "-t", "1", "-n", "1", "-q", q1_s, q2_s, "-r", r1_s, r2_s], false);
    let dist_res = get_result_from_out(&dist_out);
    let dist_qfiles: HashSet<&str> = dist_res.iter().map(|r| r.query_file.as_str()).collect();
    assert_eq!(
        dist_res.len(),
        2,
        "dist -n 1 dropped a query file sharing contig name >contig_1:\n{}",
        dist_out
    );
    assert!(dist_qfiles.contains(q1_s) && dist_qfiles.contains(q2_s));

    // 2. skani search -n 1: both q1.fa and q2.fa must be reported.
    let _ = run_skani(&["sketch", "-t", "1", r1_s, r2_s, "-o", db_s], false);
    let search_out = run_skani(&["search", "-t", "1", "-n", "1", "-d", db_s, q1_s, q2_s], false);
    let search_res = get_result_from_out(&search_out);
    let search_qfiles: HashSet<&str> = search_res.iter().map(|r| r.query_file.as_str()).collect();
    assert_eq!(
        search_res.len(),
        2,
        "search -n 1 dropped a query file sharing contig name >contig_1:\n{}",
        search_out
    );
    assert!(search_qfiles.contains(q1_s) && search_qfiles.contains(q2_s));

    // 3. skani dist --qi -n 1: distinct contigs within the same file must still be reported separately.
    let qi_out = run_skani(&["dist", "-t", "1", "-n", "1", "--qi", "-q", multi_q_s, "-r", r1_s, r2_s], false);
    let qi_res = get_result_from_out(&qi_out);
    assert_eq!(
        qi_res.len(),
        2,
        "dist --qi -n 1 should keep distinct contigs within the same query file separate:\n{}",
        qi_out
    );

    let _ = fs::remove_dir_all(&tmp_dir);
}
