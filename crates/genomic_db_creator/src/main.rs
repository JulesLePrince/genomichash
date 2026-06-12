use genomichash_core::jaccard_index;
use genomichash_sketching::fastlexichash_sketch::FastLexicHashSketcher;
use indicatif::ProgressIterator;
use serde::{Deserialize, Serialize};
use std::fs;
use genomichash_core::{packed_sequence::PackedSequence, jaccard_index::jaccard_index};
use genomichash_sketching::{min_hash::get_min_hash_sketcher, traits::Sketcher};
use genomichash_sketching::lexichash::get_lexichash_sketcher;
use std::path::PathBuf;
use std::io::Write;
use std::fs::File;
use seq_genemutator::{random_sequence::get_random_dna_seq, mutate::mutate_seq};
use genomichash_db_creator::json_util;

use rayon::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::sync::Arc;

#[derive(Debug, Serialize, Deserialize)]
struct MyData {
    // match your data.json fields exactly
    jaccard_index: f32,
    minhash4096: Vec<u64>,
    lexichash4096: Vec<u64>,
}

fn extract_mutation_rate(filename: &str) -> Option<f32> {
    let parts: Vec<&str> = filename.split("_mutation_").collect();
    if parts.len() < 2 { return None; }
    let rate_part = parts[1].replace(".fasta", "");
    rate_part.parse::<f32>().ok()
}


#[derive(Serialize)]
struct LexicHashResult {
    mutation_rate: f32,
    score: f32,
}

fn create_lexichash_scores_for_folder(folder_path: &str, k: usize, nb_hashes: usize) {
    let mut results = Vec::new();

    let entries: Vec<_> = std::fs::read_dir(folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    let ref_entry = entries.iter()
        .find(|e| e.file_name().to_string_lossy().contains("_mutation_0.00000.fasta"))
        .expect("Reference file (mutation 0.00000) not found in folder");

    let lexichasher = get_lexichash_sketcher(k, nb_hashes);


    // println!("Loading reference genome: {:?}", ref_entry.file_name());
    let ref_genome = PackedSequence::from_fasta_file(ref_entry.path().to_str().unwrap());
    let ref_lexichash = lexichasher.encode(&ref_genome);

    for entry in &entries {
        let filename = entry.file_name().to_string_lossy().into_owned();
        if filename.ends_with(".fasta") {
             if let Some(rate) = extract_mutation_rate(&filename) {
                // println!("Processing mutation rate: {:.3}", rate);
                let genome = PackedSequence::from_fasta_file(entry.path().to_str().unwrap());
                let lexichash = lexichasher.encode(&genome);
                let score = lexichasher.decode(&ref_lexichash, &lexichash);
                results.push(LexicHashResult {
                    mutation_rate: rate,
                    score: score,
                });
            }
        }
    }

    results.sort_by(|a, b| a.mutation_rate.partial_cmp(&b.mutation_rate).unwrap());

    let json = serde_json::to_string_pretty(&results).expect("Failed to serialize results");
    let file_name = format!("lexichash_{nb_hashes}_hashes.json");
    let output_path = PathBuf::from(folder_path).join(file_name);
    let mut file = File::create(output_path).expect("Failed to create JSON file");
    file.write_all(json.as_bytes()).expect("Failed to write to JSON file");
}


fn create_random_mutations(db_path: &str, seq_length: usize, seq_name: &str) {
    let random_seq = get_random_dna_seq(seq_length, seq_name);
    let db = PathBuf::from(db_path);
    let mut mutation_rate = 0.0;
    let mut increment = 0.0001; // Increment of 0.5%

    while mutation_rate <= 0.15 {
        let folder = db.join(seq_name).join(format!("mutation_{mutation_rate:.5}"));
        std::fs::create_dir_all(&folder).expect("Failed to create output directory");
        let folder_path = folder.to_str().expect("Path contains invalid UTF-8");
        let mutated_seq = mutate_seq(&random_seq, mutation_rate);
        let mutated_seq_headers = format!("{seq_name} | Mutation : {mutation_rate:.5}");
        mutated_seq.to_fasta_file(&mutated_seq_headers, folder_path, "seq");
        mutation_rate += increment;
        increment *= 1.15;
    }
}

fn create_jaccard_indexes(seq_folder_path: &str, k: usize) {
    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    // Finding ref genome
    let ref_entry = entries.iter()
        .find(|e| e.file_name().to_string_lossy().contains("mutation_0.00000"))
        .expect("Reference folder (mutation 0.00000) not found in db");

    // Loading ref kmers
    let seq_path = ref_entry.path();
    let ref_genome_path = seq_path.join("seq.fasta");
    let ref_genome = PackedSequence::from_fasta_file(ref_genome_path.to_str().expect("Path contains invalid UTF-8"));
    let ref_kmers = ref_genome.get_kmers_set(k);

    for entry in &entries {
        let mut_folder = entry.path();
        let mut_seq_path =  mut_folder.join("seq.fasta");
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        if mut_seq_path.exists() {
            let mut_seq = PackedSequence::from_fasta_file(mut_seq_path.to_str().expect("Path contains invalid UTF-8"));
            let mut_kmers = mut_seq.get_kmers_set(k);
            let jaccard_index = jaccard_index(&ref_kmers, &mut_kmers);
            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                "jaccard_index",
                serde_json::json!(jaccard_index)
            );
        }
    }
}

fn create_kmer_number(seq_folder_path: &str, k: usize) {
    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    for entry in &entries {
        let mut_folder = entry.path();
        let mut_seq_path =  mut_folder.join("seq.fasta");
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        if mut_seq_path.exists() {
            let mut_seq = PackedSequence::from_fasta_file(mut_seq_path.to_str().expect("Path contains invalid UTF-8"));
            let mut_kmers = mut_seq.get_kmers_set(k);
            let kmer_number = mut_kmers.len();
            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                "kmer_number",
                serde_json::json!(kmer_number)
            );
        }
    }
}

fn create_minhashes(seq_folder_path: &str, k: usize, nb_hashes: usize) {
    // Create sketcher
    let minhash_sketcher = get_min_hash_sketcher(k, nb_hashes);

    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    for entry in &entries {
        let mut_folder = entry.path();
        let mut_seq_path =  mut_folder.join("seq.fasta");
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        let mutation_path = mut_seq_path.to_str().expect("Path contains invalid UTF-8");
        if mutation_path.contains("mutation") {
            let mut_seq = PackedSequence::from_fasta_file(mutation_path);
            let minhash = minhash_sketcher.encode(&mut_seq);
            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                &format!("minhash{nb_hashes}"),
                serde_json::json!(minhash)
            );
        }
    }
}

fn create_lexichashes(seq_folder_path: &str, k: usize, prefix_size: usize) {
    let nb_hashes = usize::pow(4, prefix_size as u32);
    // Create sketcher
    let lexichash_sketcher = FastLexicHashSketcher::new(prefix_size as u32, k);

    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    for entry in &entries {
        let mut_folder = entry.path();
        let mut_seq_path =  mut_folder.join("seq.fasta");
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        let mutation_path = mut_seq_path.to_str().expect("Path contains invalid UTF-8");
        if mut_seq_path.exists() {
            let mut_seq = PackedSequence::from_fasta_file(mutation_path);
            let lexichash = lexichash_sketcher.encode(&mut_seq);
            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                &format!("lexichash{nb_hashes}"),
                serde_json::json!(lexichash)
            );
        }
    }
}

fn create_minhash_scores(seq_folder_path: &str, k: usize, nb_hashes: usize) {
    let minhash_sketcher = get_min_hash_sketcher(k, nb_hashes);

    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    // Finding ref genome
    let ref_entry = entries.iter()
        .find(|e| e.file_name().to_string_lossy().contains("mutation_0.00000"))
        .expect("Reference folder (mutation 0.00000) not found in db");

    // Loading ref kmers
    let ref_seq_path = ref_entry.path();
    let ref_file_name = format!("data{k}.json");
    let ref_json_path = ref_seq_path.join(ref_file_name);
    let ref_data_content = fs::read_to_string(ref_json_path).expect("Failed to read file");
    let ref_data: MyData = serde_json::from_str(&ref_data_content).expect("Failed to parse JSON");
    let ref_minhash = match nb_hashes {
        4096 => &ref_data.minhash4096,
        _ => panic!("Unsupported nb_hashes value: {nb_hashes}. Must be 10, 100, 1000, or 10000."),
    };

    for entry in &entries {
        let mut_folder = entry.path();
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        if data_path.exists() {
            let data_content = fs::read_to_string(&data_path).expect("Failed to read file");
            let data: MyData = serde_json::from_str(&data_content).expect("Failed to parse JSON");
            let minhash = match nb_hashes {
                4096 => &data.minhash4096,
                _ => panic!("Unsupported nb_hashes value: {nb_hashes}. Must be 10, 100, 1000, or 10000."),
            };
            let score = minhash_sketcher.decode(ref_minhash, minhash);

            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                &format!("minhash{nb_hashes}_score"),
                serde_json::json!(score)
            );
        }
    }
}

fn create_lexichash_scores(seq_folder_path: &str, k: usize, prefix_size: usize) {
    let nb_hashes = usize::pow(4, prefix_size as u32);
    let lexichash_sketcher = get_lexichash_sketcher(k, nb_hashes);

    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    // Finding ref genome
    let ref_entry = entries.iter()
        .find(|e| e.file_name().to_string_lossy().contains("mutation_0.00000"))
        .expect("Reference folder (mutation 0.00000) not found in db");

    // Loading ref kmers
    let ref_seq_path = ref_entry.path();


    let ref_file_name = format!("data{k}.json");
    let ref_json_path = ref_seq_path.join(ref_file_name);
    let ref_data_content = fs::read_to_string(ref_json_path).expect("Failed to read file");
    let ref_data: MyData = serde_json::from_str(&ref_data_content).expect("Failed to parse JSON");
    let ref_lexichash = match nb_hashes {
        4096 => &ref_data.lexichash4096,
        _ => panic!("Unsupported nb_hashes value: {nb_hashes}. Must be 10, 100, 1000, or 10000."),
    };

    for entry in &entries {
        let mut_folder = entry.path();
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        if data_path.exists() {
            let data_content = fs::read_to_string(&data_path).expect("Failed to read file");
            let data: MyData = serde_json::from_str(&data_content).expect("Failed to parse JSON");
            let lexichash = match nb_hashes {
                4096 => &data.lexichash4096,
                _ => panic!("Unsupported nb_hashes value: {nb_hashes}. Must be 10, 100, 1000, or 10000."),
            };
            let score = lexichash_sketcher.decode(ref_lexichash, lexichash);

            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                &format!("lexichash{nb_hashes}_score"),
                serde_json::json!(score)
            );
        }
    }
}

fn create_lexichash_y(seq_folder_path: &str, k: usize, prefix_size: usize) {
    let nb_hashes = usize::pow(4, prefix_size as u32);
    let lexichash_sketcher = get_lexichash_sketcher(k, nb_hashes);

    let entries: Vec<_> = std::fs::read_dir(seq_folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    // Finding ref genome
    let ref_entry = entries.iter()
        .find(|e| e.file_name().to_string_lossy().contains("mutation_0.00000"))
        .expect("Reference folder (mutation 0.00000) not found in db");

    // Loading ref kmers
    let ref_seq_path = ref_entry.path();
    let ref_file_name = format!("data{k}.json");
    let ref_json_path = ref_seq_path.join(ref_file_name);
    let ref_data_content = fs::read_to_string(ref_json_path).expect("Failed to read file");
    let ref_data: MyData = serde_json::from_str(&ref_data_content).expect("Failed to parse JSON");
    let ref_lexichash = match nb_hashes {
        4096 => &ref_data.lexichash4096,
        _ => panic!("Unsupported nb_hashes value: {nb_hashes}. Must be 10, 100, 1000, or 10000."),
    };

    for entry in &entries {
        let mut_folder = entry.path();
        let file_name = format!("data{k}.json");
        let data_path =  mut_folder.join(file_name);
        if data_path.exists() {
            let data_content = fs::read_to_string(&data_path).expect("Failed to read file");
            let data: MyData = serde_json::from_str(&data_content).expect("Failed to parse JSON");
            let lexichash = match nb_hashes {
                4096 => &data.lexichash4096,
                _ => panic!("Unsupported nb_hashes value: {nb_hashes}. Must be 10, 100, 1000, or 10000."),
            };
            let y = lexichash_sketcher.get_y(ref_lexichash, lexichash);

            let _ = json_util::update_json_file(
                data_path.to_str().expect("Path contains invalid UTF-8"),
                &format!("lexichash{nb_hashes}_y"),
                serde_json::json!(y)
            );
        }
    }
}


fn main() {
    let db_path = "/Users/julesleprince/Documents/cours/1A/stage/genomic-process/db";
    let nb_seqs = 10;
    let nb_hashes_values = [4096];
    let k_values = [31, 25, 21, 15, 11, 5];

    let pb = Arc::new(ProgressBar::new((nb_seqs*k_values.len()) as u64)); // 3..11 = 8 items
    pb.set_style(ProgressStyle::default_bar()
        .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
        .unwrap()
        .progress_chars("#>-"));

    for k in k_values {
        (1..(nb_seqs+1)).into_par_iter().for_each(|i| {
            let seq_name = format!("seq_{i}");
            // Create random sequence and  mutations
            // create_random_mutations(&db_path, 100_000, &seq_name);
            let seq_path = format!("{db_path}/{seq_name}");

            // Create Jaccard Indexes for the seq i & mutations and store it in data.jsons
            // create_jaccard_indexes(&seq_path, k);
            // create_kmer_number(&seq_path, k);

            // Create MinHash and store it in data.json
            for nb_hashes in nb_hashes_values {
                create_minhashes(&seq_path, k, nb_hashes);
            }

            // Create LexicHash and store it in data.json
            // for nb_hashes in nb_hashes_values {
            //     let prefix_size = (nb_hashes as u32).ilog(4) as usize;
            //     create_lexichashes(&seq_path, k, prefix_size);
            // }

            // Create minHash scores
            for nb_hashes in nb_hashes_values {
                create_minhash_scores(&seq_path, k, nb_hashes);
            }

            // Create LexicHash scores
            // for nb_hashes in nb_hashes_values {
            //     let prefix_size = (nb_hashes as u32).ilog(4) as usize;
            //     create_lexichash_y(&seq_path, k, prefix_size);
            // }

            // for nb_hashes in nb_hashes_values {
            //     let prefix_size = (nb_hashes as u32).ilog(4) as usize;
            //     create_lexichash_scores(&seq_path, k, prefix_size);
            // }
            pb.inc(1);
        });
    }
}
