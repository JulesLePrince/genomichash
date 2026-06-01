use::serde;
use genomichash_core::packed_sequence::PackedSequence;
use genomichash_sketching::{min_hash::get_min_hash_sketcher, traits::Sketcher};
use genomichash_sketching::lexichash::get_lexichash_sketcher;
use serde::Serialize;
use std::path::PathBuf;
use std::io::Write;
use std::fs::File;
use indicatif::ProgressIterator;
use seq_genemutator::random_sequence::get_random_dna_seq;


#[derive(Serialize)]
struct MinHashResult {
    mutation_rate: f32,
    estimated_jaccard_index: f32,
}

fn extract_mutation_rate(filename: &str) -> Option<f32> {
    let parts: Vec<&str> = filename.split("_mutation_").collect();
    if parts.len() < 2 { return None; }
    let rate_part = parts[1].replace(".fasta", "");
    rate_part.parse::<f32>().ok()
}

fn create_minhash_scores_for_folder(folder_path: &str, k: usize, nb_hashes: usize) {
    let mut results = Vec::new();

    let entries: Vec<_> = std::fs::read_dir(folder_path)
        .expect("Couldnt read dir")
        .filter_map(|e| e.ok())
        .collect();

    let ref_entry = entries.iter()
        .find(|e| e.file_name().to_string_lossy().contains("_mutation_0.00000.fasta"))
        .expect("Reference file (mutation 0.00000) not found in folder");

    let min_hasher = get_min_hash_sketcher(k, nb_hashes);

    let ref_genome = PackedSequence::from_fasta_file(ref_entry.path().to_str().unwrap());
    let ref_minhash = min_hasher.encode(&ref_genome);

    for entry in &entries {
        let filename = entry.file_name().to_string_lossy().into_owned();
        if filename.ends_with(".fasta") {
             if let Some(rate) = extract_mutation_rate(&filename) {
                // println!("Processing mutation rate: {:.3}", rate);
                let genome = PackedSequence::from_fasta_file(entry.path().to_str().unwrap());
                let minhash = min_hasher.encode(&genome);
                let estimated_jaccard = min_hasher.decode(&ref_minhash, &minhash);
                results.push(MinHashResult {
                    mutation_rate: rate,
                    estimated_jaccard_index: estimated_jaccard,
                });
            }
        }
    }

    results.sort_by(|a, b| a.mutation_rate.partial_cmp(&b.mutation_rate).unwrap());

    let json = serde_json::to_string_pretty(&results).expect("Failed to serialize results");
    let file_name = format!("minhash_{nb_hashes}_hashes.json");
    let output_path = PathBuf::from(folder_path).join(file_name);
    let mut file = File::create(output_path).expect("Failed to create JSON file");
    file.write_all(json.as_bytes()).expect("Failed to write to JSON file");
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

fn main() {
    let db_path = "/Users/julesleprince/Documents/cours/1A/stage/genomic-process/database";
    let k = 32;
    let rand_seq = get_random_dna_seq(10_000, String::from("for independance test"));
    rand_seq.to_fasta_file("For Independance test", "/Users/julesleprince/Documents/cours/1A/stage/genomichash/genomic_samples/independance.fasta");
    for i in (1..21).progress() {
        let seq = format!("seq_{i}");
        let folder_path = format!("{db_path}/{seq}");
        // create_random_mutations(&folder_path, 10_000, &seq);
        // create_jaccard_indexes_for_folder(&folder_path, 31);
        // create_minhash_scores_for_folder(&folder_path, 31, 10);
        // create_minhash_scores_for_folder(&folder_path, 31, 100);
        // create_minhash_scores_for_folder(&folder_path, 31, 1_000);
        // create_minhash_scores_for_folder(&folder_path, 31, 10_000);
        create_lexichash_scores_for_folder(&folder_path, k, 10);
        create_lexichash_scores_for_folder(&folder_path, k, 100);
        create_lexichash_scores_for_folder(&folder_path, k, 1_000);
        create_lexichash_scores_for_folder(&folder_path, k, 10_000);
    }
}
