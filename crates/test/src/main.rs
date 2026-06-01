use genomichash_core::packed_sequence::PackedSequence;
use genomichash_core::kmer::Kmer;
use genomichash_sketching::lexichash::get_lexichash_sketcher;
use genomichash_sketching::{min_hash::get_min_hash_sketcher, traits::Sketcher};
use seq_genemutator::random_sequence::get_random_dna_seq;
use seq_genemutator::mutate::mutate_seq;

fn main() {
    let g1_path = "/Users/julesleprince/Documents/cours/1A/stage/genomic-process/genomic_data/ecoli_ASM886v2_clean.fa";
    // let g2_path = "/Users/julesleprince/Documents/cours/1A/stage/genomic-process/genomic_data/ecoli_ASM886v2_mutated_001.fa";
    let packed_seq1 = PackedSequence::from_fasta_file(g1_path);
    // let packed_seq2 = PackedSequence::from_fasta_file(g2_path);
    // let min_hash = get_min_hash_sketcher(1, 100);
    // let lexichash = get_lexichash_sketcher(14, 100);
    // let tmp = lexichash.encode(&packed_seq1);
    // println!("{:064b}", tmp[0]);
    // let sketch1 = min_hash.encode(&packed_seq1);
    // let sketch2 = min_hash.encode(&packed_seq2);
    // let score = min_hash.decode(&sketch1, &sketch2);
    // println!("Score : {score}");
    // let rand_seq = get_random_dna_seq(10, String::from("test"));
    // let mutation = mutate_seq(&rand_seq, 0.50);
    // println!("{}", rand_seq.to_string());
    // println!("{}", mutation.to_string());

}
