use genomichash_core::byte_sequence::ByteSequence;
use genomichash_core::packed_sequence::PackedSequence;
use genomichash_core::kmer::Kmer;
use genomichash_sketching::lexichash::get_lexichash_sketcher;
use genomichash_sketching::{min_hash::get_min_hash_sketcher, traits::Sketcher};
use seq_genemutator::random_sequence::{self, get_random_dna_seq};
use seq_genemutator::mutate::mutate_seq;

fn main() {
    let seq = random_sequence::get_random_dna_seq(100_000, "Random Seq 1");
    // let mseq = mutate_seq(&seq, 1.0);
    let mseq = random_sequence::get_random_dna_seq(100_000, "Random Seq 2");
    let seq = PackedSequence::from_byte_sequence(&seq);
    let mseq = PackedSequence::from_byte_sequence(&mseq);

    let sketcher = get_lexichash_sketcher(32, 10000);
    let sk = sketcher.encode(&seq);
    let msk = sketcher.encode(&mseq);
    let score = sketcher.decode(&sk, &msk);
    println!("Score : {score}");
    println!("{:064b}", sk[0]);
    println!("{:064b}", msk[0]);
}
