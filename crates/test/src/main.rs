use genomichash_core::byte_sequence::ByteSequence;
use genomichash_core::packed_sequence::PackedSequence;
use genomichash_core::kmer::Kmer;
use genomichash_sketching::lexichash::get_lexichash_sketcher;
use genomichash_sketching::{min_hash::get_min_hash_sketcher, traits::Sketcher};
use seq_genemutator::random_sequence::{self, get_random_dna_seq};
use seq_genemutator::mutate::mutate_seq;
use genomichash_sketching::fastlexichash_sketch::{self, FastLexicHashSketcher};

fn main() {
    let seq = random_sequence::get_random_dna_seq(100_000, "Random Seq 1");
    // let mseq = mutate_seq(&seq, 1.0);
    let mseq = random_sequence::get_random_dna_seq(100_000, "Random Seq 2");
    let seq = PackedSequence::from_byte_sequence(&seq);
    let mseq = PackedSequence::from_byte_sequence(&mseq);

    let fast_lexichash_sketcher = FastLexicHashSketcher::new(5, 31);
    let fast_sk = fast_lexichash_sketcher.encode(&seq);
    let fast_msk = fast_lexichash_sketcher.encode(&mseq);
    let fast_score = fast_lexichash_sketcher.decode(&fast_sk, &fast_msk);

    println!("Fast Lexichash Score : {fast_score}");

}
