use rand::{Rng, SeedableRng};
use rand::rngs::StdRng;
use crate::lexichash_sketch::LexicHashSketcher;
use genomichash_core::kmer::Kmer;
use seq_genemutator::random_sequence::get_random_dna_seq;
use genomichash_core::utils::base_char_to_packed;


fn create_mask(k: usize) -> u64 {
    let k = k.min(32);
    let mut rng = rand::thread_rng();
    let mut mask: u64 = rng.gen();

    mask = mask << 2*(32-k);
    mask = mask >> 2*(32-k);
    return mask;
}


fn hash_u64_with_mask(value: u64, mask: u64, k: usize) -> u64 {
    // ahash expects four u64 seeds to initialize its state.
    // We can just pass our single seed across all four slots.
    let t = value ^ mask;
    return t
}

pub fn get_lexichash_sketcher(k: usize, nb_hashes: usize) -> LexicHashSketcher {
    let hash_funcs = (0..nb_hashes)
        .map(|_| {
            let mask = create_mask(k);
            let f: Box<dyn Fn(&Kmer) -> u64> = Box::new(move |kmer| {
                hash_u64_with_mask(kmer.inner, mask, k)
            });
            f
        })
        .collect();
    LexicHashSketcher::new(k, hash_funcs)
}
