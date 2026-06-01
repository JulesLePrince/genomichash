use rand::{Rng, SeedableRng};
use rand::rngs::StdRng;
use crate::lexichash_sketch::LexicHashSketcher;
use genomichash_core::kmer::Kmer;

fn create_mask(k: usize, seed: usize) -> u64 {
    let k = k.min(32);
    let mut rng = StdRng::seed_from_u64(seed as u64);
    let mut mask: u64 = rng.gen::<u64>();
    mask = mask << 2*(32-k);
    mask = mask >> 2*(32-k);
    return mask;
}

fn hash_u64_with_mask(value: u64, mask: u64, k: usize) -> u64 {
    // ahash expects four u64 seeds to initialize its state.
    // We can just pass our single seed across all four slots.
    let t = value ^ mask;
    return (t << 2 * (32 - k)) >> 2 * (32 - k);
}

pub fn get_lexichash_sketcher(k: usize, nb_hashes: usize) -> LexicHashSketcher {
    let hash_funcs = (0..nb_hashes)
        .map(|seed| {
            let mask = create_mask(k, seed);
            let f: Box<dyn Fn(&Kmer) -> u64> = Box::new(move |kmer| {
                hash_u64_with_mask(kmer.inner, mask, k)
            });
            f
        })
        .collect();
    LexicHashSketcher::new(k, hash_funcs)
}
