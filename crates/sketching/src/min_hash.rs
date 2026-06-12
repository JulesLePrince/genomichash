use crate::minhash_sketch::MinHashSketcher;
use ahash::RandomState;
use std::hash::{BuildHasher, Hash, Hasher};
use rand::Rng;
use genomichash_core::kmer::Kmer;

fn hash_u64_with_seed(value: u64, seed: u64) -> u64 {
    // ahash expects four u64 seeds to initialize its state.
    // We can just pass our single seed across all four slots.
    let factory = RandomState::with_seeds(seed, seed, seed, seed);
    let mut hasher = factory.build_hasher();

    value.hash(&mut hasher);
    hasher.finish()
}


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

pub fn get_min_hash_sketcher(k: usize, nb_hashes: usize) -> MinHashSketcher {
    let hash_funcs = (0..nb_hashes)
        .map(|s| {
            let mask = create_mask(k);
            let f: Box<dyn Fn(&Kmer) -> u64> = Box::new(move |kmer| {
                hash_u64_with_seed(kmer.inner, s as u64)
            });
            f
        })
        .collect();
    MinHashSketcher::new(k, hash_funcs)
}
