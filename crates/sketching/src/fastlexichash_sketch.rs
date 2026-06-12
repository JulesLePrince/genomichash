use genomichash_core::kmer::Kmer;
use crate::traits::Sketcher;
use genomichash_core::packed_sequence::PackedSequence;
use rand::Rng;



const U64_MAX: u64 = u64::MAX;

pub fn create_mask_with_prefix(prefix_len: usize, prefix: usize, k: usize) -> u64 {
    let mut rng = rand::thread_rng();
    let mut mask: u64 = rng.gen();

    // Force resize
    mask = mask >> 2*(32-k+prefix_len) ;
    // Force Prefix
    let p = prefix << 2*(k-prefix_len);
    mask = mask | (p as u64);

    return mask;
}

fn hash_u64_with_mask(value: u64, mask: u64) -> u64 {
    // ahash expects four u64 seeds to initialize its state.
    // We can just pass our single seed across all four slots.
    let t = value ^ mask;
    return t
}

pub struct FastLexicHashSketcher {
    prefix_len: usize,
    k: usize,
    hash_funcs: Vec<Box<dyn Fn(&Kmer) -> u64>>
}

impl FastLexicHashSketcher {
    pub fn new(prefix_len: u32, k: usize) -> Self {
        let nb_hashes: usize = usize::pow(4, prefix_len);
        let hash_funcs = (0..nb_hashes)
            .map(|p| {
                let mask = create_mask_with_prefix(prefix_len as usize, p, k);
                let f: Box<dyn Fn(&Kmer) -> u64> = Box::new(move |kmer| {
                    hash_u64_with_mask(kmer.inner, mask)
                });
                f
            }).collect();

        Self {
            prefix_len: prefix_len as usize,
            k         : k,
            hash_funcs: hash_funcs
        }
    }

    pub fn get_hash_funcs_vec(self) -> Vec<Box<dyn Fn(&Kmer) -> u64>> {
        return self.hash_funcs;
    }
}

impl Sketcher for FastLexicHashSketcher {
    type SketchT = Vec<u64>;

    fn encode(&self, packed_seq: &PackedSequence) -> Self::SketchT {
        let mut res:Self::SketchT = vec![U64_MAX; self.hash_funcs.len()];
        for kmer in packed_seq.kmers(self.k) {
            let shift = (self.k-self.prefix_len)*2;
            let i: usize = (kmer.inner >> shift) as usize;
            let tmp = self.hash_funcs[i](&kmer);
            res[i] = std::cmp::min(res[i], tmp);
        }
        return res;
    }

    fn decode(&self, sketch1: &Self::SketchT, sketch2: &Self::SketchT) -> f32 {
        let m = 0b11 << 62;
        let n = sketch1.len();
        let mut y: Vec<usize> = Vec::new();
        for i in 0..sketch1.len() {
            let mut r = 0;
            let mut tmp = (sketch1[i] ^ sketch2[i]) << 2*(32-self.k);
            while (r < self.k) && ((tmp & m) == 0) {
                r += 1;
                tmp = tmp << 2;
            }
            y.push(r);
        }

        let sum: f32 = y.iter().sum::<usize>() as f32;

        return (sum) / (n as f32)
    }
}

impl FastLexicHashSketcher {
    pub fn get_y(&self, sketch1: &<Self as Sketcher>::SketchT, sketch2: &<Self as Sketcher>::SketchT) -> Vec<usize> {
        let m = 0b11 << 62;
        let mut y: Vec<usize> = Vec::new();
        for i in 0..sketch1.len() {
            let mut r = 0;
            let mut tmp = (sketch1[i] ^ sketch2[i]) << 2*(32-self.k);
            while (r < self.k) && ((tmp & m) == 0) {
                r += 1;
                tmp = tmp << 2;
            }
            y.push(r);
        }

        return y
    }
}
