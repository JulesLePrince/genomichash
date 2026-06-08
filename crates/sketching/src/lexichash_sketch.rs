use genomichash_core::kmer::Kmer;
use crate::traits::Sketcher;
use genomichash_core::packed_sequence::PackedSequence;

const U64_MAX: u64 = u64::MAX;

pub struct LexicHashSketcher {
    k: usize,
    hash_funcs: Vec<Box<dyn Fn(&Kmer) -> u64>>
}

impl LexicHashSketcher {
    pub fn new(k: usize, hash_funcs: Vec<Box<dyn Fn(&Kmer) -> u64>>) -> Self{
        return Self {
            k,
            hash_funcs
        }
    }

    pub fn get_hash_funcs_vec(self) -> Vec<Box<dyn Fn(&Kmer) -> u64>> {
        return self.hash_funcs;
    }
}

impl Sketcher for LexicHashSketcher {
    type SketchT = Vec<u64>;

    fn encode(&self, packed_seq: &PackedSequence) -> Self::SketchT {
        let mut res:Self::SketchT = vec![U64_MAX; self.hash_funcs.len()];
        for kmer in packed_seq.kmers(self.k) {
            for i in 0..(self.hash_funcs.len()) {
                let tmp = self.hash_funcs[i](&kmer);
                res[i] = std::cmp::min(res[i], tmp);
            }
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

        let s: f32 = y.iter().map(|&val| val as f32).sum::<f32>();

        return (s) / (n as f32)
    }
}

impl LexicHashSketcher {
    pub fn get_y(&self, sketch1: &<LexicHashSketcher as Sketcher>::SketchT, sketch2: &<LexicHashSketcher as Sketcher>::SketchT) -> Vec<usize> {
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
