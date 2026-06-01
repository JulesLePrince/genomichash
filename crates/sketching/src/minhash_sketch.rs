use genomichash_core::kmer::Kmer;
use crate::traits::Sketcher;
use genomichash_core::packed_sequence::PackedSequence;

const U64_MAX: u64 = u64::MAX;

pub struct MinHashSketcher {
    k: usize,
    hash_funcs: Vec<Box<dyn Fn(&Kmer) -> u64>>
}

impl MinHashSketcher {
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

impl Sketcher for MinHashSketcher {
    type SketchT = Vec<u64>;

    fn encode(&self, packed_seq: &PackedSequence) -> Self::SketchT {
        let mut res:Self::SketchT = vec![U64_MAX; self.hash_funcs.len()];
        for kmer in packed_seq.kmers(self.k) {
            for i in 0..(self.hash_funcs.len()) {
                res[i] = std::cmp::min(res[i], self.hash_funcs[i](&kmer))
            }
        }
        return res;
    }

    fn decode(&self, sketch1: &Self::SketchT, sketch2: &Self::SketchT) -> f32 {
        assert!(sketch1.len() == sketch2.len());
        let n = sketch1.len();
        let mut c = 0;
        for i in 0..n {
            if sketch1[i] == sketch2[i] {
                c += 1
            }
        }
        return (c as f32) / (n as f32);
    }
}
