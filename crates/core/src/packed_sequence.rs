use std::fs::File;
use std::io::{Read, BufReader};
use crate::byte_sequence::ByteSequence;
use crate::utils::base_char_to_packed;
use crate::kmer::Kmer;
use std::collections::HashSet;

#[derive(Debug)]
pub struct PackedSequence {
    pub id: String,
    pub packed_bytes: Vec<u8>,
    pub total_bases: usize,
}

pub struct KmerIter<'a> {
    seq: &'a PackedSequence,
    kmer: u64,
    k: usize,
    bi: usize,  // byte index
    si: usize,  // sub-index within byte (0..4)
    tmp: u8,
    remaining: usize,
}

impl PackedSequence {
    pub fn from_byte_sequence(byte_seq: &ByteSequence) -> Self {
        let mut i = 0;
        // Bitpack the genome
        let bytes_vec = &byte_seq.bytes_vec;
        let remaining_bases = bytes_vec.len() - i;
        let mut packed_bytes = Vec::with_capacity(remaining_bases / 4);
        let mut current_byte = 0u8;
        let mut base_count = 0;
        let mut c = 0;

        while i < bytes_vec.len() {
            let byte = bytes_vec[i];
            if byte != b'\n' && byte != b'\r' {
                let encoded_base = base_char_to_packed(byte);
                current_byte |= encoded_base << 2 * c;
                base_count += 1;
                c += 1;
                if c == 4 {
                    packed_bytes.push(current_byte);
                    c = 0;
                    current_byte = 0u8;
                }
            }
            i += 1;
        }

        if c != 0 {
            packed_bytes.push(current_byte);
        }

        return Self {
            id: byte_seq.id.clone(),
            packed_bytes: packed_bytes,
            total_bases: base_count,
        };
    }


    pub fn from_fasta_file(file_path: &str) -> Self {
        let bytes_seq = ByteSequence::from_fasta_file(file_path);
        return Self::from_byte_sequence(&bytes_seq);
    }


    pub fn get_first_kmer(&self, k: usize) -> Kmer {
        // Edge case safety
        if k == 0 || self.packed_bytes.is_empty() {
            return Kmer { inner: 0, k: k };
        }

        let mut res: u64 = 0;
        let nb_full_bytes = k / 4;
        let mut shift = 0;

        // 1. Copy over all the fully consumed bytes
        for i in 0..nb_full_bytes {
            res |= (self.packed_bytes[i] as u64) << shift;
            shift += 8;
        }

        // 2. Handle leftover bases (k % 4)
        let remaining_bases = k % 4;
        if remaining_bases > 0 {
            // Create a bitmask to isolate only the bases we care about.
            // Each base takes 2 bits, so we want (remaining_bases * 2) lower bits set to 1.
            let mask = (1u8 << (2 * remaining_bases)) - 1;

            let last_byte = self.packed_bytes[nb_full_bytes] & mask;
            res |= (last_byte as u64) << shift;
        }
        return Kmer { inner: res, k: k }
    }
}


impl<'a> KmerIter<'a> {
    fn new(seq: &'a PackedSequence, k: usize) -> Self {
        let first = seq.get_first_kmer(k).inner;
        let bi = k / 4;
        let si = k % 4;
        let tmp = seq.packed_bytes.get(bi).copied().unwrap_or(0) >> (2 * si);
        let remaining = seq.total_bases.saturating_sub(k) + 1;
        Self { seq, kmer: first, k, bi, si, tmp, remaining }
    }
}

impl<'a> Iterator for KmerIter<'a> {
    type Item = Kmer;

    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        let current = Kmer { inner: self.kmer, k: self.k };
        self.remaining -= 1;

        if self.remaining > 0 {
            let b = ((self.tmp & 0b11) as u64) << (2 * (self.k - 1));
            self.kmer = (self.kmer >> 2) | b;
            self.tmp >>= 2;
            self.si += 1;
            if self.si == 4 {
                self.si = 0;
                self.bi += 1;
                self.tmp = self.seq.packed_bytes.get(self.bi).copied().unwrap_or(0);
            }
        }

        Some(current)
    }


}

impl PackedSequence {
    pub fn kmers(&self, k: usize) -> KmerIter<'_> {
        KmerIter::new(self, k)
    }

    pub fn get_kmers_set(&self, k: usize) -> HashSet<u64> {
        self.kmers(k)
            .map(|kmer| kmer.inner) // Extract the u64 from each Kmer
            .collect()              // Gather them into the HashSet<u64>
    }
}
