use crate::utils::base_packed_to_char;

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Kmer {
    pub inner: u64,
    pub k: usize,
}

impl Kmer {
    pub fn to_string(self) -> String {
        let mut tmp = self.inner;
        let mut res: String = String::from("");
        for _ in 0..self.k {
            let a = (tmp & 0b11) as u8;
            let b = base_packed_to_char(a);
            res.push(b);
            tmp = tmp >> 2;
        }
        return res;
    }
}
