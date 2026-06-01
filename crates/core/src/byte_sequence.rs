use std::fs::File;
use std::io::{BufWriter, Write};

pub struct ByteSequence {
    pub id: String,
    pub bytes_vec: Vec<u8>,
}

impl ByteSequence {
    pub fn to_fasta_file(self, header: &str, output_file_path: &str) {
        let true_header = format!("> {header}\n");
        let header_bytes = true_header.as_bytes();
        let file = File::create(output_file_path).expect("Could not create {output_file_path}");
        let mut writer = BufWriter::new(file);
        writer.write_all(header_bytes).expect("Could not write header");
        writer.write_all(&self.bytes_vec).expect("Could not write sequence");
        writer.write_all(&[b'\n']).unwrap();
        writer.flush().unwrap();
    }

    pub fn to_string(self) -> String {
        let bvec = self.bytes_vec;
        let mut res: String = String::from("");
        for byte in bvec {
            res.push(byte as char);
        }
        return res;
    }
}
