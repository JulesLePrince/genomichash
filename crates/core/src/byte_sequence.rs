use std::fs::{File, create_dir_all};
use std::io::{BufReader, BufWriter, Read, Write};

pub struct ByteSequence {
    pub id: String,
    pub bytes_vec: Vec<u8>,
}

impl ByteSequence {
    pub fn from_fasta_file(file_path: &str) -> Self {
        let file = File::open(file_path).expect(&format!("Couldnt load {}", file_path));
        let mut reader = BufReader::with_capacity(256 * 1024, file);
        let mut file_content = Vec::new();
        reader.read_to_end(&mut file_content).expect(&format!("Couldnt read {}", file_path));
        let mut i = 0;

        // Parse header
        loop {
            i += 1;
            if i >= file_content.len() || file_content[i] == 10 {
                break;
            }
        }
        let genome_id = String::from_utf8_lossy(&file_content[1..i]).into_owned();

        // Collect the sequence bytes
        i += 1;
        let mut bytes_vec = Vec::with_capacity(file_content.len() - i);
        while i < file_content.len() {
            let byte = file_content[i];
            if byte != b'\n' && byte != b'\r' {
                bytes_vec.push(byte);
            }
            i += 1;
        }

        return Self {
            id: genome_id,
            bytes_vec,
        };
    }

    pub fn to_fasta_file(self, header: &str, output_folder_path: &str, file_name: &str) {
        let true_header = format!("> {header}\n");
        let header_bytes = true_header.as_bytes();
        let file_path = format!("{output_folder_path}/{}.fasta", file_name);
        if let Err(e) = create_dir_all(output_folder_path) {
            panic!("Failed to create directory {output_folder_path}: {e}");
        }
        let file = File::create(&file_path).expect(&format!("Could not create {}", file_path));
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
