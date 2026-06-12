use rand::distributions::{Distribution, WeightedIndex};
use genomichash_core::byte_sequence::ByteSequence;

const NUCLEOTIDES: [u8; 4] = [b'A', b'C', b'T', b'G'];

struct MarkovSequenceGenerator {
    rng: rand::rngs::ThreadRng,
    // Index mapping: 0=A, 1=C, 2=T, 3=G
    transitions: [WeightedIndex<f64>; 4],
    initial_dist: WeightedIndex<f64>,
}

impl MarkovSequenceGenerator {
    fn new(initial_probs: [f64; 4], transition_matrix: [[f64; 4]; 4]) -> Self {
        // Initialize the standard random generator
        let rng = rand::thread_rng();

        let initial_dist = WeightedIndex::new(initial_probs).expect("Invalid initial probabilities");

        let transitions = [
            WeightedIndex::new(transition_matrix[0]).expect("Invalid row 0"),
            WeightedIndex::new(transition_matrix[1]).expect("Invalid row 1"),
            WeightedIndex::new(transition_matrix[2]).expect("Invalid row 2"),
            WeightedIndex::new(transition_matrix[3]).expect("Invalid row 3"),
        ];

        Self { rng, transitions, initial_dist }
    }

    fn generate(&mut self, length: usize) -> Vec<u8> {
        let mut buffer = vec![0u8; length];

        // 1. Sample the initial state
        let mut current_idx = self.initial_dist.sample(&mut self.rng);
        buffer[0] = NUCLEOTIDES[current_idx];

        // 2. Loop generation
        for i in 1..length {
            current_idx = self.transitions[current_idx].sample(&mut self.rng);
            buffer[i] = NUCLEOTIDES[current_idx];
        }

        return buffer
    }
}

pub fn get_random_dna_seq(length: usize, id: &str) -> ByteSequence {
    let initial_probs = [0.25, 0.25, 0.25, 0.25];
    let transition_matrix = [
        [0.25, 0.25, 0.25, 0.25],
        [0.25, 0.25, 0.25, 0.25],
        [0.25, 0.25, 0.25, 0.25],
        [0.25, 0.25, 0.25, 0.25],
    ];
    let mut generator = MarkovSequenceGenerator::new(initial_probs, transition_matrix);

    let dna_sequence = generator.generate(length);
    return ByteSequence {
        bytes_vec: dna_sequence,
        id: String::from(id),
    }
}
