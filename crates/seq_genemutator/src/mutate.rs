use rand::distributions::{Distribution, WeightedIndex};
use rand::prelude::*;
use genomichash_core::byte_sequence::{self, ByteSequence};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OneMutationStep {
    DoNothing,
    Delete,
    Substitute,
    Insert,
}

fn generate_mutation_weights(mutation_rate: f32) -> [usize; 4] {
    // 1. Edge case safety: clamp mutation rate between 0.0 and 1.0
    let rate = mutation_rate.clamp(0.0, 1.0);

    // 2. Define the biological distribution of mutations (Sums to 1.0)
    // Out of all mutations: 80% are substitutions, 14% are deletions, 6% are insertions
    let pct_substitute = 0.80;
    let pct_delete = 0.14;
    let pct_insert = 0.06;

    // 3. Calculate absolute probabilities for each step
    let prob_do_nothing = 1.0 - rate;
    let prob_delete    = rate * pct_delete;
    let prob_substitute= rate * pct_substitute;
    let prob_insert    = rate * pct_insert;

    // 4. Scale up by a large multiplier (e.g., 1,000,000) so that
    // even very small mutation rates don't get truncated to 0.
    const SCALE: f32 = 1_000_000.0;

    let do_nothing = (prob_do_nothing * SCALE) as usize;
    let delete     = (prob_delete * SCALE) as usize;
    let substitute = (prob_substitute * SCALE) as usize;
    let insert     = (prob_insert * SCALE) as usize;

    [do_nothing, delete, substitute, insert]
}

pub fn mutate_seq(seq: &ByteSequence, mutation_rate: f32) -> ByteSequence {
    let weights = generate_mutation_weights(mutation_rate);
    let mut res: Vec<u8> = Vec::new();
    let actions = [
            OneMutationStep::DoNothing,
            OneMutationStep::Delete,
            OneMutationStep::Substitute,
            OneMutationStep::Insert,
        ];

    let dist = WeightedIndex::new(&weights).unwrap();
    let mut rng = thread_rng();

    let bases = [b'A', b'C', b'G', b'T'];

    for &base in &seq.bytes_vec {
        let action = actions[dist.sample(&mut rng)];

        match action {
            OneMutationStep::DoNothing => {res.push(base);}
            OneMutationStep::Delete => {}
            OneMutationStep::Substitute => {
                // Force to EFFECTIVELY change the base
                let mut new_base = bases[rng.gen_range(0..4)];
                while new_base == base {
                    new_base = bases[rng.gen_range(0..4)];
                }
                res.push(new_base);
            }
            OneMutationStep::Insert => {
                res.push(base);
                let inserted_base = bases[rng.gen_range(0..4)];
                res.push(inserted_base);
            }
        }
    }

    let mut_id = format!("{} mutation (rate = {})",seq.id, mutation_rate);

    return ByteSequence { id: mut_id, bytes_vec: res };
}
