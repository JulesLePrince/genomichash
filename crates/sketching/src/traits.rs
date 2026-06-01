use genomichash_core::packed_sequence::PackedSequence;

pub trait Sketcher {
    type SketchT;

    fn encode(&self, packed_seq: &PackedSequence) -> Self::SketchT;
    fn decode(&self, sketch1: &Self::SketchT, sketch2: &Self::SketchT) -> f32;
}
