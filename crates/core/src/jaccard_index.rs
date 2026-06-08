use std::{collections::HashSet, hash::Hash};

pub fn jaccard_index<T: Eq + Hash>(e1: &HashSet<T>, e2: &HashSet<T>) -> f32 {
    let intersection_count: f32 = e1.intersection(&e2).count() as f32;
    let union_count = e1.union(&e2).count() as f32;
    return intersection_count/union_count;
}
