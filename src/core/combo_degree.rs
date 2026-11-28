// Copyright (c) 2025, 2026 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE for details.

//! GF(2) fold of several ESI degree sets into one neighbor list (xor-combo).

use crate::types::DegreeSetFn;
use std::collections::HashSet;

#[inline]
pub(crate) fn esi_participates(
    sysdec: bool,
    esi: usize,
    num_source: usize,
    num_total: usize,
) -> bool {
    if esi >= num_total {
        true
    } else if esi < num_source {
        sysdec
    } else {
        false
    }
}

/// Toggle-fold degree sets for `esis`; returns sorted neighbor indices.
///
/// Returns `(neighbors, used_esi_count)`.
pub(crate) fn fold_combo_degree_set(
    gen_degree_set: &mut DegreeSetFn,
    esis: &[usize],
    sysdec: bool,
    num_source: usize,
    num_total: usize,
) -> (Vec<usize>, usize) {
    let mut support: HashSet<usize> = HashSet::new();
    let mut used = 0usize;
    for &esi in esis {
        if !esi_participates(sysdec, esi, num_source, num_total) {
            continue;
        }
        used += 1;
        for idx in gen_degree_set(esi) {
            if !support.remove(&idx) {
                support.insert(idx);
            }
        }
    }
    let mut out: Vec<usize> = support.into_iter().collect();
    out.sort_unstable();
    (out, used)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fold_cancels_shared_neighbor() {
        let mut degree_gen: DegreeSetFn = Box::new(|esi| match esi {
            10 => vec![0, 1],
            11 => vec![1, 2],
            _ => vec![],
        });
        let (out, used) = fold_combo_degree_set(&mut degree_gen, &[10, 11], true, 4, 4);
        assert_eq!(used, 2);
        assert_eq!(out, vec![0, 2]);
    }

    #[test]
    fn fold_skips_reserved_band() {
        let mut degree_gen: DegreeSetFn = Box::new(|esi| vec![esi]);
        let (out, used) = fold_combo_degree_set(&mut degree_gen, &[4, 5, 6], true, 4, 6);
        assert_eq!(used, 1);
        assert_eq!(out, vec![6]);
    }
}
