//! Every position (and rotation) where a trained assembly fits on the target mesh.

use std::collections::HashMap;

use super::graph::FaceGraph;
use super::model::{TileId, WfcModel};

#[derive(Clone, Debug)]
pub struct Placement {
    pub pattern: usize,
    pub category: usize,
    /// Target face of every pattern cell.
    pub cells: Vec<usize>,
    pub tiles: Vec<TileId>,
    /// Every rotation set (one rotation per cell) that maps the pattern onto these faces.
    pub rots: Vec<Vec<usize>>,
}

/// Rotate a 4-bit side mask by `r` sides.
fn rotate_mask(m: u8, r: usize) -> u8 {
    ((m << r) | (m >> ((4 - r) % 4))) & 0b1111
}

/// All placements of pattern `pi`. Boundary sides must coincide exactly with the target's naked
/// sides; a pattern side trained as open may land on a closed side, but a target window side must
/// be open in the pattern; every cell's trained boundary signature must be allowed for its tile.
pub fn find_placements(model: &WfcModel, pi: usize, graph: &FaceGraph, rotate: bool) -> Vec<Placement> {
    let pat = &model.patterns[pi];
    let k_cells = pat.cells.len();
    let mut found: Vec<Placement> = Vec::new();
    let mut by_cells: HashMap<Vec<usize>, usize> = HashMap::new();

    // The trained signature does not depend on the position: check it once.
    if !pat.cells.iter().all(|c| model.signature_allowed(c.tile, c.signature)) {
        return found;
    }

    for t0 in 0..graph.len() {
        for r0 in 0..if rotate { 4 } else { 1 } {
            let mut m = vec![t0];
            let mut r = vec![r0];
            let mut ok = true;
            for k in 1..k_cells {
                let (a, sa, sb) = pat.tree[k];
                match graph.nbr[m[a]][(sa + r[a]) % 4] {
                    Some((face, side)) => {
                        m.push(face);
                        r.push((side + 4 - sb) % 4);
                    }
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok || (1..m.len()).any(|i| m[..i].contains(&m[i])) {
                continue;
            }
            if !rotate && r.iter().any(|&x| x != 0) {
                continue;
            }
            let sides_fit = pat.cells.iter().enumerate().all(|(k, c)| {
                let (pc, po) = (rotate_mask(c.closed, r[k]), rotate_mask(c.open, r[k]));
                let (tc, to) = (graph.closed[m[k]], graph.open[m[k]]);
                (pc | po) == (tc | to) && (to & !po) == 0
            });
            if !sides_fit {
                continue;
            }
            let links_fit = pat.links.iter().all(|&[a, sa, b, sb]| {
                graph.nbr[m[a]][(sa + r[a]) % 4] == Some((m[b], (sb + r[b]) % 4))
            });
            if !links_fit {
                continue;
            }
            match by_cells.get(&m) {
                Some(&i) => found[i].rots.push(r),
                None => {
                    by_cells.insert(m.clone(), found.len());
                    found.push(Placement {
                        pattern: pi,
                        category: pat.category,
                        tiles: pat.cells.iter().map(|c| c.tile).collect(),
                        cells: m,
                        rots: vec![r],
                    });
                }
            }
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quads::mesh::Quads;
    use crate::quads::polyline::point;

    pub(crate) fn strip_model() -> WfcModel {
        WfcModel::from_json(r#"{
            "version": 2,
            "direction_convention": ["AB", "BC", "CD", "DA"],
            "tiles": {"A": {}, "B": {}, "Empty": {}},
            "transitions": {"A": {"B": 1, "Empty": 1}, "B": {"A": 1, "Empty": 1}, "Empty": {"A": 1, "B": 1, "Empty": 1}},
            "diagonal_transitions": {"A": {"Empty": 1}, "B": {"Empty": 1}, "Empty": {"A": 1, "B": 1}},
            "diagonal_limits": {"A": {}, "B": {}},
            "boundary_signatures": {"A": [[3, 0]], "B": [[3, 0]]},
            "patterns": [{
                "cells": [{"tile": "A", "closed": [0, 2, 3], "open": []}, {"tile": "B", "closed": [0, 1, 2], "open": []}],
                "links": [[0, 1, 1, 3]], "block_name": "AB", "category": "AB"
            }]
        }"#).unwrap()
    }

    #[test]
    fn rotate_mask_wraps() {
        assert_eq!(rotate_mask(0b0001, 1), 0b0010);
        assert_eq!(rotate_mask(0b1000, 1), 0b0001);
        assert_eq!(rotate_mask(0b1101, 0), 0b1101);
        assert_eq!(rotate_mask(0b0011, 3), 0b1001);
    }

    #[test]
    fn two_cell_pattern_fits_strip_both_ways() {
        let g: Vec<Vec<_>> = (0..=2).map(|i| (0..=1).map(|j| point(i as f64, j as f64)).collect()).collect();
        let mesh = Quads::from_grid(&g).to_mesh();
        let graph = FaceGraph::new(&mesh, &[], 1e-6).unwrap();
        let model = strip_model();
        let found = find_placements(&model, 0, &graph, true);
        let mut cells: Vec<_> = found.iter().map(|p| (p.cells.clone(), p.rots.clone())).collect();
        cells.sort();
        assert_eq!(cells, vec![(vec![0, 1], vec![vec![0, 0]]), (vec![1, 0], vec![vec![2, 2]])]);
        assert!(find_placements(&model, 0, &graph, false).iter().all(|p| p.rots.iter().all(|r| r.iter().all(|&x| x == 0))));
    }
}
