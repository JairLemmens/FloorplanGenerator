//! Every position (and rotation) where a trained assembly fits on the target mesh.

use std::collections::HashMap;

use super::graph::FaceGraph;
use super::model::{TileId, WallRule, WfcModel};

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

/// A wall-bound block (see [`WallRule`]) placed on faces `m` with rotations `r` keeps its back to a wall: every cell
/// trained with a wall at the block's back has that side on a closed target side, and a pattern without such a cell
/// (one trained away from the walls) needs at least one cell's back on a wall. Under [`WallRule::AnyWall`] some cell
/// must touch a wall.
fn wall_fit(model: &WfcModel, pi: usize, graph: &FaceGraph, m: &[usize], r: &[usize]) -> bool {
    let pat = &model.patterns[pi];
    let on_wall = |k: usize, s: u8| graph.closed[m[k]] & (1 << ((s as usize + r[k]) % 4)) != 0;
    match model.wall_rule(pi) {
        None => true,
        Some(WallRule::AnyWall) => m.iter().any(|&f| graph.closed[f] != 0),
        Some(WallRule::Back(_)) => {
            let mut trained = (0..m.len())
                .filter_map(|k| pat.back_side[k].filter(|&s| pat.cells[k].closed & (1 << s) != 0).map(|s| (k, s)))
                .peekable();
            if trained.peek().is_none() {
                (0..m.len()).any(|k| pat.back_side[k].is_some_and(|s| on_wall(k, s)))
            } else {
                trained.all(|(k, s)| on_wall(k, s))
            }
        }
    }
}

/// All placements of pattern `pi`. Boundary sides must coincide exactly with the target's naked
/// sides; a pattern side trained as open may land on a closed side, but a target window side must
/// be open in the pattern; every cell's trained boundary signature must be allowed for its tile;
/// a wall-bound block keeps its back to a wall ([`wall_fit`]).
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
            if !links_fit || !wall_fit(model, pi, graph, &m, &r) {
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

    /// Single-cell cabinets (v3, with frames): `patterns` is the JSON list of `(closed sides, frame dir, count)`.
    fn cabinet_model(patterns: &[(&str, &str, u32)]) -> WfcModel {
        let pats: Vec<String> = patterns.iter().map(|(closed, dir, count)| format!(
            r#"{{"cells": [{{"tile": "Cabinet", "closed": {closed}, "open": []}}], "links": [], "block_name": "Cabinet",
                "category": "Storage", "count": {count}, "frames": [{{"tile": "Cabinet", "point": [0, 0], "dir": {dir}}}]}}"#
        )).collect();
        WfcModel::from_json(&format!(r#"{{
            "version": 3,
            "direction_convention": ["AB", "BC", "CD", "DA"],
            "tiles": {{"Cabinet": {{}}, "Empty": {{}}}},
            "transitions": {{"Cabinet": {{"Empty": 1}}, "Empty": {{"Cabinet": 1, "Empty": 1}}}},
            "diagonal_transitions": {{"Cabinet": {{"Empty": 1}}, "Empty": {{"Cabinet": 1}}}},
            "diagonal_limits": {{"Cabinet": {{"Empty": 4}}}},
            "boundary_signatures": {{"Cabinet": [[0, 0], [1, 0], [2, 0]]}},
            "patterns": [{}]
        }}"#, pats.join(","))).unwrap()
    }

    fn grid3() -> FaceGraph {
        let g: Vec<Vec<_>> = (0..=3).map(|i| (0..=3).map(|j| point(i as f64, j as f64)).collect()).collect();
        FaceGraph::new(&Quads::from_grid(&g).to_mesh(), &[], 1e-6).unwrap()
    }

    #[test]
    fn consistent_wall_side_becomes_the_back_and_floating_patterns_are_dropped() {
        // Side 2 of a face whose side 0 runs along +x faces +y: both wall-touching instances have their wall at +y.
        let model = cabinet_model(&[("[2]", "[1, 0]", 2), ("[]", "[1, 0]", 1)]);
        assert_eq!(model.walls.get("Cabinet"), Some(&WallRule::Back(1)));
        assert_eq!(model.patterns[0].back_side, vec![Some(2)]);
        assert_eq!(model.patterns[1].back_side, vec![Some(2)]);
        assert!(model.warnings.is_empty());
        let graph = grid3();
        // Against a wall: the four edge-middle faces, one rotation each, back side on the wall.
        let found = find_placements(&model, 0, &graph, true);
        assert_eq!(found.len(), 4);
        for p in &found {
            assert_eq!(p.rots.len(), 1);
            assert_ne!(graph.closed[p.cells[0]] & (1 << ((2 + p.rots[0][0]) % 4)), 0);
        }
        // The pattern trained away from the walls only fits the centre face, which has no wall: it is never placed.
        assert!(find_placements(&model, 1, &graph, true).is_empty());
    }

    #[test]
    fn disagreeing_wall_sides_only_keep_the_block_against_a_wall() {
        // Two instances with the wall at +y, two at -x (side 1 of a face whose side 0 runs along -x).
        let model = cabinet_model(&[("[2]", "[1, 0]", 2), ("[1]", "[-1, 0]", 2), ("[]", "[1, 0]", 1)]);
        assert_eq!(model.walls.get("Cabinet"), Some(&WallRule::AnyWall));
        assert_eq!(model.warnings.len(), 1);
        assert!(model.warnings[0].1.contains("+y 2, -x 2"), "{}", model.warnings[0].1);
        assert!(find_placements(&model, 2, &grid3(), true).is_empty());
    }

    #[test]
    fn blocks_mostly_away_from_walls_are_free_standing() {
        let model = cabinet_model(&[("[2]", "[1, 0]", 1), ("[]", "[1, 0]", 1)]);
        assert!(model.walls.is_empty());
        assert_eq!(find_placements(&model, 1, &grid3(), true).len(), 1);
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
