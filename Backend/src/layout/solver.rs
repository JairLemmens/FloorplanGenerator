//! Randomised constructive solver (port of the Grasshopper `run_once`): place fixed assemblies,
//! fill category quotas in priority order, extend wall runs, optionally keep filling, and keep the
//! best of many attempts. Attempt `i` uses its own random stream, so the result does not depend on
//! how many threads run the attempts.
//!
//! **Wall runs.** Blocks in [`WfcModel::wall_runs`] (cabinets) line up along a wall: a new one is
//! placed next to one already there when it can be, with its back on the same wall, and after the
//! quotas every run is extended along its wall while there is room (beyond the quota). Two of them
//! may only touch side by side on the same wall, so a run never turns a corner and they all face
//! the same way.

use opengeometry::geometry::poly2d::Pt2;
use rayon::prelude::*;

use super::graph::FaceGraph;
use super::model::{TileId, WfcModel};
use super::placements::Placement;
use super::rng::Rng;

/// Attempts evaluated per parallel batch; the early exit is checked between batches.
const BATCH: usize = 64;

pub struct Problem<'a> {
    pub model: &'a WfcModel,
    pub graph: &'a FaceGraph,
    pub placements: &'a [Placement],
    /// Requested count per model category.
    pub quota: Vec<u32>,
    /// Categories to fill, highest priority first.
    pub priority: Vec<usize>,
    /// Placements applied before solving (manual placements); they count toward the quota.
    pub fixed: Vec<usize>,
    pub fill: bool,
    /// Per placement: `Some` for a wall-run block, see [`wall_runs`].
    pub runs: Vec<Option<Run>>,
}

/// A placement of a wall-run block (one cell, back on a wall).
#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    /// Index of the block in [`WfcModel::wall_runs`].
    pub block: usize,
    /// Placements of the same block on the faces either side of this one along the wall, with their back on the same
    /// wall: the placements that continue the run.
    pub partners: Vec<usize>,
}

/// Largest bend of the wall between two cells of a run; a run stops where the wall turns more.
const MAX_RUN_BEND_DEG: f64 = 20.0;

/// Wall-run information per placement. The back of a placed cell lies on face side `b` (its rotated back side). The
/// wall continues on the face `g` across side `b + 1`, whose back is then its side `gs + 1` (`gs`: the side `g`
/// shares), and on the face across side `b + 3`, whose back is its side `gs + 3`, as long as the two back sides run
/// within [`MAX_RUN_BEND_DEG`] of each other. `points`: the corners of every face (counter-clockwise, side `i` from
/// corner `i` to `i + 1`).
pub fn wall_runs(model: &WfcModel, graph: &FaceGraph, points: &[Vec<Pt2>], placements: &[Placement]) -> Vec<Option<Run>> {
    let dir = |face: usize, side: usize| {
        let (a, b) = (points[face][side], points[face][(side + 1) % 4]);
        let len = (b.x - a.x).hypot(b.z - a.z);
        if len > 0.0 { ((b.x - a.x) / len, (b.z - a.z) / len) } else { (0.0, 0.0) }
    };
    let straight = MAX_RUN_BEND_DEG.to_radians().cos();
    // (block, face, back side) of every placement of a wall-run block
    let key: Vec<Option<(usize, usize, usize)>> = placements.iter().map(|pl| {
        let pat = &model.patterns[pl.pattern];
        let block = model.wall_runs.iter().position(|b| *b == pat.block_name)?;
        let back = pat.back_side[0]? as usize;
        let mut sides = pl.rots.iter().map(|r| (back + r[0]) % 4);
        let side = sides.next()?;
        // every rotation set must agree on where the back is, or the orientation would be left to chance
        sides.all(|x| x == side).then_some((block, pl.cells[0], side))
    }).collect();
    key.iter().map(|k| {
        let (block, face, b) = (*k)?;
        let d = dir(face, b);
        let next: Vec<(usize, usize)> = [(1, 1), (3, 3)].iter()
            .filter_map(|&(across, turn)| graph.nbr[face][(b + across) % 4].map(|(g, gs)| (g, (gs + turn) % 4)))
            .filter(|&(g, gb)| {
                let e = dir(g, gb);
                d.0 * e.0 + d.1 * e.1 >= straight
            })
            .collect();
        let partners = key.iter().enumerate()
            .filter(|(_, o)| o.is_some_and(|(ob, g, gb)| ob == block && next.contains(&(g, gb))))
            .map(|(j, _)| j)
            .collect();
        Some(Run { block, partners })
    }).collect()
}

/// Chosen placements in the order they were applied, and the attempt's score:
/// `(quota score, covered faces)`, or `(covered faces, quota score)` when filling.
#[derive(Clone, Debug, PartialEq)]
pub struct Attempt {
    pub chosen: Vec<usize>,
    pub score: (usize, usize),
}

struct State<'a> {
    p: &'a Problem<'a>,
    by_category: Vec<Vec<usize>>,
    occupied: Vec<Option<usize>>,
    tile_of: Vec<Option<TileId>>,
    counts: Vec<u32>,
    chosen: Vec<usize>,
}

impl<'a> State<'a> {
    fn new(p: &'a Problem<'a>) -> Self {
        let n = p.graph.len();
        let mut by_category = vec![Vec::new(); p.model.categories.len()];
        for (i, pl) in p.placements.iter().enumerate() {
            by_category[pl.category].push(i);
        }
        State {
            p,
            by_category,
            occupied: vec![None; n],
            tile_of: vec![None; n],
            counts: vec![0; p.model.categories.len()],
            chosen: Vec::new(),
        }
    }

    fn new_tile(pl: &Placement, face: usize) -> Option<TileId> {
        pl.cells.iter().position(|&c| c == face).map(|k| pl.tiles[k])
    }

    /// Every diagonal contact around the placement's cells was seen in the sample, and no face
    /// gets more diagonal neighbours of a tile than the sample's maximum.
    fn diagonal_ok(&self, pl: &Placement) -> bool {
        let (model, graph) = (self.p.model, self.p.graph);
        let mut affected = pl.cells.clone();
        for &c in &pl.cells {
            affected.extend(graph.diagonal[c].iter().copied().filter(|&d| self.tile_of[d].is_some()));
        }
        let mut counts: Vec<(TileId, f64)> = Vec::new();
        for &c in &affected {
            let a = Self::new_tile(pl, c).or(self.tile_of[c]).unwrap();
            counts.clear();
            for &d in &graph.diagonal[c] {
                let Some(b) = Self::new_tile(pl, d).or(self.tile_of[d]) else { continue };
                if !model.diagonal_compatible(a, b) {
                    return false;
                }
                match counts.iter_mut().find(|(t, _)| *t == b) {
                    Some((_, k)) => *k += 1.0,
                    None => counts.push((b, 1.0)),
                }
            }
            if counts.iter().any(|&(b, k)| k > model.diagonal_limit(a, b)) {
                return false;
            }
        }
        true
    }

    /// Every edge contact between the placement and already placed tiles was seen in the sample.
    fn edge_ok(&self, pl: &Placement) -> bool {
        pl.cells.iter().zip(&pl.tiles).all(|(&c, &a)| {
            self.p.graph.edge_neighbors(c).all(|d| match self.tile_of[d] {
                Some(b) if !pl.cells.contains(&d) => self.p.model.edge_compatible(a, b),
                _ => true,
            })
        })
    }

    fn feasible(&self, i: usize) -> bool {
        let pl = &self.p.placements[i];
        pl.cells.iter().all(|&c| self.occupied[c].is_none()) && self.edge_ok(pl) && self.diagonal_ok(pl) && self.run_ok(i)
    }

    /// A wall-run block only touches another of its kind side by side along the same wall (as a partner), so runs
    /// never turn a corner or stand in front of each other, and all face the same way.
    fn run_ok(&self, i: usize) -> bool {
        let Some(run) = &self.p.runs[i] else { return true };
        let face = self.p.placements[i].cells[0];
        self.p.graph.edge_neighbors(face).all(|g| match self.occupied[g] {
            Some(j) => !self.p.runs[j].as_ref().is_some_and(|r| r.block == run.block) || run.partners.contains(&j),
            None => true,
        })
    }

    /// Placement `i` continues a run already placed.
    fn extends_run(&self, i: usize) -> bool {
        self.p.runs[i].as_ref().is_some_and(|run| run.partners.iter().any(|&j| self.chosen_here(j)))
    }

    /// Placement `i` could start a run: one of the faces either side along the wall is still free.
    fn has_room_for_run(&self, i: usize) -> bool {
        self.p.runs[i].as_ref().is_some_and(|run| run.partners.iter().any(|&j| self.occupied[self.p.placements[j].cells[0]].is_none()))
    }

    /// Placement `j` (one cell) has been applied.
    fn chosen_here(&self, j: usize) -> bool {
        self.occupied[self.p.placements[j].cells[0]] == Some(j)
    }

    /// Feasible placements of category `cat` that continue a run, or failing that, start one where it can grow.
    fn run_candidates(&self, cat: usize) -> Vec<usize> {
        let runs: Vec<usize> = self.by_category[cat].iter().copied().filter(|&i| self.p.runs[i].is_some()).collect();
        if runs.is_empty() {
            return runs;
        }
        let ext: Vec<usize> = runs.iter().copied().filter(|&i| self.extends_run(i) && self.feasible(i)).collect();
        if !ext.is_empty() {
            return ext;
        }
        runs.into_iter().filter(|&i| self.has_room_for_run(i) && self.feasible(i)).collect()
    }

    fn apply(&mut self, i: usize) {
        let pl = &self.p.placements[i];
        for (&c, &t) in pl.cells.iter().zip(&pl.tiles) {
            self.occupied[c] = Some(i);
            self.tile_of[c] = Some(t);
        }
        self.counts[pl.category] += 1;
        self.chosen.push(i);
    }

    /// Feasible placements grouped by pattern, groups in order of first appearance.
    fn group_by_pattern(&self, candidates: impl Iterator<Item = usize>) -> Vec<Vec<usize>> {
        let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
        for i in candidates {
            if !self.feasible(i) {
                continue;
            }
            let pat = self.p.placements[i].pattern;
            match groups.iter_mut().find(|(p, _)| *p == pat) {
                Some((_, g)) => g.push(i),
                None => groups.push((pat, vec![i])),
            }
        }
        groups.into_iter().map(|(_, g)| g).collect()
    }

    /// Random feasible placement of one category: one continuing a wall run if there is one, else one starting a run
    /// with room to grow, else block uniformly, then position uniformly.
    fn pick_in(&self, cat: usize, rng: &mut Rng) -> Option<usize> {
        let runs = self.run_candidates(cat);
        if !runs.is_empty() {
            return Some(*rng.choose(&runs));
        }
        let groups = self.group_by_pattern(self.by_category[cat].iter().copied());
        if groups.is_empty() {
            return None;
        }
        let group = rng.choose(&groups).clone();
        Some(*rng.choose(&group))
    }

    /// Fill phase: category weighted by `weight`, then block and position uniformly.
    fn pick_weighted(&self, weight: &dyn Fn(usize) -> f64, rng: &mut Rng) -> Option<usize> {
        let mut by_cat: Vec<(usize, Vec<Vec<usize>>)> = Vec::new();
        for cat in self.first_appearance_categories() {
            if weight(cat) <= 0.0 {
                continue;
            }
            let groups = self.group_by_pattern(self.by_category[cat].iter().copied());
            if !groups.is_empty() {
                by_cat.push((cat, groups));
            }
        }
        if by_cat.is_empty() {
            return None;
        }
        let weights: Vec<f64> = by_cat.iter().map(|(c, _)| weight(*c)).collect();
        let groups = &by_cat[rng.choose_weighted(&weights)].1;
        let group = rng.choose(groups).clone();
        Some(*rng.choose(&group))
    }

    /// Categories ordered by their first placement index.
    fn first_appearance_categories(&self) -> Vec<usize> {
        let mut cats: Vec<usize> = (0..self.by_category.len()).filter(|&c| !self.by_category[c].is_empty()).collect();
        cats.sort_by_key(|&c| self.by_category[c][0]);
        cats
    }
}

/// The placements of `candidates` that are feasible once `applied` (taken as valid) are placed: free cells, edge and
/// diagonal contacts seen in the sample, wall runs side by side only.
pub fn feasible_after(p: &Problem, applied: &[usize], candidates: impl IntoIterator<Item = usize>) -> Vec<usize> {
    let mut s = State::new(p);
    for &i in applied {
        s.apply(i);
    }
    candidates.into_iter().filter(|&i| s.feasible(i)).collect()
}

fn run_once(p: &Problem, rng: &mut Rng) -> Option<Attempt> {
    let mut s = State::new(p);
    for &i in &p.fixed {
        if p.placements[i].cells.iter().any(|&c| s.occupied[c].is_some()) {
            return None;
        }
        s.apply(i);
    }
    for &cat in &p.priority {
        while s.counts[cat] < p.quota[cat] {
            match s.pick_in(cat, rng) {
                Some(i) => s.apply(i),
                None => break,
            }
        }
    }
    // Extend the wall runs of the requested categories along their walls while there is room.
    loop {
        let ext: Vec<usize> = p.priority.iter()
            .flat_map(|&c| s.by_category[c].iter().copied())
            .filter(|&i| s.extends_run(i) && s.feasible(i))
            .collect();
        if ext.is_empty() {
            break;
        }
        s.apply(*rng.choose(&ext));
    }
    if p.fill {
        loop {
            let counts = s.counts.clone();
            let weight = |cat: usize| {
                let q = p.quota[cat] as f64;
                if q > 0.0 { q / (1.0 + counts[cat] as f64 / q) } else { 0.0 }
            };
            match s.pick_weighted(&weight, rng) {
                Some(i) => s.apply(i),
                None => break,
            }
        }
    }
    let quota_score: usize = p.quota.iter().enumerate().map(|(c, &q)| s.counts[c].min(q) as usize).sum();
    let covered = s.occupied.iter().filter(|o| o.is_some()).count();
    let score = if p.fill { (covered, quota_score) } else { (quota_score, covered) };
    Some(Attempt { chosen: s.chosen, score })
}

/// Best of `max_attempts` attempts (at least one). Ties keep the earliest attempt. Without `fill`,
/// the search stops at the first attempt (in attempt order) that meets every reachable quota.
pub fn solve(p: &Problem, seed: u64, max_attempts: usize) -> Option<Attempt> {
    let full: usize = p.quota.iter().enumerate()
        .filter(|&(c, _)| p.placements.iter().any(|pl| pl.category == c))
        .map(|(_, &q)| q as usize)
        .sum();
    let total = max_attempts.max(1);
    let mut best: Option<Attempt> = None;
    let mut start = 0;
    while start < total {
        let end = (start + BATCH).min(total);
        let results: Vec<Option<Attempt>> = (start..end)
            .into_par_iter()
            .map(|i| run_once(p, &mut Rng::new(seed, i as u64)))
            .collect();
        for a in results.into_iter().flatten() {
            let done = !p.fill && a.score.0 >= full;
            if best.as_ref().is_none_or(|b| a.score > b.score) {
                best = Some(a);
            }
            if done {
                return best;
            }
        }
        start = end;
    }
    best
}
