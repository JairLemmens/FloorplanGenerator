//! Randomised constructive solver (port of the Grasshopper `run_once`): place fixed assemblies,
//! fill category quotas in priority order, optionally keep filling, and keep the best of many
//! attempts. Attempt `i` uses its own random stream, so the result does not depend on how many
//! threads run the attempts.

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
        pl.cells.iter().all(|&c| self.occupied[c].is_none()) && self.edge_ok(pl) && self.diagonal_ok(pl)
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

    /// Random feasible placement of one category: block uniformly, then position uniformly.
    fn pick_in(&self, cat: usize, rng: &mut Rng) -> Option<usize> {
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
