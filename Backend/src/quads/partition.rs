//! Several SDFs -> one conforming partition into polygons, plus partition-aware straightening.
//!
//! All spaces are extracted together instead of one outline per space:
//!   1. every pixel inside the domain gets the space with the lowest SDF (argmin; where SDFs overlap
//!      the space the pixel is deepest inside wins), pixels outside get the label OUTSIDE = K
//!   2. label cleanup (`merge_thin_faces`): stray fragments and faces thinner than `min_width`
//!      pixels go to the neighbour they share the longest border with
//!   3. 2x2 corner masks -> `extract::trace_boundaries`: polylines along which exactly two labels
//!      meet, each tagged with those labels, ending in junctions where 3+ labels meet
//!   4. nearby polyline ends of the same boundary are merged (the 4-neighbour tracer leaves gaps
//!      at diagonal steps); sub-pixel refinement moves each vertex onto sdf_a = sdf_b of its faces
//!      (the domain's zero level against OUTSIDE), junctions to the least-squares point of all
//!   5. Douglas-Peucker + corner sharpening per boundary, then per face its boundaries are chained
//!      into loops. Faces whose boundary does not close are merged away and extraction is repeated.
//!
//! Vertices are shared by index: every boundary belongs to exactly two faces, and moving a vertex
//! moves it for every face that uses it, so the faces stay a conforming tiling.
//!
//! Coordinates: pixel (row i, col j) of an (R, R) grid is at (x, y) = (j, i) / (R - 1); SDF values
//! are in the same units as the coordinates up to a constant factor (only their zero levels and
//! differences are used).

use std::collections::{BTreeMap, BTreeSet, HashMap};

use super::douglas_peucker::dp_keep;
use super::extract::{Mask256, trace_boundaries};
use super::union_find::UnionFind;

pub type P2 = [f64; 2];

#[derive(Clone, Debug, PartialEq)]
pub struct PartitionEdge {
    /// vertex indices along the boundary (first == last for a closed boundary)
    pub verts: Vec<usize>,
    /// the two faces on either side, faces[0] < faces[1]; faces[1] == outside for the domain boundary
    pub faces: [usize; 2],
}

#[derive(Clone, Debug, Default)]
pub struct Partition {
    pub vertices: Vec<P2>,
    pub edges: Vec<PartitionEdge>,
    pub outside: usize,
    /// face -> its closed vertex loops, largest first
    pub loops: BTreeMap<usize, Vec<Vec<usize>>>,
    /// faces that own boundaries that could not be chained into a loop
    pub failed: Vec<usize>,
    /// thin face -> face it was merged into
    pub merged: BTreeMap<usize, usize>,
}

#[derive(Clone, Debug)]
pub struct PartitionParams {
    /// tracer Douglas-Peucker tolerance (pixels)
    pub smoothing: f64,
    pub refine: bool,
    /// max sub-pixel refinement move (pixels)
    pub max_move: f64,
    /// Douglas-Peucker tolerance after refinement (pixels)
    pub simplify: f64,
    /// chamfers shorter than this (pixels) become sharp corners; 0 disables
    pub sharpen: f64,
    /// faces narrower than this (pixels, 2 x max inner distance) are merged into a neighbour
    pub min_width: f64,
}

impl Default for PartitionParams {
    fn default() -> Self {
        Self { smoothing: 1.0, refine: true, max_move: 1.0, simplify: 1.5, sharpen: 4.0, min_width: 3.0 }
    }
}

#[derive(Clone, Debug)]
pub struct StraightenParams {
    /// consecutive segments within this angle (radians) start as one straight section
    pub theta_normal: f64,
    /// neighbouring sections within this angle are merged
    pub theta_merge: f64,
    /// sections shorter than this (coordinate units) are absorbed by a neighbour
    pub lth: f64,
    /// pull towards the original vertex position (matters only for near-parallel lines)
    pub reg: f64,
    /// max vertex move (coordinate units)
    pub max_move: f64,
    /// weight of wall sections snapped onto the domain outline
    pub wall_weight: f64,
    /// max distance of a wall section from a domain edge to snap onto it
    pub snap_tol: f64,
    /// with a domain: replace every wall boundary by the exact domain outline afterwards
    /// (`Partition::with_exact_walls`), so the partition covers exactly the domain
    pub exact_walls: bool,
    /// chains (0 = off; needs chain_tol > 0 too): at a junction, end sections of two interior
    /// boundaries whose directions differ by less than this (radians) and whose lines lie within
    /// chain_tol of each other continue each other; linked sections (through any number of
    /// junctions) share one line (length-weighted mean direction through their weighted centre)
    pub chain_theta: f64,
    /// max offset (coordinate units) between two chained sections' lines
    pub chain_tol: f64,
    /// at a junction a chain passes through, the chain's line gets this weight (1 = no change), so
    /// the junction stays on the through-wall and the stem meets it
    pub through_weight: f64,
    /// with a domain: interior lines within this angle (radians) of the plan's 90-degree frame
    /// (`frame_dirs`) take the frame direction (0 = off)
    pub theta90: f64,
    /// with theta90: a frame-snapped line within this distance of the parallel line through a domain
    /// vertex moves onto it (0 = off)
    pub ext: f64,
    /// with a domain: an interior section shorter than this that is off the frame is removed --
    /// between two sections at least 20 degrees apart (the corner goes to where they meet), or at a
    /// boundary end (the next section reaches the junction); 0 = off
    pub collapse: f64,
}

impl Default for StraightenParams {
    fn default() -> Self {
        Self {
            theta_normal: 20f64.to_radians(),
            theta_merge: 20f64.to_radians(),
            lth: 0.006,
            reg: 1e-2,
            max_move: 0.02,
            wall_weight: 4.0,
            snap_tol: 0.01,
            exact_walls: false,
            chain_theta: 0.0,
            chain_tol: 0.0,
            through_weight: 1.0,
            theta90: 0.0,
            ext: 0.0,
            collapse: 0.0,
        }
    }
}

impl StraightenParams {
    /// One threshold between noise and deliberate bends: bends below `kink` are straightened
    /// (theta_normal, theta_merge and chain_theta), bends at or above it are kept.
    pub fn with_kink_angle(mut self, kink: f64) -> Self {
        self.theta_normal = kink;
        self.theta_merge = kink;
        self.chain_theta = kink;
        self
    }
}

// ---------------------------------------------------------------------------
// small geometry helpers
// ---------------------------------------------------------------------------
#[inline]
fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
#[inline]
fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
#[inline]
fn norm(a: P2) -> f64 {
    a[0].hypot(a[1])
}

pub fn signed_area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n).map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1]).sum::<f64>()
}

/// Difference of two undirected directions (mod pi), in [0, pi/2].
fn angdiff(a: f64, b: f64) -> f64 {
    let d = (a - b).abs() % std::f64::consts::PI;
    d.min(std::f64::consts::PI - d)
}

/// Solve the symmetric 2x2 system [[a, b], [b, c]] x = r.
fn solve2(a: f64, b: f64, c: f64, r: P2) -> P2 {
    let det = a * c - b * b;
    [(c * r[0] - b * r[1]) / det, (a * r[1] - b * r[0]) / det]
}

/// Minimum-norm least-squares solution of J x = rhs (rows of J are 2-vectors), as numpy lstsq.
fn lstsq2(jac: &[P2], rhs: &[f64]) -> P2 {
    let (mut a, mut b, mut c, mut g) = (0.0, 0.0, 0.0, [0.0; 2]);
    for (j, &r) in jac.iter().zip(rhs) {
        a += j[0] * j[0];
        b += j[0] * j[1];
        c += j[1] * j[1];
        g[0] += j[0] * r;
        g[1] += j[1] * r;
    }
    // eigen-decomposition of the normal matrix; drop directions with tiny singular values
    let tr = 0.5 * (a + c);
    let disc = (0.25 * (a - c) * (a - c) + b * b).sqrt();
    let (l1, l2) = (tr + disc, tr - disc);
    let v1 = if b.abs() > 1e-300 { let v = [l1 - c, b]; let n = norm(v); [v[0] / n, v[1] / n] } else if a >= c { [1.0, 0.0] } else { [0.0, 1.0] };
    let v2 = [-v1[1], v1[0]];
    let cut = (f64::EPSILON * jac.len().max(2) as f64).powi(2) * l1.max(0.0);
    let mut x = [0.0; 2];
    for (l, v) in [(l1, v1), (l2, v2)] {
        if l > cut && l > 0.0 {
            let t = dot(v, g) / l;
            x[0] += t * v[0];
            x[1] += t * v[1];
        }
    }
    x
}

/// Value and gradient (pixel units) of grid f (r x r, row-major) at pixel coords (x = col, y = row).
fn bilinear(f: &[f64], r: usize, x: f64, y: f64) -> (f64, P2) {
    let hi = r as f64 - 1.000001;
    let (x, y) = (x.clamp(0.0, hi), y.clamp(0.0, hi));
    let (j, i) = (x as usize, y as usize);
    let (tx, ty) = (x - j as f64, y - i as f64);
    let at = |ii: usize, jj: usize| f[ii * r + jj];
    let (f00, f01, f10, f11) = (at(i, j), at(i, j + 1), at(i + 1, j), at(i + 1, j + 1));
    let v = f00 * (1.0 - tx) * (1.0 - ty) + f01 * tx * (1.0 - ty) + f10 * (1.0 - tx) * ty + f11 * tx * ty;
    let gx = (f01 - f00) * (1.0 - ty) + (f11 - f10) * ty;
    let gy = (f10 - f00) * (1.0 - tx) + (f11 - f01) * tx;
    (v, [gx, gy])
}

// ---------------------------------------------------------------------------
// label cleanup
// ---------------------------------------------------------------------------
/// Max Euclidean distance (pixels) from a pixel of `mask` to the nearest pixel outside it
/// (outside the grid counts as outside), via the Felzenszwalb squared distance transform on the
/// mask's bounding box.
fn max_inner_distance(mask: &[bool], r: usize) -> f64 {
    let (mut i0, mut i1, mut j0, mut j1) = (usize::MAX, 0, usize::MAX, 0);
    for (p, &m) in mask.iter().enumerate() {
        if m {
            let (i, j) = (p / r, p % r);
            i0 = i0.min(i);
            i1 = i1.max(i);
            j0 = j0.min(j);
            j1 = j1.max(j);
        }
    }
    if i0 == usize::MAX {
        return 0.0;
    }
    let (h, w) = (i1 - i0 + 3, j1 - j0 + 3); // bounding box + 1 pixel padding
    const INF: f64 = 1e20;
    let mut d: Vec<f64> = (0..h * w)
        .map(|p| {
            let (i, j) = (p / w, p % w);
            let inside = i >= 1 && j >= 1 && i < h - 1 && j < w - 1 && mask[(i0 + i - 1) * r + j0 + j - 1];
            if inside { INF } else { 0.0 }
        })
        .collect();
    fn dt1(f: &[f64]) -> Vec<f64> {
        let n = f.len();
        let (mut v, mut z) = (vec![0usize; n], vec![0.0f64; n + 1]);
        let mut k = 0;
        z[0] = f64::NEG_INFINITY;
        z[1] = f64::INFINITY;
        for q in 1..n {
            let mut s;
            loop {
                let p = v[k];
                s = ((f[q] + (q * q) as f64) - (f[p] + (p * p) as f64)) / (2.0 * (q as f64 - p as f64));
                if s <= z[k] && k > 0 { k -= 1 } else { break }
            }
            k += 1;
            v[k] = q;
            z[k] = s;
            z[k + 1] = f64::INFINITY;
        }
        let mut out = vec![0.0; n];
        k = 0;
        for (q, o) in out.iter_mut().enumerate() {
            while z[k + 1] < q as f64 {
                k += 1;
            }
            let p = v[k];
            *o = (q as f64 - p as f64).powi(2) + f[p];
        }
        out
    }
    for j in 0..w {
        let col: Vec<f64> = (0..h).map(|i| d[i * w + j]).collect();
        for (i, v) in dt1(&col).into_iter().enumerate() {
            d[i * w + j] = v;
        }
    }
    let mut best = 0.0f64;
    for i in 0..h {
        let row = dt1(&d[i * w..(i + 1) * w]);
        best = best.max(row.into_iter().fold(0.0, f64::max));
    }
    best.sqrt()
}

/// Label counts on the 8-neighbour ring around `mask`.
fn border_counts(labels: &[usize], mask: &[bool], r: usize) -> BTreeMap<usize, usize> {
    let mut ring = vec![false; r * r];
    for (p, &m) in mask.iter().enumerate() {
        if !m {
            continue;
        }
        let (i, j) = ((p / r) as isize, (p % r) as isize);
        for di in -1..=1 {
            for dj in -1..=1 {
                let (ii, jj) = (i + di, j + dj);
                if ii >= 0 && jj >= 0 && (ii as usize) < r && (jj as usize) < r {
                    let q = ii as usize * r + jj as usize;
                    if !mask[q] {
                        ring[q] = true;
                    }
                }
            }
        }
    }
    let mut c = BTreeMap::new();
    for (q, &on) in ring.iter().enumerate() {
        if on {
            *c.entry(labels[q]).or_insert(0) += 1;
        }
    }
    c
}

/// Neighbour label `mask` shares the longest border with (not `exclude`; outside only if there
/// is no other neighbour; ties -> smallest label).
fn best_neighbour(labels: &[usize], mask: &[bool], r: usize, exclude: usize, outside: usize) -> Option<usize> {
    let c: Vec<(usize, usize)> = border_counts(labels, mask, r).into_iter().filter(|&(k, _)| k != exclude).collect();
    let inner: Vec<(usize, usize)> = c.iter().copied().filter(|&(k, _)| k != outside).collect();
    let c = if inner.is_empty() { c } else { inner };
    let mut best: Option<(usize, usize)> = None;
    for (k, n) in c {
        if best.is_none_or(|(_, bn)| n > bn) {
            best = Some((k, n));
        }
    }
    best.map(|(k, _)| k)
}

/// 4-connected components of `mask`: (component id per pixel (0 = background), sizes).
fn components(mask: &[bool], r: usize) -> (Vec<usize>, Vec<usize>) {
    let mut comp = vec![0usize; r * r];
    let mut sizes = Vec::new();
    for s in 0..r * r {
        if !mask[s] || comp[s] != 0 {
            continue;
        }
        let id = sizes.len() + 1;
        let mut stack = vec![s];
        comp[s] = id;
        let mut n = 0;
        while let Some(p) = stack.pop() {
            n += 1;
            let (i, j) = (p / r, p % r);
            let mut push = |q: usize| {
                if mask[q] && comp[q] == 0 {
                    comp[q] = id;
                    stack.push(q);
                }
            };
            if i > 0 { push(p - r); }
            if i + 1 < r { push(p + r); }
            if j > 0 { push(p - 1); }
            if j + 1 < r { push(p + 1); }
        }
        sizes.push(n);
    }
    (comp, sizes)
}

fn unique_labels(labels: &[usize], outside: usize) -> Vec<usize> {
    labels.iter().copied().filter(|&k| k != outside).collect::<BTreeSet<_>>().into_iter().collect()
}

/// Label-map cleanup before extraction:
/// - every disconnected fragment of a face except its largest goes to the neighbour it borders most
/// - a face narrower than `min_width` pixels (2 x max inner distance), or listed in `force`, is merged
///   into the neighbour it shares the longest border with, thinnest first, until none is left.
///
/// Returns {merged face: face it went to}.
pub fn merge_thin_faces(labels: &mut [usize], r: usize, outside: usize, min_width: f64, force: &BTreeSet<usize>) -> BTreeMap<usize, usize> {
    for k in unique_labels(labels, outside) {
        let mask: Vec<bool> = labels.iter().map(|&l| l == k).collect();
        let (comp, sizes) = components(&mask, r);
        if sizes.len() > 1 {
            let largest = (0..sizes.len()).rev().max_by_key(|&c| sizes[c]).unwrap() + 1;
            for c in 1..=sizes.len() {
                if c == largest {
                    continue;
                }
                let m: Vec<bool> = comp.iter().map(|&x| x == c).collect();
                if let Some(j) = best_neighbour(labels, &m, r, k, outside) {
                    for (l, &on) in labels.iter_mut().zip(&m) {
                        if on {
                            *l = j;
                        }
                    }
                }
            }
        }
    }
    let mut merged = BTreeMap::new();
    while min_width > 0.0 || !force.is_empty() {
        let mut thin: Vec<(f64, usize)> = unique_labels(labels, outside)
            .into_iter()
            .map(|k| {
                let m: Vec<bool> = labels.iter().map(|&l| l == k).collect();
                (2.0 * max_inner_distance(&m, r), k)
            })
            .filter(|&(w, k)| w < min_width || force.contains(&k))
            .collect();
        if thin.is_empty() {
            break;
        }
        thin.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let k = thin[0].1;
        let m: Vec<bool> = labels.iter().map(|&l| l == k).collect();
        match best_neighbour(labels, &m, r, k, outside) {
            Some(j) if j != outside => {
                for (l, &on) in labels.iter_mut().zip(&m) {
                    if on {
                        *l = j;
                    }
                }
                merged.insert(k, j);
            }
            _ => break,
        }
    }
    let keys: Vec<usize> = merged.keys().copied().collect();
    for k in keys {
        // follow chains k -> j -> i
        while let Some(&next) = merged.get(&merged[&k]) {
            merged.insert(k, next);
        }
    }
    merged
}

// ---------------------------------------------------------------------------
// extraction
// ---------------------------------------------------------------------------
/// Merge polyline ends closer than `tol` pixels that belong to the same boundary (same face pair)
/// or meet at a junction: junctions keep their place, other groups go to their midpoint.
fn merge_close_endpoints(edges: Vec<PartitionEdge>, verts: &mut [P2], tol: f64) -> Vec<PartitionEdge> {
    let mut pairs_at: BTreeMap<usize, BTreeSet<[usize; 2]>> = BTreeMap::new();
    for e in &edges {
        for v in [e.verts[0], *e.verts.last().unwrap()] {
            pairs_at.entry(v).or_default().insert(e.faces);
        }
    }
    let ends: Vec<usize> = pairs_at.keys().copied().collect();
    let mut parent: HashMap<usize, usize> = ends.iter().map(|&v| (v, v)).collect();
    fn find(parent: &mut HashMap<usize, usize>, mut v: usize) -> usize {
        while parent[&v] != v {
            let gp = parent[&parent[&v]];
            parent.insert(v, gp);
            v = gp;
        }
        v
    }
    for i in 0..ends.len() {
        for j in i + 1..ends.len() {
            let (vi, vj) = (ends[i], ends[j]);
            if norm(sub(verts[vj], verts[vi])) >= tol {
                continue;
            }
            let junction = pairs_at[&vi].len() > 1 || pairs_at[&vj].len() > 1;
            if !(junction || !pairs_at[&vi].is_disjoint(&pairs_at[&vj])) {
                continue;
            }
            let (a, b) = (find(&mut parent, vi), find(&mut parent, vj));
            if a != b {
                parent.insert(b, a);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &v in &ends {
        let root = find(&mut parent, v);
        groups.entry(root).or_default().push(v);
    }
    let mut remap = HashMap::new();
    for (root, vs) in groups {
        if vs.len() == 1 {
            continue;
        }
        let junction = vs.iter().copied().find(|v| pairs_at[v].len() > 1);
        let keep = junction.unwrap_or(root);
        if junction.is_none() {
            let n = vs.len() as f64;
            verts[keep] = [vs.iter().map(|&v| verts[v][0]).sum::<f64>() / n, vs.iter().map(|&v| verts[v][1]).sum::<f64>() / n];
        }
        for v in vs {
            remap.insert(v, keep);
        }
    }
    edges
        .into_iter()
        .filter_map(|e| {
            let mut ids: Vec<usize> = e.verts.iter().map(|v| *remap.get(v).unwrap_or(v)).collect();
            ids.dedup();
            (ids.len() >= 2).then_some(PartitionEdge { verts: ids, faces: e.faces })
        })
        .collect()
}

/// A segment shorter than `short` between two longer segments that turn by more than 45 degrees is
/// a chamfered corner: replace its two vertices by the intersection of the neighbouring lines (a new
/// vertex). Ends stay fixed.
fn sharpen(ids: &[usize], verts: &mut Vec<P2>, short: f64) -> Vec<usize> {
    let min_turn = 45f64.to_radians();
    let mut ids = ids.to_vec();
    let mut k = 1;
    while k + 2 < ids.len() {
        let (a, b, c, d) = (verts[ids[k - 1]], verts[ids[k]], verts[ids[k + 1]], verts[ids[k + 2]]);
        let (u, w) = (sub(b, a), sub(d, c));
        let (lu, lw, lbc) = (norm(u), norm(w), norm(sub(c, b)));
        let turn = (dot(u, w) / (lu * lw).max(1e-12)).clamp(-1.0, 1.0).acos();
        if lbc < short && lu > lbc && lw > lbc && turn > min_turn {
            let den = u[0] * w[1] - u[1] * w[0];
            if den.abs() > 1e-9 {
                let t = ((c[0] - a[0]) * w[1] - (c[1] - a[1]) * w[0]) / den;
                let x = [a[0] + t * u[0], a[1] + t * u[1]];
                let mid = [(b[0] + c[0]) / 2.0, (b[1] + c[1]) / 2.0];
                if norm(sub(x, mid)) < 2.0 * short {
                    ids.splice(k..k + 2, [verts.len()]);
                    verts.push(x);
                    continue;
                }
            }
        }
        k += 1;
    }
    ids
}

/// Chain polylines (vertex-index lists) sharing endpoints into loops (without the closing index).
/// Chains that do not close but have 3+ vertices are kept as loops too.
pub fn chain(polylines: &[&[usize]]) -> Vec<Vec<usize>> {
    let mut segs: std::collections::VecDeque<Vec<usize>> = polylines.iter().map(|p| p.to_vec()).collect();
    let mut loops = Vec::new();
    while let Some(mut cur) = segs.pop_front() {
        if cur[0] == *cur.last().unwrap() && cur.len() > 2 {
            cur.pop();
            loops.push(cur);
            continue;
        }
        let mut progress = true;
        while cur[0] != *cur.last().unwrap() && progress {
            progress = false;
            let end = *cur.last().unwrap();
            if let Some(i) = segs.iter().position(|s| s[0] == end || *s.last().unwrap() == end) {
                let s = segs.remove(i).unwrap();
                if s[0] == end {
                    cur.extend_from_slice(&s[1..]);
                } else {
                    cur.extend(s.iter().rev().skip(1));
                }
                progress = true;
            }
        }
        if cur[0] == *cur.last().unwrap() {
            cur.pop();
        }
        if cur.len() >= 3 {
            loops.push(cur);
        }
    }
    loops
}

impl Partition {
    /// Build a partition from shared boundaries; loops and failed faces are derived.
    pub fn new(vertices: Vec<P2>, edges: Vec<PartitionEdge>, outside: usize, merged: BTreeMap<usize, usize>) -> Self {
        let faces: BTreeSet<usize> = edges.iter().flat_map(|e| e.faces).filter(|&f| f != outside).collect();
        let (mut loops, mut failed) = (BTreeMap::new(), Vec::new());
        for k in faces {
            let es: Vec<&[usize]> = edges.iter().filter(|e| e.faces.contains(&k)).map(|e| e.verts.as_slice()).collect();
            let mut lp = chain(&es);
            if lp.is_empty() {
                failed.push(k);
                continue;
            }
            let area = |l: &Vec<usize>| signed_area(&l.iter().map(|&v| vertices[v]).collect::<Vec<_>>()).abs();
            lp.sort_by(|a, b| area(b).partial_cmp(&area(a)).unwrap());
            loops.insert(k, lp);
        }
        Self { vertices, edges, outside, loops, failed, merged }
    }

    fn ccw(&self, lp: &[usize]) -> Vec<P2> {
        let mut p: Vec<P2> = lp.iter().map(|&v| self.vertices[v]).collect();
        if signed_area(&p) < 0.0 {
            p.reverse();
        }
        p
    }

    /// Outer loop of a face, counter-clockwise.
    pub fn polygon(&self, face: usize) -> Option<Vec<P2>> {
        self.loops.get(&face).map(|l| self.ccw(&l[0]))
    }

    /// (face, outer loop) for every face with a loop.
    pub fn polygons(&self) -> Vec<(usize, Vec<P2>)> {
        self.loops.iter().map(|(&k, l)| (k, self.ccw(&l[0]))).collect()
    }

    /// Outer boundary of the partition (its boundaries against OUTSIDE, chained), counter-clockwise.
    pub fn domain_polygon(&self) -> Option<Vec<P2>> {
        let es: Vec<&[usize]> = self.edges.iter().filter(|e| e.faces.contains(&self.outside)).map(|e| e.verts.as_slice()).collect();
        chain(&es)
            .into_iter()
            .map(|l| self.ccw(&l))
            .max_by(|a, b| signed_area(a).partial_cmp(&signed_area(b)).unwrap())
    }

    /// SDFs (k grids of r x r, row-major) -> partition. `domain`: optional (r x r) domain SDF
    /// (default: union of the spaces). Faces are 0..k-1, OUTSIDE = k.
    pub fn from_sdfs(sdfs: &[f64], k: usize, r: usize, domain: Option<&[f64]>, p: &PartitionParams) -> Self {
        Self::from_sdfs_forced(sdfs, k, r, domain, p, BTreeSet::new())
    }

    fn from_sdfs_forced(sdfs0: &[f64], k: usize, r: usize, domain: Option<&[f64]>, p: &PartitionParams, force: BTreeSet<usize>) -> Self {
        let rr = r * r;
        assert_eq!(sdfs0.len(), k * rr, "sdfs must hold k * r * r values");
        let out = k;
        let union: Vec<f64>;
        let dom: &[f64] = match domain {
            Some(d) => d,
            None => {
                union = (0..rr).map(|q| (0..k).map(|s| sdfs0[s * rr + q]).fold(f64::INFINITY, f64::min)).collect();
                &union
            }
        };
        // 1. labels = argmin inside the domain
        let mut labels: Vec<usize> = (0..rr)
            .map(|q| {
                if dom[q] >= 0.0 {
                    return out;
                }
                let mut best = (f64::INFINITY, 0);
                for s in 0..k {
                    if sdfs0[s * rr + q] < best.0 {
                        best = (sdfs0[s * rr + q], s);
                    }
                }
                best.1
            })
            .collect();
        // 2. thin faces; a merged face's SDF becomes part of its new owner's
        let merged = merge_thin_faces(&mut labels, r, out, p.min_width, &force);
        let mut sdfs = sdfs0.to_vec();
        for (&a, &b) in &merged {
            for q in 0..rr {
                sdfs[b * rr + q] = sdfs[b * rr + q].min(sdfs[a * rr + q]);
                sdfs[a * rr + q] = sdfs[a * rr + q].abs() + 1.0;
            }
        }
        // 3. corner masks (corner (i, j) between pixels i..i+1, j..j+1 carries every label around it)
        let c = r - 1;
        let keys: Vec<Mask256> = (0..c * c)
            .map(|q| {
                let (i, j) = (q / c, q % c);
                let mut m = Mask256::default();
                for (di, dj) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                    m.set(labels[(i + di) * r + j + dj]);
                }
                m
            })
            .collect();
        let mut vid: HashMap<[i32; 2], usize> = HashMap::new();
        let mut verts: Vec<P2> = Vec::new();
        let mut edges = Vec::new();
        for te in trace_boundaries(&keys, c, c, p.smoothing) {
            if te.adjacency.popcount() != 2 {
                continue;
            }
            let mut ids: Vec<usize> = te
                .points
                .iter()
                .map(|&[i, j]| {
                    *vid.entry([i, j]).or_insert_with(|| {
                        verts.push([j as f64 + 0.5, i as f64 + 0.5]);
                        verts.len() - 1
                    })
                })
                .collect();
            ids.dedup();
            if ids.len() >= 2 {
                edges.push(PartitionEdge { verts: ids, faces: te.adjacency.pair() });
            }
        }
        // 4. close tracer gaps, sub-pixel refinement
        let mut edges = merge_close_endpoints(edges, &mut verts, 3.0);
        if p.refine && !verts.is_empty() {
            let mut vfaces: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
            for e in &edges {
                for &v in &e.verts {
                    vfaces.entry(v).or_default().extend(e.faces);
                }
            }
            let grid = |f: usize| -> &[f64] { if f == out { dom } else { &sdfs[f * rr..(f + 1) * rr] } };
            for (v, fs) in vfaces {
                let fs: Vec<usize> = fs.into_iter().collect();
                let x0 = verts[v];
                let mut x = x0;
                for _ in 0..3 {
                    let (mut jac, mut res) = (Vec::new(), Vec::new());
                    for (ia, &a) in fs.iter().enumerate() {
                        for &b in &fs[ia + 1..] {
                            let (val, g) = if b == out {
                                bilinear(dom, r, x[0], x[1])
                            } else {
                                let (va, ga) = bilinear(grid(a), r, x[0], x[1]);
                                let (vb, gb) = bilinear(grid(b), r, x[0], x[1]);
                                (va - vb, sub(ga, gb))
                            };
                            res.push(-val);
                            jac.push(g);
                        }
                    }
                    let step = if fs.len() > 2 {
                        lstsq2(&jac, &res)
                    } else {
                        let s = res[0] / dot(jac[0], jac[0]).max(1e-12);
                        [s * jac[0][0], s * jac[0][1]]
                    };
                    x = [x[0] + step[0], x[1] + step[1]];
                    let d = sub(x, x0);
                    let nd = norm(d);
                    if nd > p.max_move {
                        x = [x0[0] + d[0] / nd * p.max_move, x0[1] + d[1] / nd * p.max_move];
                    }
                }
                verts[v] = x;
            }
        }
        // 5. simplify, sharpen, unit coordinates, loops
        for e in &mut edges {
            if p.simplify > 0.0 {
                let pts: Vec<P2> = e.verts.iter().map(|&v| verts[v]).collect();
                e.verts = e.verts.iter().zip(dp_keep(&pts, p.simplify)).filter_map(|(&v, k)| k.then_some(v)).collect();
            }
            if p.sharpen > 0.0 {
                e.verts = sharpen(&e.verts, &mut verts, p.sharpen);
            }
        }
        let s = 1.0 / (r as f64 - 1.0);
        let verts = verts.into_iter().map(|[x, y]| [x * s, y * s]).collect();
        let part = Self::new(verts, edges, out, merged);
        let mut retry = force.clone();
        retry.extend(part.failed.iter().copied());
        if retry.len() > force.len() {
            return Self::from_sdfs_forced(sdfs0, k, r, domain, p, retry);
        }
        part
    }
}

// ---------------------------------------------------------------------------
// straightening
// ---------------------------------------------------------------------------
/// Total-least-squares line through the segments `segs` of polyline `pts` (segment i = pts[i] ->
/// pts[i+1], integrated over its length): (point, unit direction, length).
fn fit_line(pts: &[P2], segs: &[usize]) -> (P2, P2, f64) {
    let mut tot = 0.0;
    let mut c = [0.0; 2];
    for &s in segs {
        let l = norm(sub(pts[s + 1], pts[s]));
        tot += l;
        c[0] += l * (pts[s][0] + pts[s + 1][0]) / 2.0;
        c[1] += l * (pts[s][1] + pts[s + 1][1]) / 2.0;
    }
    if tot < 1e-12 {
        let n = segs.len() as f64;
        let m = [segs.iter().map(|&s| pts[s][0]).sum::<f64>() / n, segs.iter().map(|&s| pts[s][1]).sum::<f64>() / n];
        return (m, [1.0, 0.0], 0.0);
    }
    c = [c[0] / tot, c[1] / tot];
    let (mut a, mut b, mut cc) = (0.0, 0.0, 0.0);
    for &s in segs {
        let l = norm(sub(pts[s + 1], pts[s]));
        let m = sub([(pts[s][0] + pts[s + 1][0]) / 2.0, (pts[s][1] + pts[s + 1][1]) / 2.0], c);
        let d = sub(pts[s + 1], pts[s]);
        a += l * (m[0] * m[0] + d[0] * d[0] / 12.0);
        b += l * (m[0] * m[1] + d[0] * d[1] / 12.0);
        cc += l * (m[1] * m[1] + d[1] * d[1] / 12.0);
    }
    // principal eigenvector of [[a, b], [b, cc]]
    let l1 = 0.5 * (a + cc) + (0.25 * (a - cc) * (a - cc) + b * b).sqrt();
    let v = if b.abs() > 1e-300 { [l1 - cc, b] } else if a >= cc { [1.0, 0.0] } else { [0.0, 1.0] };
    let n = norm(v);
    (c, [v[0] / n, v[1] / n], tot)
}

/// Group the segments of polyline `pts` into straight sections (segment index lists, in order):
/// greedy by direction, then merge parallel neighbours (< theta_merge) and absorb sections shorter
/// than lth into the neighbour with the closest direction. Closed polylines are cyclic.
fn cluster_polyline(pts: &[P2], closed: bool, p: &StraightenParams) -> Vec<Vec<usize>> {
    let n = pts.len().saturating_sub(1);
    if n < 1 {
        return Vec::new();
    }
    let pi = std::f64::consts::PI;
    let ang: Vec<f64> = (0..n).map(|s| { let d = sub(pts[s + 1], pts[s]); d[1].atan2(d[0]).rem_euclid(pi) }).collect();
    let ln: Vec<f64> = (0..n).map(|s| norm(sub(pts[s + 1], pts[s]))).collect();
    let direction = |cl: &[usize]| {
        let (mut re, mut im, mut len) = (0.0, 0.0, 0.0);
        for &s in cl {
            re += ln[s] * (2.0 * ang[s]).cos();
            im += ln[s] * (2.0 * ang[s]).sin();
            len += ln[s];
        }
        ((im.atan2(re) / 2.0).rem_euclid(pi), len)
    };
    let mut clusters: Vec<Vec<usize>> = vec![vec![0]];
    for s in 1..n {
        let last = clusters.last_mut().unwrap();
        if angdiff(ang[s], direction(last).0) < p.theta_normal || ln[s] < 1e-12 {
            last.push(s);
        } else {
            clusters.push(vec![s]);
        }
    }
    while clusters.len() > 1 {
        let info: Vec<(f64, f64)> = clusters.iter().map(|c| direction(c)).collect();
        let m = clusters.len();
        let adj: Vec<(usize, usize)> = (0..if closed && m > 2 { m } else { m - 1 }).map(|i| (i, (i + 1) % m)).collect();
        let (i, j) = if let Some(&(i, j)) = adj.iter().find(|&&(i, j)| angdiff(info[i].0, info[j].0) < p.theta_merge) {
            (i, j)
        } else {
            let Some(i) = (0..m).filter(|&k| info[k].1 < p.lth).min_by(|&a, &b| info[a].1.partial_cmp(&info[b].1).unwrap()) else { break };
            let nb: Vec<usize> = adj.iter().filter_map(|&(a, b)| if a == i { Some(b) } else if b == i { Some(a) } else { None }).collect();
            let Some(j) = nb.into_iter().min_by(|&a, &b| angdiff(info[i].0, info[a].0).partial_cmp(&angdiff(info[i].0, info[b].0)).unwrap()) else { break };
            (i, j)
        };
        let (a, b) = if j == (i + 1) % m { (i, j) } else { (j, i) }; // a directly before b
        let tail = clusters[b].clone();
        clusters[a].extend(tail);
        clusters.remove(b);
    }
    clusters
}

/// argmin_x sum_k w_k dist(x, line_k)^2 + reg |x - x0|^2, lines = (point, unit direction, weight).
fn ls_point(lines: &[(P2, P2, f64)], x0: P2, reg: f64) -> P2 {
    let (mut a, mut b, mut c) = (reg, 0.0, reg);
    let mut r = [reg * x0[0], reg * x0[1]];
    for &(pt, d, w) in lines {
        // projector onto the line normal: I - d d^T
        let (n00, n01, n11) = (1.0 - d[0] * d[0], -d[0] * d[1], 1.0 - d[1] * d[1]);
        a += w * n00;
        b += w * n01;
        c += w * n11;
        r[0] += w * (n00 * pt[0] + n01 * pt[1]);
        r[1] += w * (n01 * pt[0] + n11 * pt[1]);
    }
    solve2(a, b, c, r)
}

/// A straight section of a boundary: its segments (indices into the boundary's points), its line
/// (point c, unit direction d), weight w, fitted length, and its chain (if linked to others).
#[derive(Clone, Debug)]
struct Section {
    segs: Vec<usize>,
    c: P2,
    d: P2,
    w: f64,
    len: f64,
    group: Option<usize>,
}

#[inline]
fn dir_angle(d: P2) -> f64 {
    d[1].atan2(d[0])
}

/// `d` or `-d`, whichever points along `like`.
#[inline]
fn oriented(d: P2, like: P2) -> P2 {
    if dot(d, like) >= 0.0 { d } else { [-d[0], -d[1]] }
}

/// Length-weighted centre of the given sections.
fn weighted_centre(sections: &[Vec<Section>], xs: &[(usize, usize)]) -> P2 {
    let (mut lw, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for &(e, s) in xs {
        let sc = &sections[e][s];
        let l = sc.len.max(1e-12);
        lw += l;
        cx += l * sc.c[0];
        cy += l * sc.c[1];
    }
    [cx / lw, cy / lw]
}

/// The plan's orthogonal frame: the length-weighted dominant direction of the ring's edges modulo
/// 90 degrees (angles averaged as 4 theta), and that + 90 degrees.
pub fn frame_dirs(ring: &[P2]) -> [f64; 2] {
    let (mut s, mut c) = (0.0, 0.0);
    for i in 0..ring.len() {
        let e = sub(ring[(i + 1) % ring.len()], ring[i]);
        let (l, a) = (norm(e), dir_angle(e));
        s += l * (4.0 * a).sin();
        c += l * (4.0 * a).cos();
    }
    let a0 = (s.atan2(c) / 4.0).rem_euclid(std::f64::consts::FRAC_PI_2);
    [a0, a0 + std::f64::consts::FRAC_PI_2]
}

/// Chains: at every junction, the end sections of interior open boundaries that continue each
/// other (directions within `theta`, lines within `tol` of each other) are paired, closest angle
/// first, each end at most once per junction. Linked sections get one line: the length-weighted mean
/// direction (as 2 theta) through their length-weighted centre; `group` marks the chain.
fn link_chains(edges: &[PartitionEdge], sections: &mut [Vec<Section>], outside: usize, theta: f64, tol: f64) {
    let mut base = Vec::with_capacity(sections.len());
    let mut total = 0;
    for secs in sections.iter() {
        base.push(total);
        total += secs.len();
    }
    let mut at: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (ei, (e, secs)) in edges.iter().zip(sections.iter()).enumerate() {
        let (first, last) = (e.verts[0], *e.verts.last().unwrap());
        if first == last || secs.is_empty() || e.faces.contains(&outside) {
            continue;
        }
        at.entry(first).or_default().push((ei, 0));
        at.entry(last).or_default().push((ei, secs.len() - 1));
    }
    let mut uf = UnionFind::new(total);
    for xs in at.values() {
        let mut cand: Vec<(f64, usize, usize)> = Vec::new();
        for i in 0..xs.len() {
            for j in i + 1..xs.len() {
                let (a, b) = (&sections[xs[i].0][xs[i].1], &sections[xs[j].0][xs[j].1]);
                let da = angdiff(dir_angle(a.d), dir_angle(b.d));
                if da >= theta {
                    continue;
                }
                if dot(sub(b.c, a.c), [-a.d[1], a.d[0]]).abs() < tol {
                    cand.push((da, i, j));
                }
            }
        }
        cand.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        let mut used = vec![false; xs.len()];
        for &(_, i, j) in &cand {
            if used[i] || used[j] {
                continue;
            }
            used[i] = true;
            used[j] = true;
            uf.join(base[xs[i].0] + xs[i].1, base[xs[j].0] + xs[j].1);
        }
    }
    let mut groups: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (ei, secs) in sections.iter().enumerate() {
        for si in 0..secs.len() {
            groups.entry(uf.find(base[ei] + si)).or_default().push((ei, si));
        }
    }
    for (root, xs) in groups {
        if xs.len() < 2 {
            continue;
        }
        let (mut s2, mut c2) = (0.0, 0.0);
        for &(e, s) in &xs {
            let sc = &sections[e][s];
            let (l, a) = (sc.len.max(1e-12), dir_angle(sc.d));
            s2 += l * (2.0 * a).sin();
            c2 += l * (2.0 * a).cos();
        }
        let a2 = s2.atan2(c2) / 2.0;
        let d = [a2.cos(), a2.sin()];
        let c = weighted_centre(sections, &xs);
        for &(e, s) in &xs {
            let sc = &mut sections[e][s];
            sc.d = oriented(d, sc.d);
            sc.c = c;
            sc.group = Some(root);
        }
    }
}

/// Every interior line (a chain, or a single section) within `theta90` of the frame `fd` takes the
/// frame direction through its length-weighted centre; with `ext` > 0 it then moves onto the
/// parallel line through the nearest domain vertex if that is within `ext`.
fn snap_to_frame(
    edges: &[PartitionEdge],
    sections: &mut [Vec<Section>],
    outside: usize,
    dom: &[P2],
    fd: [f64; 2],
    theta90: f64,
    ext: f64,
) {
    let fv = [[fd[0].cos(), fd[0].sin()], [fd[1].cos(), fd[1].sin()]];
    let mut units: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut chains: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (ei, (e, secs)) in edges.iter().zip(sections.iter()).enumerate() {
        if e.faces.contains(&outside) {
            continue;
        }
        for (si, sc) in secs.iter().enumerate() {
            match sc.group {
                Some(g) => chains.entry(g).or_default().push((ei, si)),
                None => units.push(vec![(ei, si)]),
            }
        }
    }
    units.extend(chains.into_values());
    for xs in units {
        let a = dir_angle(sections[xs[0].0][xs[0].1].d).rem_euclid(std::f64::consts::PI);
        let k = if angdiff(a, fd[1]) < angdiff(a, fd[0]) { 1 } else { 0 };
        if angdiff(a, fd[k]) > theta90 {
            continue;
        }
        let mut c = weighted_centre(sections, &xs);
        if ext > 0.0 {
            let n = [-fv[k][1], fv[k][0]];
            let o = dot(c, n);
            let mut best = (f64::INFINITY, 0.0);
            for &q in dom {
                let off = dot(q, n);
                if (off - o).abs() < best.0 {
                    best = ((off - o).abs(), off - o);
                }
            }
            if best.0 < ext {
                c = [c[0] + best.1 * n[0], c[1] + best.1 * n[1]];
            }
        }
        for &(e, s) in &xs {
            let sc = &mut sections[e][s];
            sc.d = oriented(fv[k], sc.d);
            sc.c = c;
        }
    }
}

/// On interior open boundaries, removes sections shorter than `collapse` that are off the frame
/// (by 0.5 degrees or more) and not part of a chain: one between two sections at least 20 degrees
/// apart joins the previous section (the corner goes to where the neighbours meet), one at a
/// boundary end joins its neighbour (whose line then reaches the junction). A short section
/// between near-parallel ones (a step) stays.
fn collapse_sections(edges: &[PartitionEdge], sections: &mut [Vec<Section>], outside: usize, fd: [f64; 2], collapse: f64) {
    let aligned = |d: P2| fd.iter().map(|&f| angdiff(dir_angle(d), f)).fold(f64::INFINITY, f64::min) < 0.5f64.to_radians();
    for (e, secs) in edges.iter().zip(sections.iter_mut()) {
        if e.faces.contains(&outside) || e.verts[0] == *e.verts.last().unwrap() {
            continue;
        }
        while secs.len() > 1 {
            let n = secs.len();
            let hit = (0..n).find(|&si| {
                let sc = &secs[si];
                if sc.len >= collapse || aligned(sc.d) || sc.group.is_some() {
                    return false;
                }
                si == 0 || si == n - 1 || angdiff(dir_angle(secs[si - 1].d), dir_angle(secs[si + 1].d)) >= 20f64.to_radians()
            });
            let Some(si) = hit else { break };
            let sc = secs.remove(si);
            if si == 0 {
                let mut s = sc.segs;
                s.append(&mut secs[0].segs);
                secs[0].segs = s;
            } else {
                // middle: joins the previous section; last: the previous section becomes the last
                secs[si - 1].segs.extend(sc.segs);
            }
        }
    }
}

impl Partition {
    /// Straighten every shared boundary into straight sections, keeping the partition conforming.
    ///
    /// Each boundary is split into straight sections (`cluster_polyline`), each section gets a
    /// total-least-squares line, and vertices are placed on these lines:
    /// - a corner inside a boundary goes to the intersection of its two sections' lines
    /// - a junction / boundary end (a vertex shared by several boundaries) goes to the least-squares
    ///   point of the end sections of ALL boundaries meeting there, so a T-junction lands on wall x cut
    ///   and every face using the junction sees the same moved corner
    ///
    /// Both use `ls_point` with a small pull to the original position (only matters for
    /// near-parallel lines); moves are clamped to max_move. Other vertices are dropped, so each
    /// section becomes one segment. `domain`: optional outer polygon; wall sections lying along one of
    /// its edges take that edge's exact line (weight wall_weight), so walls stay on the outline.
    pub fn straighten(&self, domain: Option<&[P2]>, p: &StraightenParams) -> Self {
        let mut verts = self.vertices.clone();
        let dom_lines: Vec<(P2, P2, f64)> = domain
            .map(|q| {
                (0..q.len())
                    .filter_map(|i| {
                        let (a, b) = (q[i], q[(i + 1) % q.len()]);
                        let l = norm(sub(b, a));
                        (l > 1e-12).then(|| (a, [(b[0] - a[0]) / l, (b[1] - a[1]) / l], l))
                    })
                    .collect()
            })
            .unwrap_or_default();
        let snap = |pts: &[P2], segs: &[usize], d: P2| -> Option<(P2, P2)> {
            let ps: Vec<P2> = segs.iter().map(|&s| pts[s]).chain(segs.iter().map(|&s| pts[s + 1])).collect();
            let mut best = None;
            let mut bd = p.snap_tol;
            for &(a, u, l) in &dom_lines {
                if angdiff(d[1].atan2(d[0]), u[1].atan2(u[0])) > p.theta_normal {
                    continue;
                }
                let t: Vec<f64> = ps.iter().map(|&q| dot(sub(q, a), u)).collect();
                if t.iter().cloned().fold(f64::NEG_INFINITY, f64::max) < -p.snap_tol || t.iter().cloned().fold(f64::INFINITY, f64::min) > l + p.snap_tol {
                    continue;
                }
                let nrm = [-u[1], u[0]];
                let dist = ps.iter().map(|&q| dot(sub(q, a), nrm).abs()).sum::<f64>() / ps.len() as f64;
                if dist < bd {
                    best = Some((a, u));
                    bd = dist;
                }
            }
            best
        };
        // 1. sections and their lines per boundary
        let mut sections: Vec<Vec<Section>> = self
            .edges
            .iter()
            .map(|e| {
                let pts: Vec<P2> = e.verts.iter().map(|&v| self.vertices[v]).collect();
                let closed = e.verts[0] == *e.verts.last().unwrap();
                let wall = e.faces.contains(&self.outside);
                cluster_polyline(&pts, closed, p)
                    .into_iter()
                    .map(|cl| {
                        let (mut c, mut d, l) = fit_line(&pts, &cl);
                        let mut w = (l / p.lth).min(1.0);
                        if let Some((a, u)) = if wall { snap(&pts, &cl, d) } else { None } {
                            (c, d, w) = (a, u, p.wall_weight);
                        }
                        Section { segs: cl, c, d, w, len: l, group: None }
                    })
                    .collect()
            })
            .collect();
        // 1b. chains through junctions, the 90-degree frame, short off-frame sections (all off by default)
        if p.chain_theta > 0.0 && p.chain_tol > 0.0 {
            link_chains(&self.edges, &mut sections, self.outside, p.chain_theta, p.chain_tol);
        }
        if let Some(dom) = domain.filter(|d| d.len() >= 3) {
            let fd = frame_dirs(dom);
            if p.theta90 > 0.0 {
                snap_to_frame(&self.edges, &mut sections, self.outside, dom, fd, p.theta90, p.ext);
            }
            if p.collapse > 0.0 {
                collapse_sections(&self.edges, &mut sections, self.outside, fd, p.collapse);
            }
        }
        let place = |lines: &[(P2, P2, f64)], x0: P2| {
            let x = ls_point(lines, x0, p.reg);
            let d = sub(x, x0);
            let nd = norm(d);
            if nd > p.max_move { [x0[0] + d[0] / nd * p.max_move, x0[1] + d[1] / nd * p.max_move] } else { x }
        };
        // 2. junctions / boundary ends: all incident end sections; a chain passing through the
        //    junction (two of its sections end here) weighs through_weight
        let mut node_lines: BTreeMap<usize, Vec<(P2, P2, f64, Option<usize>)>> = BTreeMap::new();
        for (e, secs) in self.edges.iter().zip(&sections) {
            let (first, last) = (e.verts[0], *e.verts.last().unwrap());
            if first == last || secs.is_empty() {
                continue;
            }
            let (s0, s1) = (&secs[0], secs.last().unwrap());
            node_lines.entry(first).or_default().push((s0.c, s0.d, s0.w, s0.group));
            node_lines.entry(last).or_default().push((s1.c, s1.d, s1.w, s1.group));
        }
        for (&v, ls) in &node_lines {
            let lines: Vec<(P2, P2, f64)> = ls
                .iter()
                .map(|&(c, d, w, g)| {
                    let through = g.is_some_and(|g| ls.iter().filter(|x| x.3 == Some(g)).count() >= 2);
                    (c, d, if through { w * p.through_weight } else { w })
                })
                .collect();
            verts[v] = place(&lines, self.vertices[v]);
        }
        // 3. corners inside boundaries -> new vertices (each belongs to exactly one boundary)
        let mut edges = Vec::with_capacity(self.edges.len());
        for (e, secs) in self.edges.iter().zip(&sections) {
            let ids = &e.verts;
            let closed = ids[0] == *ids.last().unwrap();
            let n = ids.len() - 1;
            if closed && secs.len() < 3 {
                edges.push(e.clone());
                continue;
            }
            let ncorner = if closed { secs.len() } else { secs.len() - 1 };
            let mut corners = Vec::with_capacity(ncorner);
            for kk in 0..ncorner {
                let (a, b) = (&secs[kk], &secs[(kk + 1) % secs.len()]);
                let vi = ids[(a.segs.last().unwrap() + 1) % n];
                let x = place(&[(a.c, a.d, a.w.max(1e-3)), (b.c, b.d, b.w.max(1e-3))], self.vertices[vi]);
                corners.push(verts.len());
                verts.push(x);
            }
            let new = if closed {
                let mut c = corners.clone();
                c.push(corners[0]);
                c
            } else {
                std::iter::once(ids[0]).chain(corners).chain(std::iter::once(ids[n])).collect()
            };
            edges.push(PartitionEdge { verts: new, faces: e.faces });
        }
        let out = Self::new(verts, edges, self.outside, self.merged.clone());
        match domain {
            Some(d) if p.exact_walls => out.with_exact_walls(d, 1e-3),
            _ => out,
        }
    }

    /// Make the outer boundary exactly `domain` (a closed ring): every vertex where a wall boundary
    /// (against OUTSIDE) ends -- a junction, shared with the internal boundaries meeting there -- is
    /// projected onto the domain outline (onto an outline vertex if within `snap`), and every wall
    /// boundary is replaced by the outline path between its two ends (the direction that contains
    /// the boundary's midpoint). A closed wall boundary (a face covering the whole domain) becomes the
    /// full ring. Internal boundaries keep their vertices; their ends move with the shared junctions.
    pub fn with_exact_walls(&self, domain: &[P2], snap: f64) -> Self {
        let n = domain.len();
        if n < 3 {
            return self.clone();
        }
        let mut cum = vec![0.0; n + 1];
        for i in 0..n {
            cum[i + 1] = cum[i] + norm(sub(domain[(i + 1) % n], domain[i]));
        }
        let perim = cum[n];
        if perim <= 0.0 {
            return self.clone();
        }
        // closest outline point: (perimeter parameter, point)
        let project = |q: P2| -> (f64, P2) {
            let mut best = (f64::INFINITY, 0.0, q);
            for i in 0..n {
                let (a, b) = (domain[i], domain[(i + 1) % n]);
                let ab = sub(b, a);
                let l2 = dot(ab, ab);
                let t = if l2 > 0.0 { (dot(sub(q, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                let x = [a[0] + t * ab[0], a[1] + t * ab[1]];
                let d = norm(sub(q, x));
                if d < best.0 {
                    best = (d, cum[i] + t * (cum[i + 1] - cum[i]), x);
                }
            }
            let (_, mut s, mut x) = best;
            for (i, &v) in domain.iter().enumerate() {
                if norm(sub(v, x)) < snap {
                    (s, x) = (cum[i], v);
                    break;
                }
            }
            (s, x)
        };
        // outline vertices strictly between s0 and s1 walking forward (increasing s) or backward
        let path = |s0: f64, s1: f64, forward: bool| -> Vec<P2> {
            let d = |s: f64| if forward { (s - s0).rem_euclid(perim) } else { (s0 - s).rem_euclid(perim) };
            let total = d(s1);
            let mut pts: Vec<(f64, P2)> = (0..n).map(|i| (d(cum[i]), domain[i])).filter(|&(t, _)| t > 1e-12 && t < total - 1e-12).collect();
            pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            pts.into_iter().map(|(_, p)| p).collect()
        };
        let mut verts = self.vertices.clone();
        let mut param: HashMap<usize, f64> = HashMap::new();
        for e in &self.edges {
            let (a, b) = (e.verts[0], *e.verts.last().unwrap());
            if e.faces.contains(&self.outside) && a != b {
                for v in [a, b] {
                    param.entry(v).or_insert_with(|| {
                        let (s, x) = project(self.vertices[v]);
                        verts[v] = x;
                        s
                    });
                }
            }
        }
        let mut edges = Vec::with_capacity(self.edges.len());
        for e in &self.edges {
            if !e.faces.contains(&self.outside) {
                edges.push(e.clone());
                continue;
            }
            let (a, b) = (e.verts[0], *e.verts.last().unwrap());
            let mut ids = Vec::new();
            if a == b {
                // the whole outline
                let start = verts.len();
                verts.extend_from_slice(domain);
                ids.extend(start..start + n);
                ids.push(start);
            } else {
                // midpoint of the old boundary decides the direction
                let pts: Vec<P2> = e.verts.iter().map(|&v| self.vertices[v]).collect();
                let len: f64 = pts.windows(2).map(|w| norm(sub(w[1], w[0]))).sum();
                let (mut acc, mut mid) = (0.0, pts[0]);
                for w in pts.windows(2) {
                    let l = norm(sub(w[1], w[0]));
                    if acc + l >= len / 2.0 && l > 0.0 {
                        let t = (len / 2.0 - acc) / l;
                        mid = [w[0][0] + t * (w[1][0] - w[0][0]), w[0][1] + t * (w[1][1] - w[0][1])];
                        break;
                    }
                    acc += l;
                }
                let (s0, s1, sm) = (param[&a], param[&b], project(mid).0);
                let forward = (sm - s0).rem_euclid(perim) <= (s1 - s0).rem_euclid(perim);
                ids.push(a);
                for x in path(s0, s1, forward) {
                    ids.push(verts.len());
                    verts.push(x);
                }
                ids.push(b);
            }
            ids.dedup();
            if ids.len() >= 2 {
                edges.push(PartitionEdge { verts: ids, faces: e.faces });
            }
        }
        Self::new(verts, edges, self.outside, self.merged.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rect_sdf(r: usize, x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<f64> {
        (0..r * r)
            .map(|q| {
                let (x, y) = ((q % r) as f64 / (r - 1) as f64, (q / r) as f64 / (r - 1) as f64);
                let dx = (x0 - x).max(x - x1);
                let dy = (y0 - y).max(y - y1);
                let outside = [dx.max(0.0), dy.max(0.0)];
                2.0 * (norm(outside) + dx.max(dy).min(0.0))
            })
            .collect()
    }

    #[test]
    fn exact_walls_restore_a_small_notch() {
        // an L-ish room with a 1-pixel notch that simplification removes; exact walls bring it back
        let r = 64;
        let room: Vec<P2> = vec![[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.5, 0.9], [0.5, 0.885], [0.45, 0.885], [0.45, 0.9], [0.1, 0.9]];
        let poly_sdf = |q: usize| {
            let p = [(q % r) as f64 / (r - 1) as f64, (q / r) as f64 / (r - 1) as f64];
            let mut d = f64::INFINITY;
            let mut inside = false;
            for i in 0..room.len() {
                let (a, b) = (room[i], room[(i + 1) % room.len()]);
                let ab = sub(b, a);
                let t = (dot(sub(p, a), ab) / dot(ab, ab)).clamp(0.0, 1.0);
                d = d.min(norm(sub(p, [a[0] + t * ab[0], a[1] + t * ab[1]])));
                if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
                    inside = !inside;
                }
            }
            if inside { -2.0 * d } else { 2.0 * d }
        };
        let dom: Vec<f64> = (0..r * r).map(poly_sdf).collect();
        let mut sdfs = rect_sdf(r, 0.1, 0.1, 0.55, 0.9);
        sdfs.extend(rect_sdf(r, 0.45, 0.1, 0.9, 0.9));
        let part = Partition::from_sdfs(&sdfs, 2, r, Some(&dom), &PartitionParams::default());
        let p = StraightenParams { exact_walls: true, ..StraightenParams::default() };
        let st = part.straighten(Some(&room), &p);
        let outline = st.domain_polygon().unwrap();
        assert!((signed_area(&outline) - signed_area(&room)).abs() < 1e-12, "outline area equals the room");
        for q in &room {
            assert!(outline.iter().any(|v| norm(sub(*v, *q)) < 1e-12), "room vertex {q:?} kept");
        }
        let total: f64 = st.polygons().iter().map(|(_, p)| signed_area(p)).sum();
        assert!((total - signed_area(&room)).abs() < 1e-9, "faces tile the room: {total}");
    }

    #[test]
    fn two_rectangles_share_one_straight_boundary() {
        let r = 64;
        let mut sdfs = rect_sdf(r, 0.1, 0.2, 0.55, 0.8);
        sdfs.extend(rect_sdf(r, 0.45, 0.2, 0.9, 0.8)); // overlaps the first in x 0.45..0.55
        let part = Partition::from_sdfs(&sdfs, 2, r, None, &PartitionParams::default());
        assert!(part.failed.is_empty());
        assert_eq!(part.loops.len(), 2);
        let st = part.straighten(None, &StraightenParams::default());
        let shared: Vec<_> = st.edges.iter().filter(|e| e.faces == [0, 1]).collect();
        assert_eq!(shared.len(), 1);
        // inside the overlap the cut is the middle x = 0.5, bending into the corners where both
        // rectangles are equally deep (near the top / bottom walls)
        let xs: Vec<f64> = shared[0].verts.iter().map(|&v| st.vertices[v][0]).collect();
        assert!(xs.iter().all(|x| (x - 0.5).abs() < 0.06), "cut inside the overlap: {xs:?}");
        assert!(shared[0].verts.len() <= 4, "straightened to at most 3 segments");
        for e in &st.edges {
            for w in e.verts.windows(2) {
                assert_ne!(w[0], w[1]);
            }
        }
        let total: f64 = st.polygons().iter().map(|(_, p)| signed_area(p)).sum();
        assert!((total - 0.8 * 0.6).abs() < 0.01, "faces tile the union: {total}");
    }

    const SQUARE: [P2; 4] = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];

    fn hand_partition(vertices: &[P2], edges: &[(&[usize], usize, usize)], outside: usize) -> Partition {
        let edges = edges.iter().map(|&(v, a, b)| PartitionEdge { verts: v.to_vec(), faces: [a, b] }).collect();
        let part = Partition::new(vertices.to_vec(), edges, outside, BTreeMap::new());
        assert!(part.failed.is_empty());
        part
    }

    /// The unit square split by one interior wall from (xb, 0) to (xt, 1).
    fn split_square(xb: f64, xt: f64) -> Partition {
        let v = [[0.0, 0.0], [xb, 0.0], [1.0, 0.0], [1.0, 1.0], [xt, 1.0], [0.0, 1.0]];
        hand_partition(&v, &[(&[4, 5, 0, 1], 0, 2), (&[1, 2, 3, 4], 1, 2), (&[1, 4], 0, 1)], 2)
    }

    fn method() -> StraightenParams {
        StraightenParams {
            max_move: 0.1,
            chain_tol: 0.004,
            through_weight: 20.0,
            theta90: 12f64.to_radians(),
            ext: 0.004,
            collapse: 0.02,
            ..StraightenParams::default()
        }
        .with_kink_angle(25f64.to_radians())
    }

    #[test]
    fn frame_dirs_of_a_rotated_rectangle() {
        let a = 0.3f64;
        let (c, s) = (a.cos(), a.sin());
        let ring: Vec<P2> = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]].iter().map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1]]).collect();
        let fd = frame_dirs(&ring);
        assert!((fd[0] - a).abs() < 1e-12 && (fd[1] - a - std::f64::consts::FRAC_PI_2).abs() < 1e-12, "{fd:?}");
    }

    #[test]
    fn new_options_off_change_nothing() {
        let part = split_square(0.45, 0.55);
        let p = StraightenParams { max_move: 0.1, ..StraightenParams::default() };
        let a = part.straighten(Some(&SQUARE), &p);
        let b = part.straighten(Some(&SQUARE), &StraightenParams { chain_tol: 0.004, ext: 0.004, through_weight: 20.0, ..p.clone() });
        assert_eq!(a.vertices, b.vertices, "chain_tol / ext / through_weight alone do nothing");
        assert_eq!(a.edges, b.edges);
    }

    #[test]
    fn near_frame_wall_snaps_and_slanted_wall_stays() {
        let wall_x = |st: &Partition| {
            let e = st.edges.iter().find(|e| e.faces == [0, 1]).unwrap();
            (st.vertices[e.verts[0]][0], st.vertices[*e.verts.last().unwrap()][0])
        };
        // 5.7 degrees off vertical: snapped onto the frame through its centre (x = 0.5)
        let (b, t) = wall_x(&split_square(0.45, 0.55).straighten(Some(&SQUARE), &method()));
        assert!((b - 0.5).abs() < 1e-3 && (t - 0.5).abs() < 1e-3, "vertical at x = 0.5: {b} {t}");
        // the same wall without theta90 stays slanted
        let p = StraightenParams { theta90: 0.0, ..method() };
        let (b, t) = wall_x(&split_square(0.45, 0.55).straighten(Some(&SQUARE), &p));
        assert!(t - b > 0.09, "theta90 = 0 keeps the slant: {b} {t}");
        // 31 degrees off vertical (a deliberate slant): kept
        let (b, t) = wall_x(&split_square(0.35, 0.95).straighten(Some(&SQUARE), &StraightenParams { max_move: 0.02, ..method() }));
        assert!(t - b > 0.55, "slanted wall kept: {b} {t}");
    }

    #[test]
    fn ext_moves_a_snapped_wall_onto_an_outline_vertex_line() {
        // an L-shaped outline with a vertex at x = 0.6; the interior wall sits at x = 0.597
        let dom: [P2; 6] = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.6], [0.6, 0.6], [0.6, 1.0], [0.0, 1.0]];
        let v = [[0.0, 0.0], [0.597, 0.0], [1.0, 0.0], [1.0, 0.6], [0.6, 0.6], [0.6, 1.0], [0.597, 1.0], [0.0, 1.0]];
        let part = hand_partition(&v, &[(&[6, 7, 0, 1], 0, 2), (&[1, 2, 3, 4, 5, 6], 1, 2), (&[1, 6], 0, 1)], 2);
        let st = part.straighten(Some(&dom), &method());
        let e = st.edges.iter().find(|e| e.faces == [0, 1]).unwrap();
        for &v in &e.verts {
            assert!((st.vertices[v][0] - 0.6).abs() < 1e-3, "on the outline vertex line: {:?}", st.vertices[v]);
        }
    }

    #[test]
    fn chain_keeps_a_wall_straight_through_a_junction() {
        // a near-horizontal wall split by the junction of a stem; its halves differ by 0.17 degrees
        // (lines 0.75 mm apart at the other half's centre, within chain_tol)
        let v = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.4995], [1.0, 1.0], [0.5, 1.0], [0.0, 1.0], [0.0, 0.5], [0.5, 0.499]];
        let part = hand_partition(
            &v,
            &[(&[6, 0, 1, 2], 0, 3), (&[2, 3, 4], 2, 3), (&[4, 5, 6], 1, 3), (&[6, 7], 0, 1), (&[7, 2], 0, 2), (&[7, 4], 1, 2)],
            3,
        );
        // distance of the junction from the line through the wall's two ends
        let off = |st: &Partition| {
            let (l, j, r) = (st.vertices[6], st.vertices[7], st.vertices[2]);
            let d = sub(r, l);
            (d[0] * (j[1] - l[1]) - d[1] * (j[0] - l[0])).abs() / norm(d)
        };
        let p = StraightenParams { theta90: 0.0, collapse: 0.0, ..method() };
        let o = off(&part.straighten(Some(&SQUARE), &p));
        assert!(o < 1e-4, "one straight wall through the junction: {o}");
        let o = off(&part.straighten(Some(&SQUARE), &StraightenParams { chain_tol: 0.0, ..p }));
        assert!(o > 5e-4, "without chains the junction keeps its kink: {o}");
    }

    #[test]
    fn collapse_squares_a_cut_corner_but_keeps_a_step() {
        // vertical, a 1.1 cm-ish 45-degree piece, then horizontal: the piece goes, one right-angle corner
        let v = [[0.0, 0.0], [0.5, 0.0], [1.0, 0.0], [1.0, 0.608], [1.0, 1.0], [0.0, 1.0], [0.5, 0.6], [0.508, 0.608]];
        let part = hand_partition(&v, &[(&[1, 2, 3], 1, 2), (&[3, 4, 5, 0, 1], 0, 2), (&[1, 6, 7, 3], 0, 1)], 2);
        let inner = |st: &Partition| st.edges.iter().find(|e| e.faces == [0, 1]).unwrap().verts.iter().map(|&v| st.vertices[v]).collect::<Vec<_>>();
        let pts = inner(&part.straighten(Some(&SQUARE), &method()));
        assert_eq!(pts.len(), 3, "two sections: {pts:?}");
        assert!(norm(sub(pts[1], [0.5, 0.608])) < 1e-3, "square corner: {pts:?}");
        assert_eq!(inner(&part.straighten(Some(&SQUARE), &StraightenParams { collapse: 0.0, ..method() })).len(), 4);
        // the same piece between two parallel verticals is a step: it stays
        let v = [[0.0, 0.0], [0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.508, 1.0], [0.0, 1.0], [0.5, 0.6], [0.508, 0.608]];
        let part = hand_partition(&v, &[(&[1, 2, 3, 4], 1, 2), (&[4, 5, 0, 1], 0, 2), (&[1, 6, 7, 4], 0, 1)], 2);
        assert_eq!(inner(&part.straighten(Some(&SQUARE), &method())).len(), 4, "step kept");
    }
}
