//! Boundary extraction from multi-channel label masks (the pixel tracer).
//!
//! Every pixel carries the set of channels (labels) present at it (a 256-bit mask). Pixels with
//! exactly two channels lie on the boundary between those two labels and are traced into
//! polylines; pixels with more than two channels are junctions (polyline endpoints). Each
//! polyline is tagged with its two labels, so every boundary belongs to exactly two regions.
//! Used directly by `partition` (labels from SDFs) and, through the Python binding
//! `extract_boundaries`, on PyTorch (B, N, H, W) uint8 masks.

use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

use super::douglas_peucker::douglas_peucker;

const NONE: i32 = -1;

/// 256-bit channel mask: channel n = bits[n / 64] bit (n % 64). The complete identity of a pixel.
#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq, Default)]
pub struct Mask256 {
    pub bits: [u64; 4],
}

impl Mask256 {
    #[inline]
    pub fn set(&mut self, channel: usize) {
        self.bits[channel >> 6] |= 1u64 << (channel & 63);
    }

    #[inline]
    pub fn popcount(self) -> u32 {
        self.bits.iter().map(|w| w.count_ones()).sum()
    }

    #[inline]
    fn intersection(self, o: Self) -> Self {
        Self { bits: std::array::from_fn(|i| self.bits[i] & o.bits[i]) }
    }

    /// Set channels in increasing order.
    pub fn channels(self) -> impl Iterator<Item = usize> {
        (0..4).flat_map(move |wi| {
            let mut word = self.bits[wi];
            std::iter::from_fn(move || {
                (word != 0).then(|| {
                    let bit = word.trailing_zeros() as usize;
                    word &= word - 1;
                    wi * 64 + bit
                })
            })
        })
    }

    /// First and last set channel (the two channels when popcount() == 2).
    #[inline]
    pub fn pair(self) -> [usize; 2] {
        let mut it = self.channels();
        let first = it.next().unwrap_or(0);
        [first, it.last().unwrap_or(0)]
    }
}

/// One traced boundary: (row, col) points and the channels shared along it.
pub struct TracedEdge {
    pub points: Vec<[i32; 2]>,
    pub adjacency: Mask256,
}

/// 4-neighbours in the order up, down, left, right.
#[inline]
fn for_each_neighbor<F: FnMut(usize)>(index: usize, h: usize, w: usize, mut f: F) {
    let (row, col) = (index / w, index % w);
    if row > 0 {
        f(index - w);
    }
    if row + 1 < h {
        f(index + w);
    }
    if col > 0 {
        f(index - 1);
    }
    if col + 1 < w {
        f(index + 1);
    }
}

/// Order the pixels of one boundary group into chains: start at an endpoint (a pixel with one
/// unvisited neighbour in the group) if there is one, walk to the first unvisited neighbour.
fn trace_group(pixels: &[usize], key: Mask256, h: usize, w: usize, keys: &[Mask256]) -> Vec<Vec<usize>> {
    let member: HashSet<usize> = pixels.iter().copied().collect();
    let mut visited = HashSet::<usize>::with_capacity(pixels.len());
    let free = |q: usize, visited: &HashSet<usize>| member.contains(&q) && !visited.contains(&q) && keys[q] == key;
    let mut traces = Vec::new();
    while visited.len() < pixels.len() {
        let start = pixels
            .iter()
            .copied()
            .find(|&p| {
                if visited.contains(&p) {
                    return false;
                }
                let mut count = 0;
                for_each_neighbor(p, h, w, |q| {
                    if count != 2 && free(q, &visited) {
                        count += 1;
                    }
                });
                count == 1
            })
            .unwrap_or_else(|| pixels.iter().copied().find(|p| !visited.contains(p)).unwrap());
        let mut ordered = vec![start];
        visited.insert(start);
        let mut current = start;
        loop {
            let mut next = None;
            for_each_neighbor(current, h, w, |q| {
                if next.is_none() && free(q, &visited) {
                    next = Some(q);
                }
            });
            let Some(q) = next else { break };
            visited.insert(q);
            ordered.push(q);
            current = q;
        }
        traces.push(ordered);
    }
    traces
}

/// Endpoint ids among the 4-neighbours of a pixel.
fn adjacent_endpoints(pixel: usize, h: usize, w: usize, endpoint_map: &[i32]) -> Vec<usize> {
    let mut out = Vec::with_capacity(4);
    for_each_neighbor(pixel, h, w, |q| {
        if endpoint_map[q] != NONE {
            out.push(endpoint_map[q] as usize);
        }
    });
    out
}

/// Prepend / append the junction pixels next to the trace ends (structurally, the closest junction
/// to a trace end is always one of its 4-neighbours).
fn attach_endpoints(trace: &[usize], h: usize, w: usize, endpoint_map: &[i32], endpoints: &[[i32; 2]]) -> Vec<[i32; 2]> {
    let rc = |p: usize| [(p / w) as i32, (p % w) as i32];
    if trace.len() == 1 {
        let ids = adjacent_endpoints(trace[0], h, w, endpoint_map);
        let first = ids.first().copied();
        let second = ids.iter().copied().find(|&id| Some(id) != first);
        return first
            .map(|a| endpoints[a])
            .into_iter()
            .chain(std::iter::once(rc(trace[0])))
            .chain(second.map(|b| endpoints[b]))
            .collect();
    }
    let first = adjacent_endpoints(trace[0], h, w, endpoint_map).first().map(|&id| endpoints[id]);
    let last = adjacent_endpoints(*trace.last().unwrap(), h, w, endpoint_map).first().map(|&id| endpoints[id]);
    first.into_iter().chain(trace.iter().map(|&p| rc(p))).chain(last).collect()
}

fn simplify_edge(edge: &[[i32; 2]], smoothing: f64) -> Vec<[i32; 2]> {
    if edge.len() <= 2 || smoothing <= 0.0 {
        return edge.to_vec();
    }
    let pts: Vec<[f64; 2]> = edge.iter().map(|p| [p[1] as f64, p[0] as f64]).collect();
    douglas_peucker(&pts, smoothing).into_iter().map(|p| [p[1] as i32, p[0] as i32]).collect()
}

/// Trace all boundaries of one (h, w) mask image. Polylines are simplified with Douglas-Peucker
/// at `smoothing` pixels; junction pixels that touch get a two-point edge between them.
pub fn trace_boundaries(keys: &[Mask256], h: usize, w: usize, smoothing: f64) -> Vec<TracedEdge> {
    let hw = h * w;
    let mut endpoints = Vec::<[i32; 2]>::new();
    let mut endpoint_map = vec![NONE; hw];
    let mut groups: HashMap<Mask256, Vec<usize>> = HashMap::new();
    for p in 0..hw {
        match keys[p].popcount() {
            0 | 1 => {}
            2 => groups.entry(keys[p]).or_default().push(p),
            _ => {
                endpoint_map[p] = endpoints.len() as i32;
                endpoints.push([(p / w) as i32, (p % w) as i32]);
            }
        }
    }
    let mut groups: Vec<(Mask256, Vec<usize>)> = groups.into_iter().collect();
    groups.sort_unstable_by_key(|(k, _)| k.pair()); // deterministic output order
    let mut edges: Vec<TracedEdge> = groups
        .par_iter()
        .flat_map_iter(|(key, pixels)| {
            let (endpoint_map, endpoints) = (&endpoint_map, &endpoints);
            trace_group(pixels, *key, h, w, keys).into_iter().filter_map(move |trace| {
                let attached = attach_endpoints(&trace, h, w, endpoint_map, endpoints);
                (attached.len() > 1).then(|| TracedEdge { points: simplify_edge(&attached, smoothing), adjacency: *key })
            })
        })
        .collect();
    // direct junction-to-junction adjacency
    for (id, &[r, c]) in endpoints.iter().enumerate() {
        let p = r as usize * w + c as usize;
        for_each_neighbor(p, h, w, |q| {
            let other = endpoint_map[q];
            if other != NONE && other as usize > id {
                edges.push(TracedEdge {
                    points: vec![[r, c], endpoints[other as usize]],
                    adjacency: keys[p].intersection(keys[q]),
                });
            }
        });
    }
    edges
}

/// Extraction on PyTorch-contiguous (B, N, H, W) uint8 masks. Returns (polylines of [row, col],
/// [[edge index, channel], ...] with two rows per edge). Batches are traced independently and
/// concatenated.
///
/// # Safety
/// `edge_ptr` must point to b * n * h * w readable bytes.
pub unsafe fn extract_boundaries_raw(edge_ptr: *const u8, b: usize, n: usize, h: usize, w: usize, smoothing: f64) -> (Vec<Vec<[i32; 2]>>, Vec<[i64; 2]>) {
    let hw = h * w;
    let input = unsafe { std::slice::from_raw_parts(edge_ptr, b * n * hw) };
    let mut keys = vec![Mask256::default(); b * hw];
    keys.par_chunks_mut(hw).enumerate().for_each(|(batch, out)| {
        for ch in 0..n {
            let src = &input[(batch * n + ch) * hw..][..hw];
            for (k, &v) in out.iter_mut().zip(src) {
                if v != 0 {
                    k.set(ch);
                }
            }
        }
    });
    let all: Vec<TracedEdge> = (0..b).flat_map(|batch| trace_boundaries(&keys[batch * hw..][..hw], h, w, smoothing)).collect();
    let adjacency = all
        .iter()
        .enumerate()
        .flat_map(|(i, e)| e.adjacency.pair().map(|c| [i as i64, c as i64]))
        .collect();
    (all.into_iter().map(|e| e.points).collect(), adjacency)
}
