//! Trained assembly model (the `WFC_template.json` written by the Grasshopper TRAINING node),
//! parsed once into dense tile-indexed tables.

use std::collections::HashMap;

use serde::Deserialize;

use super::LayoutError;

pub type TileId = usize;

pub const EMPTY: &str = "Empty";
/// Tile that, like `Empty`, never carries furniture of its own (clearance cells).
pub const FREE: &str = "Free";

#[derive(Deserialize)]
struct RawCell {
    tile: String,
    #[serde(default)]
    closed: Vec<u8>,
    #[serde(default)]
    open: Vec<u8>,
}

/// v3: per cell, the direction of side 0 of the sample face under the cell, in block coordinates.
#[derive(Deserialize)]
struct RawFrame {
    dir: [f64; 2],
}

fn one() -> u32 { 1 }

#[derive(Deserialize)]
struct RawPattern {
    cells: Vec<RawCell>,
    #[serde(default)]
    frames: Vec<RawFrame>,
    /// How many identical sample instances were merged into this pattern.
    #[serde(default = "one")]
    count: u32,
    #[serde(default)]
    links: Vec<[usize; 4]>,
    #[serde(default)]
    block_name: String,
    #[serde(default)]
    category: String,
}

type Counts = HashMap<String, HashMap<String, f64>>;

#[derive(Deserialize)]
struct RawModel {
    version: u32,
    #[serde(default)]
    direction_convention: Vec<String>,
    tiles: HashMap<String, serde_json::Value>,
    #[serde(alias = "edge_transitions")]
    transitions: Option<Counts>,
    diagonal_transitions: Option<Counts>,
    diagonal_limits: Option<Counts>,
    boundary_signatures: Option<HashMap<String, Vec<[u32; 2]>>>,
    #[serde(default)]
    patterns: Vec<RawPattern>,
}

/// One cell of an assembly. Side `s` of the pattern is side `(s + r) % 4` of the target face when
/// the cell is placed with rotation `r`. `closed` / `open` are side bitmasks.
#[derive(Clone, Debug)]
pub struct Cell {
    pub tile: TileId,
    pub closed: u8,
    pub open: u8,
    /// `(closed count, open count)` as trained, checked against the boundary signatures.
    pub signature: (u32, u32),
}

#[derive(Clone, Debug)]
pub struct Pattern {
    pub cells: Vec<Cell>,
    /// `[a, side a, b, side b]`: side `sa` of cell `a` touches side `sb` of cell `b`.
    pub links: Vec<[usize; 4]>,
    /// For every cell `k > 0`, the link `(a, sa, sb)` that reaches it from an earlier cell `a < k`.
    pub tree: Vec<(usize, usize, usize)>,
    pub block_name: String,
    pub category: usize,
    /// Sample instances merged into this pattern.
    pub count: u32,
    /// v3: per cell, the direction (quadrant, see [`WallRule`]) of side 0 of the sample face in block coordinates.
    pub frame_dirs: Option<Vec<u8>>,
    /// Per cell: the pattern side that faces the block's back (set when its rule is [`WallRule::Back`]).
    pub back_side: Vec<Option<u8>>,
}

/// How a wall-bound block must touch the walls, learned from the sample (v3 frames). A block is wall-bound when more
/// than half of its sample instances touch a wall.
#[derive(Clone, Debug, PartialEq)]
pub enum WallRule {
    /// Every wall-touching instance had a wall on this side of the block, in block coordinates (quadrant: 0 = +x,
    /// 1 = +y, 2 = -x, 3 = -y): that side is its back and must be on a wall.
    Back(u8),
    /// The instances disagree on the side: some cell must touch a wall, the orientation is not enforced.
    AnyWall,
}

/// Quadrant (0 = +x, 1 = +y, 2 = -x, 3 = -y) nearest to the direction `d`.
fn quadrant(d: [f64; 2]) -> u8 {
    ((d[1].atan2(d[0]) / std::f64::consts::FRAC_PI_2).round() as i64).rem_euclid(4) as u8
}

/// Quadrant of the outward normal of side `side` of a cell whose side 0 runs in quadrant `dir`. Faces wind
/// counter-clockwise, so side `s` runs in quadrant `dir + s` and its outward normal is that turned by -90°.
pub fn side_normal(dir: u8, side: u8) -> u8 { (dir + side + 3) % 4 }

#[derive(Clone, Debug)]
pub struct WfcModel {
    pub tiles: Vec<String>,
    tile_index: HashMap<String, TileId>,
    pub empty: TileId,
    edge: Vec<f64>,
    diagonal: Vec<f64>,
    diagonal_limit: Vec<f64>,
    signatures: Vec<Vec<(u32, u32)>>,
    pub patterns: Vec<Pattern>,
    /// Category names in order of first appearance in `patterns`.
    pub categories: Vec<String>,
    /// Wall rule per wall-bound block (by block name); empty without v3 frames.
    pub walls: HashMap<String, WallRule>,
    /// Blocks that line up along a wall (sorted): single-cell, with a [`WallRule::Back`], and seen side by side in the
    /// sample. The solver places them in runs along a wall, all with the same orientation.
    pub wall_runs: Vec<String>,
    /// `(block, message)`: problems with the sample that do not stop the model from loading, such as a wall-bound
    /// block whose instances disagree on which side goes against the wall.
    pub warnings: Vec<(String, String)>,
}

fn side_mask(sides: &[u8]) -> Result<u8, LayoutError> {
    sides.iter().try_fold(0u8, |m, &s| {
        if s < 4 { Ok(m | 1 << s) } else { Err(LayoutError::Model(format!("side index {s} out of range"))) }
    })
}

impl WfcModel {
    pub fn from_path(path: &str) -> Result<Self, LayoutError> {
        let text = std::fs::read_to_string(path).map_err(|e| LayoutError::Model(format!("{path}: {e}")))?;
        Self::from_json(&text)
    }

    pub fn from_json(json: &str) -> Result<Self, LayoutError> {
        let raw: RawModel = serde_json::from_str(json).map_err(|e| LayoutError::Model(e.to_string()))?;
        let err = |m: String| Err(LayoutError::Model(m));
        if raw.version != 2 && raw.version != 3 {
            return err(format!("unsupported model version {}; retrain", raw.version));
        }
        if raw.direction_convention != ["AB", "BC", "CD", "DA"] {
            return err("invalid direction convention".into());
        }
        if raw.patterns.is_empty() {
            return err("model has no 'patterns'".into());
        }
        let missing = |key: &str| LayoutError::Model(format!("model is missing '{key}'; retrain"));
        let transitions = raw.transitions.ok_or_else(|| missing("transitions"))?;
        let diagonal_transitions = raw.diagonal_transitions.ok_or_else(|| missing("diagonal_transitions"))?;
        let diagonal_limits = raw.diagonal_limits.ok_or_else(|| missing("diagonal_limits"))?;
        let boundary_signatures = raw.boundary_signatures.ok_or_else(|| missing("boundary_signatures"))?;

        // Tile ids: trained tiles first (sorted, so ids are stable), then any other name referenced.
        let mut names: Vec<String> = raw.tiles.keys().cloned().collect();
        names.sort();
        let mut model = WfcModel {
            tiles: Vec::new(),
            tile_index: HashMap::new(),
            empty: 0,
            edge: Vec::new(),
            diagonal: Vec::new(),
            diagonal_limit: Vec::new(),
            signatures: Vec::new(),
            patterns: Vec::new(),
            categories: Vec::new(),
            walls: HashMap::new(),
            wall_runs: Vec::new(),
            warnings: Vec::new(),
        };
        for name in names.iter().map(String::as_str).chain([EMPTY]) {
            model.intern(name);
        }
        let referenced = transitions.iter().chain(&diagonal_transitions).chain(&diagonal_limits)
            .flat_map(|(a, row)| std::iter::once(a).chain(row.keys()))
            .chain(boundary_signatures.keys())
            .chain(raw.patterns.iter().flat_map(|p| p.cells.iter().map(|c| &c.tile)))
            .cloned()
            .collect::<Vec<_>>();
        for name in &referenced {
            model.intern(name);
        }
        model.empty = model.tile_index[EMPTY];

        for tile in raw.tiles.keys() {
            if tile != EMPTY && !boundary_signatures.contains_key(tile) {
                return err(format!("boundary_signatures is missing tile type '{tile}'; retrain"));
            }
        }

        let n = model.tiles.len();
        let table = |counts: &Counts, model: &WfcModel| {
            let mut t = vec![0.0; n * n];
            for (a, row) in counts {
                for (b, &v) in row {
                    t[model.tile_index[a] * n + model.tile_index[b]] = v;
                }
            }
            t
        };
        model.edge = table(&transitions, &model);
        model.diagonal = table(&diagonal_transitions, &model);
        model.diagonal_limit = table(&diagonal_limits, &model);
        model.signatures = vec![Vec::new(); n];
        for (tile, sigs) in &boundary_signatures {
            model.signatures[model.tile_index[tile]] = sigs.iter().map(|&[c, o]| (c, o)).collect();
        }

        for (pi, p) in raw.patterns.into_iter().enumerate() {
            if p.block_name.trim().is_empty() {
                return err(format!("pattern {pi} has no block_name; retrain"));
            }
            if p.category.trim().is_empty() {
                return err(format!("pattern {pi} has no category; retrain"));
            }
            let category = match model.categories.iter().position(|c| *c == p.category) {
                Some(i) => i,
                None => {
                    model.categories.push(p.category.clone());
                    model.categories.len() - 1
                }
            };
            let cells = p.cells.iter().map(|c| {
                Ok(Cell {
                    tile: model.tile_index[&c.tile],
                    closed: side_mask(&c.closed)?,
                    open: side_mask(&c.open)?,
                    signature: (c.closed.len() as u32, c.open.len() as u32),
                })
            }).collect::<Result<Vec<_>, LayoutError>>()?;
            let mut tree = vec![(0, 0, 0)];
            for k in 1..cells.len() {
                match p.links.iter().find(|l| l[2] == k) {
                    Some(&[a, sa, _, sb]) if a < k && sa < 4 && sb < 4 => tree.push((a, sa, sb)),
                    _ => return err(format!("pattern {pi}: cell {k} is not reached from an earlier cell")),
                }
            }
            if p.links.iter().any(|l| l[0] >= cells.len() || l[2] >= cells.len() || l[1] >= 4 || l[3] >= 4) {
                return err(format!("pattern {pi} has an invalid link"));
            }
            let frame_dirs = if p.frames.is_empty() {
                None
            } else if p.frames.len() == cells.len() {
                Some(p.frames.iter().map(|f| quadrant(f.dir)).collect())
            } else {
                return err(format!("pattern {pi} has {} frames for {} cells", p.frames.len(), cells.len()));
            };
            let back_side = vec![None; cells.len()];
            model.patterns.push(Pattern { cells, links: p.links, tree, block_name: p.block_name, category, count: p.count, frame_dirs, back_side });
        }
        model.learn_walls();
        Ok(model)
    }

    /// Wall rule per block from the patterns' frames and closed sides, weighted by `count`, and every cell's back side.
    fn learn_walls(&mut self) {
        // block -> (instances, wall-touching instances, instances with a wall per block side, cells on a wall per block
        // side)
        let mut blocks: Vec<(String, u32, u32, [u32; 4], [u32; 4])> = Vec::new();
        for p in &self.patterns {
            let Some(dirs) = &p.frame_dirs else { continue };
            let mut sides = [false; 4];
            let mut cells = [0u32; 4];
            for (c, &d) in p.cells.iter().zip(dirs) {
                for s in 0..4u8 {
                    if c.closed & (1 << s) != 0 {
                        sides[side_normal(d, s) as usize] = true;
                        cells[side_normal(d, s) as usize] += 1;
                    }
                }
            }
            let i = match blocks.iter().position(|b| b.0 == p.block_name) {
                Some(i) => i,
                None => {
                    blocks.push((p.block_name.clone(), 0, 0, [0; 4], [0; 4]));
                    blocks.len() - 1
                }
            };
            let b = &mut blocks[i];
            b.1 += p.count;
            if sides.contains(&true) {
                b.2 += p.count;
            }
            for q in 0..4 {
                if sides[q] {
                    b.3[q] += p.count;
                }
                b.4[q] += p.count * cells[q];
            }
        }
        const NAMES: [&str; 4] = ["+x", "+y", "-x", "-y"];
        for (name, n, walled, per_side, per_cells) in blocks {
            if walled * 2 <= n {
                continue;
            }
            // the side every wall-touching instance has on a wall; of several (a block in a corner), the one along the
            // most cells: a long shower's long side, not its end
            let back = (0..4u8).filter(|&q| per_side[q as usize] == walled).fold(None, |best: Option<u8>, q| match best {
                Some(b) if per_cells[b as usize] >= per_cells[q as usize] => Some(b),
                _ => Some(q),
            });
            let rule = match back {
                Some(q) => WallRule::Back(q),
                None => {
                    let seen: Vec<String> = (0..4).filter(|&q| per_side[q] > 0).map(|q| format!("{} {}", NAMES[q], per_side[q])).collect();
                    self.warnings.push((name.clone(), format!(
                        "Block '{name}': its {walled} wall-touching sample instances disagree on the wall side ({}); \
                         it is kept against a wall, but its orientation is not enforced. Retrain with every instance's back to a wall.",
                        seen.join(", ")
                    )));
                    WallRule::AnyWall
                }
            };
            self.walls.insert(name, rule);
        }
        for p in &mut self.patterns {
            if let (Some(WallRule::Back(q)), Some(dirs)) = (self.walls.get(&p.block_name), &p.frame_dirs) {
                p.back_side = dirs.iter().map(|&d| Some((q + 5 - d) % 4)).collect();
            }
        }
        for (name, rule) in &self.walls {
            if !matches!(rule, WallRule::Back(_)) {
                continue;
            }
            let mut cells = self.patterns.iter().filter(|p| p.block_name == *name).map(|p| p.cells.as_slice());
            if cells.clone().all(|c| c.len() == 1) && cells.any(|c| self.edge_compatible(c[0].tile, c[0].tile)) {
                self.wall_runs.push(name.clone());
            }
        }
        self.wall_runs.sort();
    }

    /// Wall rule of the block of pattern `pi`, if the block is wall-bound.
    pub fn wall_rule(&self, pi: usize) -> Option<&WallRule> { self.walls.get(&self.patterns[pi].block_name) }

    fn intern(&mut self, name: &str) -> TileId {
        if let Some(&id) = self.tile_index.get(name) {
            return id;
        }
        self.tiles.push(name.to_string());
        self.tile_index.insert(name.to_string(), self.tiles.len() - 1);
        self.tiles.len() - 1
    }

    pub fn tile(&self, name: &str) -> Option<TileId> { self.tile_index.get(name).copied() }
    pub fn tile_name(&self, id: TileId) -> &str { &self.tiles[id] }
    pub fn category(&self, name: &str) -> Option<usize> { self.categories.iter().position(|c| c == name) }

    /// `Empty`, or `Free`: no furniture on the face.
    pub fn is_empty_like(&self, t: TileId) -> bool {
        t == self.empty || self.tiles[t] == FREE
    }

    fn at(&self, table: &[f64], a: TileId, b: TileId) -> f64 { table[a * self.tiles.len() + b] }

    /// Edge contact between `a` and `b` was seen in both directions.
    pub fn edge_compatible(&self, a: TileId, b: TileId) -> bool {
        self.at(&self.edge, a, b) > 0.0 && self.at(&self.edge, b, a) > 0.0
    }

    /// Diagonal contact between `a` and `b` was seen in both directions.
    pub fn diagonal_compatible(&self, a: TileId, b: TileId) -> bool {
        self.at(&self.diagonal, a, b) > 0.0 && self.at(&self.diagonal, b, a) > 0.0
    }

    pub fn diagonal_count(&self, a: TileId, b: TileId) -> f64 { self.at(&self.diagonal, a, b) }

    /// Most diagonal neighbours of tile `b` a face of tile `a` had in the sample.
    pub fn diagonal_limit(&self, a: TileId, b: TileId) -> f64 { self.at(&self.diagonal_limit, a, b) }

    /// `(closed, open)` counts seen for `tile` in the sample.
    pub fn signature_allowed(&self, tile: TileId, sig: (u32, u32)) -> bool {
        self.signatures[tile].contains(&sig)
    }
}
