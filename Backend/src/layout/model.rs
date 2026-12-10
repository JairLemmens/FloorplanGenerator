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

#[derive(Deserialize)]
struct RawPattern {
    cells: Vec<RawCell>,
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
}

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
            model.patterns.push(Pattern { cells, links: p.links, tree, block_name: p.block_name, category });
        }
        Ok(model)
    }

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
