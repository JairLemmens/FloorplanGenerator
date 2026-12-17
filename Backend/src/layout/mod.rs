//! Furniture / assembly layout on a quad mesh, from a trained model (port of the Grasshopper
//! "Gridification" solver). Pipeline: quad mesh -> [`graph::FaceGraph`] -> placements per pattern
//! -> randomised solver -> per-face tiles, written back into the mesh's face dictionaries.

pub mod graph;
pub mod model;
pub mod placements;
mod rng;
pub mod solver;

use opengeometry::geometry::poly2d::Pt2;
use serde::Serialize;
use serde_json::Value;

use crate::base_types::Id;
use crate::quads::MeshError;
use crate::quads::types::QuadMesh;
use crate::topology::ops::{QuadMeshOps, TopologyOps};

use self::graph::FaceGraph;
use self::model::WfcModel;
use self::placements::{Placement, find_placements};
use self::rng::Rng;
use self::solver::{Problem, Run, feasible_after, solve, wall_runs};

#[derive(Debug)]
pub enum LayoutError {
    Model(String),
    Mesh(String),
}

impl std::fmt::Display for LayoutError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Model(m) => write!(f, "model: {m}"),
            Self::Mesh(m) => write!(f, "mesh: {m}"),
        }
    }
}

impl std::error::Error for LayoutError {}

impl From<MeshError> for LayoutError {
    fn from(e: MeshError) -> Self { Self::Mesh(e.to_string()) }
}

#[derive(Clone, Debug)]
pub struct LayoutParams {
    /// Window polylines: boundary edges whose midpoint lies within `tolerance` of one are open.
    pub windows: Vec<Vec<Pt2>>,
    /// `(category, count)`; the order is the placement priority.
    pub quotas: Vec<(String, u32)>,
    pub seed: u64,
    pub max_attempts: usize,
    pub tolerance: f64,
    /// Allow the four rotations of every assembly.
    pub rotate: bool,
    /// After the quotas, keep placing assemblies (favouring under-represented categories).
    pub fill: bool,
    /// Assemblies placed before solving, in this order (manual placements): they count toward the quota and keep
    /// their rotation. One with no valid position, or that does not fit next to the earlier ones, is dropped (with a
    /// boundary error).
    pub fixed: Vec<FixedAssembly>,
}

impl Default for LayoutParams {
    fn default() -> Self {
        Self { windows: Vec::new(), quotas: Vec::new(), seed: 0, max_attempts: 1000, tolerance: 1e-3, rotate: true, fill: false, fixed: Vec::new() }
    }
}

/// An assembly at a given position, as [`PlacedAssembly`] reports it.
#[derive(Clone, Debug, PartialEq)]
pub struct FixedAssembly {
    pub pattern: usize,
    /// Face index of every cell, in pattern order.
    pub cells: Vec<usize>,
    /// Rotation of every cell; kept when the position allows it, else one that does is chosen.
    pub rotations: Vec<usize>,
}

#[derive(Clone, Debug, Serialize)]
pub struct PlacedAssembly {
    pub pattern: usize,
    pub block_name: String,
    pub category: String,
    /// Face index (see [`Layout::face_ids`]) of every cell, in pattern order.
    pub cells: Vec<usize>,
    pub tiles: Vec<String>,
    /// Rotation of every cell: pattern side `s` lies on face side `(s + r) % 4`.
    pub rotations: Vec<usize>,
    /// Per cell: the face side the block's back lies on, when it is on a wall (see `model::WallRule::Back`); for
    /// snapping the drawn block to the wall.
    pub backs: Vec<Option<usize>>,
}

#[derive(Clone, Debug, Serialize)]
pub struct Layout {
    /// Mesh face id of every face index.
    pub face_ids: Vec<Id>,
    /// Tile per face (`Empty` where nothing is placed).
    pub tiles: Vec<String>,
    pub rotations: Vec<usize>,
    /// Wall (closed) sides of every face, as a bitmask (bit `i`: side `i`).
    pub walls: Vec<u8>,
    pub assemblies: Vec<PlacedAssembly>,
    pub status: String,
    pub boundary_errors: Vec<String>,
    pub constraint_errors: Vec<String>,
}

/// Lay out assemblies on `mesh` (faces are re-oriented counter-clockwise first). The result is
/// returned and also written into the mesh: face dictionaries get `wfc_tile`, `wfc_rotation` and
/// `wfc_group` (assembly index or null), boundary edges get `wfc_open`.
pub fn layout_mesh(mesh: &mut QuadMesh, model: &WfcModel, params: &LayoutParams) -> Result<Layout, LayoutError> {
    let Prepared { graph, quota, priority, placements, runs, fixed, boundary_errors } = prepare(mesh, model, params, &[])?;
    let n = graph.len();
    let mut constraint_errors = Vec::new();
    let problem = Problem {
        model, graph: &graph, placements: &placements, quota: quota.clone(), priority,
        fixed: fixed.iter().map(|(i, _)| *i).collect(), fill: params.fill, runs,
    };
    let best = solve(&problem, params.seed, params.max_attempts);

    let mut tiles = vec![model.empty; n];
    let mut rotations = vec![0usize; n];
    let mut group_of: Vec<Option<usize>> = vec![None; n];
    let mut assemblies = Vec::new();
    let status = match &best {
        None => {
            constraint_errors.push("Fixed assemblies overlap; no solution.".to_string());
            format!("No solution found. {}", constraint_errors[0])
        }
        Some(best) => {
            let mut rng = Rng::new(params.seed, u64::MAX);
            let mut per_category = vec![0u32; model.categories.len()];
            for (gi, &p) in best.chosen.iter().enumerate() {
                let pl = &placements[p];
                let mut rots = rng.choose(&pl.rots).clone();
                // the fixed assemblies come first, in order: they keep their rotation where it fits
                if let Some((_, want)) = fixed.get(gi).filter(|(_, want)| pl.rots.contains(want)) {
                    rots = want.clone();
                }
                for k in 0..pl.cells.len() {
                    tiles[pl.cells[k]] = pl.tiles[k];
                    rotations[pl.cells[k]] = rots[k];
                    group_of[pl.cells[k]] = Some(gi);
                }
                per_category[pl.category] += 1;
                assemblies.push(placed(model, &graph, pl, rots));
            }
            for (fi, &a) in tiles.iter().enumerate() {
                if model.is_empty_like(a) {
                    continue;
                }
                if graph.diagonal[fi].iter().any(|&d| model.is_empty_like(tiles[d])) && model.diagonal_count(a, model.empty) == 0.0 {
                    constraint_errors.push(format!("Face {fi} ({}) has an Empty diagonal never seen in the sample.", model.tile_name(a)));
                }
            }
            for (c, &q) in quota.iter().enumerate() {
                if per_category[c] < q && placements.iter().any(|pl| pl.category == c) {
                    constraint_errors.push(format!("Category '{}' placed {}/{} (no more room).", model.categories[c], per_category[c], q));
                }
            }
            let n_empty = tiles.iter().filter(|&&t| t == model.empty).count();
            let n_free = tiles.iter().filter(|&&t| model.tile_name(t) == model::FREE).count();
            format!(
                "Solved: {} assemblies placed ({} fixed), {} of {} faces Empty, {} Free, {} candidate positions, {} open (window) edges.",
                assemblies.len(), problem.fixed.len(), n_empty, n, n_free, placements.len(), graph.open_side_count()
            )
        }
    };

    // Write the result into the mesh.
    for (fi, &id) in graph.ids.iter().enumerate() {
        let edges = mesh.face_edge_ids(id).unwrap().to_vec();
        let face = mesh.topology_mut().faces.get_mut(id).unwrap();
        face.dictionary.insert("wfc_tile".into(), Value::from(model.tile_name(tiles[fi])));
        face.dictionary.insert("wfc_rotation".into(), Value::from(rotations[fi]));
        face.dictionary.insert("wfc_group".into(), group_of[fi].map_or(Value::Null, Value::from));
        for (side, edge) in edges.into_iter().enumerate() {
            if mesh.is_boundary_edge(edge) {
                let open = graph.open[fi] & (1 << side) != 0;
                mesh.topology_mut().edges.get_mut(edge).unwrap().dictionary.insert("wfc_open".into(), Value::from(open));
            }
        }
    }

    Ok(Layout {
        face_ids: graph.ids.clone(),
        tiles: tiles.iter().map(|&t| model.tile_name(t).to_string()).collect(),
        rotations,
        walls: graph.closed.clone(),
        assemblies,
        status,
        boundary_errors,
        constraint_errors,
    })
}

/// Every position and rotation where one of `patterns` fits next to the fixed assemblies of `params` (all placed): one
/// entry per placement and rotation set, as [`layout_mesh`] reports assemblies, with the same face indices for the same
/// mesh. For moving or swapping an assembly by hand: fix the others and ask where it can go.
pub fn layout_candidates(mesh: &mut QuadMesh, model: &WfcModel, params: &LayoutParams, patterns: &[usize]) -> Result<Vec<PlacedAssembly>, LayoutError> {
    let Prepared { graph, quota, priority, placements, runs, fixed, .. } = prepare(mesh, model, params, patterns)?;
    let applied: Vec<usize> = fixed.iter().map(|(i, _)| *i).collect();
    let problem = Problem { model, graph: &graph, placements: &placements, quota, priority, fixed: applied.clone(), fill: false, runs };
    let wanted = (0..placements.len()).filter(|&i| patterns.contains(&placements[i].pattern));
    Ok(feasible_after(&problem, &applied, wanted)
        .into_iter()
        .flat_map(|i| placements[i].rots.iter().map(move |r| (i, r.clone())))
        .map(|(i, r)| placed(model, &graph, &placements[i], r))
        .collect())
}

/// Placement `pl` with rotation set `rots`, as the solver reports it.
fn placed(model: &WfcModel, graph: &FaceGraph, pl: &Placement, rots: Vec<usize>) -> PlacedAssembly {
    let backs = model.patterns[pl.pattern].back_side.iter().enumerate()
        .map(|(k, b)| b.map(|s| (s as usize + rots[k]) % 4).filter(|&s| graph.closed[pl.cells[k]] & (1 << s) != 0))
        .collect();
    PlacedAssembly {
        pattern: pl.pattern,
        block_name: model.patterns[pl.pattern].block_name.clone(),
        category: model.categories[pl.category].clone(),
        cells: pl.cells.clone(),
        tiles: pl.tiles.iter().map(|&t| model.tile_name(t).to_string()).collect(),
        rotations: rots,
        backs,
    }
}

/// What the solver works on: the face graph, the quotas, every placement of the requested patterns and of the fixed
/// and `extra` ones, their wall runs, and the fixed assemblies that fit (placement index, requested rotations).
struct Prepared {
    graph: FaceGraph,
    quota: Vec<u32>,
    priority: Vec<usize>,
    placements: Vec<Placement>,
    runs: Vec<Option<Run>>,
    fixed: Vec<(usize, Vec<usize>)>,
    boundary_errors: Vec<String>,
}

fn prepare(mesh: &mut QuadMesh, model: &WfcModel, params: &LayoutParams, extra: &[usize]) -> Result<Prepared, LayoutError> {
    mesh.orient_ccw();
    let graph = FaceGraph::new(mesh, &params.windows, params.tolerance)?;
    let mut boundary_errors = Vec::new();

    let mut quota = vec![0u32; model.categories.len()];
    let mut priority = Vec::new();
    for (name, count) in &params.quotas {
        match model.category(name) {
            Some(c) => {
                quota[c] = *count;
                if !priority.contains(&c) {
                    priority.push(c);
                }
            }
            None => boundary_errors.push(format!("GroupCounts contains '{name}' which is not a category in the model.")),
        }
    }
    priority.retain(|&c| quota[c] > 0);
    for (block, warning) in &model.warnings {
        if model.patterns.iter().any(|p| p.block_name == *block && quota[p.category] > 0) {
            boundary_errors.push(warning.clone());
        }
    }

    let mut placements: Vec<Placement> = Vec::new();
    for (pi, pat) in model.patterns.iter().enumerate() {
        let requested = quota[pat.category] > 0;
        if !requested && !extra.contains(&pi) && !params.fixed.iter().any(|f| f.pattern == pi) {
            continue;
        }
        let found = find_placements(model, pi, &graph, params.rotate);
        if found.is_empty() && requested {
            let name: Vec<&str> = pat.cells.iter().map(|c| model.tile_name(c.tile)).collect();
            boundary_errors.push(format!(
                "Assembly {pi} [{}] ({}, {}) has no valid position on the target mesh.",
                name.join("+"), pat.block_name, model.categories[pat.category]
            ));
        }
        placements.extend(found);
    }

    let points: Vec<Vec<Pt2>> = graph.ids.iter().map(|&id| mesh.face_points(id).unwrap_or_default()).collect();
    if points.iter().any(|p| p.len() != 4) {
        return Err(LayoutError::Mesh("target mesh must contain quads only".into()));
    }
    let runs = wall_runs(model, &graph, &points, &placements);

    // the fixed assemblies, each where it fits next to the ones accepted before it
    let mut fixed: Vec<(usize, Vec<usize>)> = Vec::new();
    {
        let problem = Problem {
            model, graph: &graph, placements: &placements, quota: quota.clone(), priority: Vec::new(),
            fixed: Vec::new(), fill: false, runs: runs.clone(),
        };
        for f in &params.fixed {
            let what = || {
                let block = model.patterns.get(f.pattern).map_or("?", |p| p.block_name.as_str());
                format!("Fixed assembly {} ({block}) on faces {:?}", f.pattern, f.cells)
            };
            let Some(i) = placements.iter().position(|pl| pl.pattern == f.pattern && pl.cells == f.cells) else {
                boundary_errors.push(format!("{} has no valid position on the target mesh; dropped.", what()));
                continue;
            };
            let applied: Vec<usize> = fixed.iter().map(|(j, _)| *j).collect();
            if feasible_after(&problem, &applied, [i]).is_empty() {
                boundary_errors.push(format!("{} does not fit next to the fixed assemblies before it; dropped.", what()));
                continue;
            }
            fixed.push((i, f.rotations.clone()));
        }
    }
    Ok(Prepared { graph, quota, priority, placements, runs, fixed, boundary_errors })
}

/// Quad-mesh the polygon `outer` (`l_tar`: target edge length) and lay out assemblies on it.
pub fn layout_domain(outer: &[Pt2], l_tar: f64, model: &WfcModel, params: &LayoutParams) -> Result<(QuadMesh, Layout), LayoutError> {
    let mut mesh = crate::quads::quad_mesh_from_coords(outer, l_tar, None)?;
    let layout = layout_mesh(&mut mesh, model, params)?;
    Ok((mesh, layout))
}
