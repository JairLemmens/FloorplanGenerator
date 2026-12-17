//! Gridification fixture (exported from the Grasshopper definition): the Rust layout must
//! reproduce the Python solver's face topology and placements, and produce valid layouts.

use std::collections::BTreeSet;
use std::fs;

use floorplan_backend::layout::graph::FaceGraph;
use floorplan_backend::layout::model::{WallRule, WfcModel};
use floorplan_backend::layout::placements::find_placements;
use floorplan_backend::layout::{FixedAssembly, Layout, LayoutParams, layout_candidates, layout_domain, layout_mesh};
use floorplan_backend::quads::mesh::Quads;
use floorplan_backend::quads::types::QuadMesh;
use floorplan_backend::topology::ops::{QuadMeshOps, TopologyOps};
use opengeometry::geometry::poly2d::Pt2;
use serde_json::Value;

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/gridification");

fn read(name: &str) -> Value {
    serde_json::from_str(&fs::read_to_string(format!("{DIR}/{name}")).unwrap()).unwrap()
}

fn pts(v: &Value) -> Vec<Pt2> {
    v.as_array().unwrap().iter().map(|p| Pt2::new(p[0].as_f64().unwrap(), p[1].as_f64().unwrap())).collect()
}

fn usizes(v: &Value) -> Vec<usize> {
    v.as_array().unwrap().iter().map(|x| x.as_u64().unwrap() as usize).collect()
}

fn case_mesh(case: &Value) -> QuadMesh {
    let faces = case["mesh_faces"].as_array().unwrap().iter().map(|q| usizes(q).try_into().unwrap()).collect();
    Quads { pts: pts(&case["mesh_vertices"]), faces }.to_mesh()
}

fn model() -> WfcModel {
    WfcModel::from_path(&format!("{DIR}/WFC_template.json")).unwrap()
}

fn params(case: &Value) -> LayoutParams {
    // Bed.json in priority order (serde_json maps are sorted, so the order is spelled out here).
    let quotas = vec![("Bed_large".to_string(), 1), ("Storage".to_string(), 3), ("Reading_spot".to_string(), 1)];
    let bed = read("Bed.json");
    assert_eq!(bed.as_object().unwrap().len(), quotas.len());
    for (k, q) in &quotas {
        assert_eq!(bed[k].as_u64(), Some(*q as u64));
    }
    LayoutParams {
        windows: case["windows"].as_array().unwrap().iter().map(pts).collect(),
        quotas,
        seed: case["seed"].as_u64().unwrap(),
        max_attempts: case["max_attempts"].as_u64().unwrap() as usize,
        tolerance: case["tolerance"].as_f64().unwrap(),
        ..LayoutParams::default()
    }
}

fn sides(mask: u8) -> Vec<usize> {
    (0..4).filter(|s| mask & (1 << s) != 0).collect()
}

#[test]
fn face_graph_matches_python_topology() {
    let case = read("case.json");
    let python = read("python_diagnostic.json");
    let graph = FaceGraph::new(&case_mesh(&case), &params(&case).windows, 1e-3).unwrap();
    let faces = python["faces"].as_array().unwrap();
    assert_eq!(graph.len(), faces.len());
    for f in faces {
        let i = f["face"].as_u64().unwrap() as usize;
        assert_eq!(sides(graph.closed[i]), usizes(&f["closed_sides"]), "closed sides of face {i}");
        assert_eq!(sides(graph.open[i]), usizes(&f["open_sides"]), "open sides of face {i}");
        let mut expected: Vec<_> = f["edge_neighbours"].as_array().unwrap().iter().map(|e| {
            (e["my_side"].as_u64().unwrap() as usize, e["face"].as_u64().unwrap() as usize, e["their_side"].as_u64().unwrap() as usize)
        }).collect();
        expected.sort();
        let actual: Vec<_> = (0..4).filter_map(|s| graph.nbr[i][s].map(|(g, gs)| (s, g, gs))).collect();
        assert_eq!(actual, expected, "edge neighbours of face {i}");
        let diag: Vec<usize> = f["diagonal_neighbours"].as_array().unwrap().iter().map(|d| d["face"].as_u64().unwrap() as usize).collect();
        assert_eq!(graph.diagonal[i], diag, "diagonal neighbours of face {i}");
    }
}

#[test]
fn python_solution_is_among_rust_placements() {
    let case = read("case.json");
    let python = read("python_diagnostic.json");
    let model = model();
    let graph = FaceGraph::new(&case_mesh(&case), &params(&case).windows, 1e-3).unwrap();
    for a in python["assemblies"].as_array().unwrap() {
        let pi = a["pattern"].as_u64().unwrap() as usize;
        let cells = usizes(&a["cells"]);
        let rots: Vec<Vec<usize>> = a["rotations"].as_array().unwrap().iter().map(usizes).collect();
        let found = find_placements(&model, pi, &graph, true);
        let hit = found.iter().find(|p| p.cells == cells).unwrap_or_else(|| panic!("pattern {pi} at {cells:?} not found"));
        assert_eq!(hit.rots, rots, "rotations of pattern {pi} at {cells:?}");
    }
}

/// Independent check of a layout against the model rules the solver enforces.
fn assert_valid(layout: &Layout, graph: &FaceGraph, model: &WfcModel, params: &LayoutParams) {
    let tile = |f: usize| model.tile(&layout.tiles[f]).unwrap();
    let mut group = vec![None; graph.len()];
    for (gi, a) in layout.assemblies.iter().enumerate() {
        for &c in &a.cells {
            assert!(group[c].is_none(), "face {c} covered twice");
            group[c] = Some(gi);
        }
    }
    for f in 0..graph.len() {
        if group[f].is_none() {
            assert_eq!(layout.tiles[f], "Empty");
            continue;
        }
        for g in graph.edge_neighbors(f) {
            if group[g].is_some() && group[g] != group[f] {
                assert!(model.edge_compatible(tile(f), tile(g)), "edge {f}-{g}: {} / {}", layout.tiles[f], layout.tiles[g]);
            }
        }
        let mut counts = std::collections::HashMap::new();
        for &d in &graph.diagonal[f] {
            if group[d].is_some() {
                assert!(model.diagonal_compatible(tile(f), tile(d)), "diagonal {f}-{d}");
                *counts.entry(tile(d)).or_insert(0.0) += 1.0;
            }
        }
        for (b, k) in counts {
            assert!(k <= model.diagonal_limit(tile(f), b), "diagonal limit at face {f}");
        }
    }
    for (name, q) in &params.quotas {
        let placed = layout.assemblies.iter().filter(|a| &a.category == name).count();
        assert!(placed <= *q as usize, "{name}: {placed} > {q}");
    }
}

#[test]
fn layout_meets_quota_and_rules() {
    let case = read("case.json");
    let model = model();
    let params = params(&case);
    let mut mesh = case_mesh(&case);
    let layout = layout_mesh(&mut mesh, &model, &params).unwrap();
    let graph = FaceGraph::new(&mesh, &params.windows, params.tolerance).unwrap();
    assert_valid(&layout, &graph, &model, &params);
    for (name, q) in &params.quotas {
        let placed = layout.assemblies.iter().filter(|a| &a.category == name).count();
        assert_eq!(placed, *q as usize, "{name}; status: {}", layout.status);
    }
    // "Empty diagonal never seen" is a report-only check (as in the Python solver); quota
    // shortfalls are not expected here.
    assert!(!layout.constraint_errors.iter().any(|e| e.contains("no more room")), "{:?}", layout.constraint_errors);
}

#[test]
fn many_seeds_stay_valid() {
    let case = read("case.json");
    let model = model();
    let base = params(&case);
    for seed in 0..20 {
        let params = LayoutParams { seed, ..base.clone() };
        let mut mesh = case_mesh(&case);
        let layout = layout_mesh(&mut mesh, &model, &params).unwrap();
        let graph = FaceGraph::new(&mesh, &params.windows, params.tolerance).unwrap();
        assert_valid(&layout, &graph, &model, &params);
    }
}

#[test]
fn same_seed_same_layout_regardless_of_threads() {
    let case = read("case.json");
    let model = model();
    let params = LayoutParams { fill: true, max_attempts: 200, ..params(&case) };
    let run = || layout_mesh(&mut case_mesh(&case), &model, &params).unwrap();
    let a = run();
    let b = run();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let c = pool.install(run);
    assert_eq!(a.tiles, b.tiles);
    assert_eq!(a.tiles, c.tiles);
    assert_eq!(a.rotations, c.rotations);
}

#[test]
fn layout_domain_meshes_the_room_like_grasshopper() {
    let case = read("case.json");
    let model = model();
    let params = params(&case);
    let (mesh, layout) = layout_domain(&pts(&case["polygon"]), case["l_tar"].as_f64().unwrap(), &model, &params).unwrap();
    assert_eq!(mesh.face_count(), case["mesh_faces"].as_array().unwrap().len());
    assert_eq!(layout.tiles.len(), mesh.face_count());
    let unique: BTreeSet<_> = layout.assemblies.iter().map(|a| a.category.as_str()).collect();
    assert!(unique.contains("Bed_large"), "{}", layout.status);
}

#[test]
fn v3_model_with_assets_has_the_same_assemblies() {
    // The v3 sample has since been corrected (kitchens turned, bedrooms split off), so pattern
    // order and closed sides differ from the v2 fixture; the assemblies themselves must not,
    // except Bed_large, which was redesigned (see `v3_bed_is_three_cells_wide`).
    let v2 = model();
    let v3 = WfcModel::from_path(&format!("{DIR}/WFC_template_v3.json")).unwrap();
    assert_eq!(v2.categories, v3.categories);
    let shapes = |m: &WfcModel| {
        let mut s: Vec<String> = m
            .patterns
            .iter()
            .filter(|p| p.block_name != "Bed_large")
            .map(|p| format!("{} {:?}", p.block_name, p.links))
            .collect();
        s.sort();
        s
    };
    assert_eq!(shapes(&v2), shapes(&v3));
}

#[test]
fn v3_bed_is_three_cells_wide() {
    // Bed_large: head row side table / bed / side table, foot row of three, so 3 × 2 cells with
    // 7 shared sides. The head row stands against a wall in every trained pattern.
    let v3 = read("WFC_template_v3.json");
    let mut seen = 0;
    for p in v3["patterns"].as_array().unwrap() {
        if p["block_name"] != "Bed_large" {
            continue;
        }
        seen += 1;
        let cells = p["cells"].as_array().unwrap();
        assert_eq!(cells.len(), 6);
        assert_eq!(p["links"].as_array().unwrap().len(), 7);
        for c in cells {
            let tile = c["tile"].as_str().unwrap();
            if tile == "Bed_top" || tile.starts_with("Bed_side") {
                assert!(!c["closed"].as_array().unwrap().is_empty(), "{tile} is not against a wall");
            }
        }
    }
    assert!(seen > 0);
}

#[test]
fn cabinets_are_trained_with_their_back_to_a_wall() {
    // Cabinet geometry runs from the control point towards block +y, so +y is the back. The
    // frame gives side 0's edge direction in block coordinates; side k's outward normal is that
    // direction turned by 90° · k − 90°.
    let v3 = read("WFC_template_v3.json");
    let mut seen = 0;
    for (i, p) in v3["patterns"].as_array().unwrap().iter().enumerate() {
        if p["block_name"] != "Cabinet" {
            continue;
        }
        seen += 1;
        let d = &p["frames"][0]["dir"];
        let (dx, dy) = (d[0].as_f64().unwrap(), d[1].as_f64().unwrap());
        let mut n = (dy, -dx);
        let mut back = None;
        for k in 0..4 {
            if n.1 > 0.99 {
                back = Some(k);
            }
            n = (-n.1, n.0);
        }
        let closed = usizes(&p["cells"][0]["closed"]);
        assert!(back.is_some_and(|b| closed.contains(&b)), "Cabinet pattern {i}: back side {back:?}, closed {closed:?}");
    }
    assert!(seen > 0);
}

#[test]
fn v3_model_learns_a_consistent_back_for_wall_blocks() {
    // Quadrants: 0 = +x, 1 = +y, 2 = -x, 3 = -y (block coordinates). The kitchen's tap is at -x, the cabinet's body
    // runs towards +y, the toilet, washbasin and bed headboard sit at -y.
    let v3 = WfcModel::from_path(&format!("{DIR}/WFC_template_v3.json")).unwrap();
    // Bath is the one block the sample disagrees on (its long side at -x twice, at +x once): it only has to touch a
    // wall. Its mesh is symmetric in x, so this does not show.
    let warned: Vec<&str> = v3.warnings.iter().map(|(b, _)| b.as_str()).collect();
    assert_eq!(warned, ["Bath"], "{:?}", v3.warnings);
    assert_eq!(v3.walls.get("Bath"), Some(&WallRule::AnyWall));
    for (block, q) in [("Cabinet", 1), ("Kitchen_Small", 2), ("Toilet", 3), ("Washtable_small", 3), ("Bed_large", 3)] {
        assert_eq!(v3.walls.get(block), Some(&WallRule::Back(q)), "{block}");
    }
    for block in ["Table_Large", "Table_small", "Couch", "Reading_chair"] {
        assert!(!v3.walls.contains_key(block), "{block} is free-standing");
    }
    // The v2 model has no frames: no wall rules, so the Python parity above is unaffected.
    assert!(model().walls.is_empty());
}

#[test]
fn cabinets_fill_a_wall_all_facing_the_same_way() {
    // A closed 4 x 3 room of 1.2 m cells (no windows), one cabinet asked for: the solver starts a run where it can grow
    // and extends it along the wall to both corners, every cabinet with its back on that wall.
    let model = WfcModel::from_path(&format!("{DIR}/WFC_template_v3.json")).unwrap();
    assert_eq!(model.wall_runs, ["Cabinet"]);
    let grid: Vec<Vec<Pt2>> = (0..=4).map(|i| (0..=3).map(|j| Pt2::new(1.2 * i as f64, 1.2 * j as f64)).collect()).collect();
    for seed in 0..10 {
        let mut mesh = Quads::from_grid(&grid).to_mesh();
        let params = LayoutParams { quotas: vec![("Storage".into(), 1)], seed, ..LayoutParams::default() };
        let layout = layout_mesh(&mut mesh, &model, &params).unwrap();
        let mut normals = BTreeSet::new();
        let mut faces = Vec::new();
        for a in &layout.assemblies {
            assert_eq!(a.block_name, "Cabinet", "seed {seed}");
            let back = model.patterns[a.pattern].back_side[0].unwrap() as usize;
            let side = (back + a.rotations[0]) % 4;
            let p = mesh.face_points(layout.face_ids[a.cells[0]]).unwrap();
            let (u, v) = (p[side], p[(side + 1) % 4]);
            // outward normal of a counter-clockwise face's side, rounded to a unit axis
            normals.insert(((v.z - u.z).signum() as i32 * ((v.z - u.z).abs() > 1e-9) as i32, (u.x - v.x).signum() as i32 * ((u.x - v.x).abs() > 1e-9) as i32));
            faces.push(a.cells[0]);
        }
        assert_eq!(normals.len(), 1, "seed {seed}: cabinets face different ways: {normals:?}");
        assert!(faces.len() == 3 || faces.len() == 4, "seed {seed}: a run fills a whole wall (3 or 4 cells), got {faces:?}");
    }
}

#[test]
fn metres_give_the_same_layout() {
    // The template is in metres since 2026-12-10 (1 cell = 32 template units = 1.2 m); the fixture
    // case is in template units. Scaling the room, windows, l_tar and tolerance by 0.0375 must not
    // change the mesh or the layout.
    const S: f64 = 0.0375;
    let case = read("case.json");
    let model = WfcModel::from_path(&format!("{DIR}/WFC_template_v3.json")).unwrap();
    let units = params(&case);
    let scale = |p: &Vec<Pt2>| p.iter().map(|q| Pt2::new(q.x * S, q.z * S)).collect::<Vec<_>>();
    let metres = LayoutParams { windows: units.windows.iter().map(scale).collect(), tolerance: units.tolerance * S, ..units.clone() };
    let polygon = pts(&case["polygon"]);
    let l_tar = case["l_tar"].as_f64().unwrap();
    let (mesh_u, layout_u) = layout_domain(&polygon, l_tar, &model, &units).unwrap();
    let (mesh_m, layout_m) = layout_domain(&scale(&polygon), l_tar * S, &model, &metres).unwrap();
    assert_eq!(mesh_u.face_count(), mesh_m.face_count());
    assert_eq!(layout_u.tiles, layout_m.tiles);
    assert_eq!(layout_u.rotations, layout_m.rotations);
}

fn fixed_of(a: &floorplan_backend::layout::PlacedAssembly) -> FixedAssembly {
    FixedAssembly { pattern: a.pattern, cells: a.cells.clone(), rotations: a.rotations.clone() }
}

#[test]
fn fixed_assemblies_keep_their_cells_and_rotation() {
    let case = read("case.json");
    let model = model();
    let base = params(&case);
    let first = layout_mesh(&mut case_mesh(&case), &model, &base).unwrap();
    for a in &first.assemblies {
        for seed in 100..105 {
            let params = LayoutParams { seed, fixed: vec![fixed_of(a)], ..base.clone() };
            let mut mesh = case_mesh(&case);
            let layout = layout_mesh(&mut mesh, &model, &params).unwrap();
            let graph = FaceGraph::new(&mesh, &params.windows, params.tolerance).unwrap();
            assert_valid(&layout, &graph, &model, &params);
            assert_eq!(fixed_of(&layout.assemblies[0]), fixed_of(a), "{}", layout.status);
            assert!(layout.status.contains("(1 fixed)"), "{}", layout.status);
        }
    }
}

#[test]
fn fixed_assemblies_that_do_not_fit_are_dropped() {
    let case = read("case.json");
    let model = model();
    let base = params(&case);
    let first = layout_mesh(&mut case_mesh(&case), &model, &base).unwrap();
    let f = fixed_of(&first.assemblies[0]);
    let nowhere = FixedAssembly { cells: vec![usize::MAX; f.cells.len()], ..f.clone() };
    let params = LayoutParams { fixed: vec![f.clone(), f.clone(), nowhere], ..base.clone() };
    let mut mesh = case_mesh(&case);
    let layout = layout_mesh(&mut mesh, &model, &params).unwrap();
    let graph = FaceGraph::new(&mesh, &params.windows, params.tolerance).unwrap();
    assert_valid(&layout, &graph, &model, &params);
    assert!(layout.status.contains("(1 fixed)"), "{}", layout.status);
    let dropped = layout.boundary_errors.iter().filter(|e| e.starts_with("Fixed assembly")).count();
    assert_eq!(dropped, 2, "{:?}", layout.boundary_errors);
}

#[test]
fn fixed_assemblies_of_categories_without_a_quota_are_placed() {
    let case = read("case.json");
    let model = model();
    let base = params(&case);
    let first = layout_mesh(&mut case_mesh(&case), &model, &base).unwrap();
    let storage = first.assemblies.iter().find(|a| a.category == "Storage").unwrap();
    let params = LayoutParams { quotas: vec![("Bed_large".into(), 1)], fixed: vec![fixed_of(storage)], ..base.clone() };
    let layout = layout_mesh(&mut case_mesh(&case), &model, &params).unwrap();
    assert_eq!(fixed_of(&layout.assemblies[0]), fixed_of(storage));
    assert_eq!(layout.assemblies.iter().filter(|a| a.category == "Storage").count(), 1);
    assert!(layout.assemblies.iter().any(|a| a.category == "Bed_large"), "{}", layout.status);
}

#[test]
fn candidates_fit_next_to_the_fixed_assemblies() {
    let case = read("case.json");
    let model = WfcModel::from_path(&format!("{DIR}/WFC_template_v3.json")).unwrap();
    let base = params(&case);
    let mut mesh = case_mesh(&case);
    let first = layout_mesh(&mut mesh, &model, &base).unwrap();
    let graph = FaceGraph::new(&mesh, &base.windows, base.tolerance).unwrap();
    assert!(first.assemblies.len() > 1, "{}", first.status);
    for (k, a) in first.assemblies.iter().enumerate() {
        let others: Vec<FixedAssembly> = first.assemblies.iter().enumerate().filter(|&(j, _)| j != k).map(|(_, b)| fixed_of(b)).collect();
        let params = LayoutParams { fixed: others.clone(), ..base.clone() };
        let cands = layout_candidates(&mut case_mesh(&case), &model, &params, &[a.pattern]).unwrap();
        assert!(cands.iter().any(|c| fixed_of(c) == fixed_of(a)), "{} not among its own candidates", a.block_name);
        for c in &cands {
            assert_eq!(c.pattern, a.pattern);
            if let Some(WallRule::Back(_)) = model.wall_rule(c.pattern) {
                assert!(c.backs.iter().any(Option::is_some), "{} off the wall: {:?}", c.block_name, c.cells);
            }
            // placed there next to the others, it is kept as it is and the layout is valid
            let mut fixed = others.clone();
            fixed.push(fixed_of(c));
            let p = LayoutParams { fixed, max_attempts: 1, ..base.clone() };
            let l = layout_mesh(&mut case_mesh(&case), &model, &p).unwrap();
            // the rules only: wall runs (v3 cabinets) grow past their quota
            assert_valid(&l, &graph, &model, &LayoutParams { quotas: Vec::new(), ..p.clone() });
            assert!(!l.boundary_errors.iter().any(|e| e.starts_with("Fixed assembly")), "{:?}", l.boundary_errors);
            assert_eq!(fixed_of(&l.assemblies[others.len()]), fixed_of(c));
        }
    }
}
