# Assembly layout ("Gridification")

This module places furniture assemblies (a bed with side tables, a kitchen run, a toilet with its
clearance, ...) on the quad mesh of a room. It learns where assemblies may go from one hand-made
sample layout, and it is a Rust port of the Grasshopper workflow in `Gridification.gh`.

```
room polygon ──► quad mesh ──► face graph ──► placements ──► solver ──► tiles per face
 (+ windows)    (quads::)      graph.rs      placements.rs  solver.rs   + assemblies
                                    ▲              ▲             ▲
                                    └──── trained model (WFC_template_v3.json) ────┘
                                          written by the TRAINING_v3 Grasshopper node
```

- [Concepts](#concepts)
- [Units and grid size](#units-and-grid-size)
- [Training (Grasshopper)](#training-grasshopper)
- [Model file format](#model-file-format)
- [Toon assets](#toon-assets)
- [Rust API](#rust-api)
- [How the solver works](#how-the-solver-works)
- [Changes from the Python solver](#changes-from-the-python-solver)
- [Tests and fixtures](#tests-and-fixtures)
- [Status](#status)

## Concepts

| Term | Meaning |
|---|---|
| **Face** | One quad of the room mesh. Every face holds one tile. |
| **Tile** | What is on a face: `Bed_top`, `Cabinet`, `Free` (clearance), `Empty`, ... |
| **Assembly / pattern** | A connected group of tiles that is placed as a whole, such as the 6 bed tiles. Each pattern belongs to one block (`block_name`) and one category. |
| **Category** | What quotas count, such as `Bed_large`, `Storage` or `Reading_spot`. Several patterns and blocks can share one category. |
| **Quota** | How many assemblies of each category to place, for example `{"Bed_large": 1, "Storage": 3}`. Their order is the priority. |
| **Side** | Side `i` of a face is the edge from vertex `i` to `i + 1` (`AB`, `BC`, `CD`, `DA`). All faces wind counter-clockwise. |
| **Rotation** | A cell placed with rotation `r` puts pattern side `s` on face side `(s + r) % 4`. |
| **Closed / open side** | A boundary side is *open* when a window polyline passes within `tolerance` of its midpoint, otherwise *closed*. Interior sides are neither. |
| **Transitions** | How often two tiles touched across an edge (edge transitions) or at a corner only (diagonal transitions) in the sample. A contact the sample never had is not allowed. |
| **Diagonal limits** | The most corner neighbours of tile `b` that any face of tile `a` had in the sample. |
| **Boundary signature** | The `(closed, open)` side counts a tile was seen with. |

`Free` is a normal tile with no furniture, such as the clearance in front of a toilet. Like `Empty`,
it counts as "nothing here" in the post-solve diagonal check.

## Units and grid size

Everything is in **metres**, and one furniture cell is **1.2 m**.

- **Template.** `Interior.3dm` (the training sample, the block definitions and the rooms) was
  rescaled on 2026-12-10. It was drawn at 32 template units per cell. Geometry was scaled by
  0.0375 (32 units = 1.2 m) and the document set to metres. Block instances keep their position
  and rotation; only the definitions were scaled. Scaled heights: table top 0.70 m, kitchen counter
  0.92 m, tall kitchen unit 2.03 m, bed 2.0 × 2.0 m.
- **Model file.** The model records `"units": "m"` and `"cell_size": 1.2`, the sample's median edge
  length. All geometry in it (asset meshes, control points, frame points) is in those units.
- **Room mesh.** The toon meshes are never scaled, so the room grid has to match the cell size.
  Aim for actual edges of about **1.15–1.3 m**:
  - smaller cells make furniture spill into its neighbours and the walls;
  - larger cells leave gaps around kitchen runs and baths.
- **`l_tar`.** It is only a target: the mesher divides each room side into a whole number of
  cells. Check the median edge length of the result, not `l_tar`. `Gridification.gh` uses
  `l_tar = 1.3125` (the old 35 units). On the fixture room it gives 21 faces with edges
  1.06–1.36 m (median 1.26 m).
- **Tolerances.** The solver tolerance is in metres too: `LayoutParams::default()` uses 1 mm. The
  training nodes use 0.00375 m, the old 0.1 template units.

## Training (Grasshopper)

Training runs in Grasshopper, not in Rust. The `TRAINING_v3` component in `Gridification.gh`
runs [`wfc_training_v3.py`](../../../Grasshopper%20Plugin/Scripts/wfc_training_v3.py).

**Preparing a sample**, in the Rhino document (`Interior.3dm`):

1. Model a quad mesh of sample rooms (the `sampleMesh` input). Draw window curves along its edges
   (`WindowLines`: every curve on the `Windows` layer). Doors are openings too: draw them the same
   way. Name them `Door` (and give them the user text `WFC_Opening = door`) so they can be told
   apart later. The model does not distinguish doors from windows; both are **open** sides. At
   layout time, pass doors in `LayoutParams::windows`.
2. Place block instances on it. Each block definition holds:
   - its geometry (Breps, extrusions or meshes);
   - one point object per cell, with user text `WFC_Type = <tile name>`. A point must land inside
     the sample face that the cell covers.
3. Give every block instance the user text `WFC_Cat = <category>`.
4. Faces without a block point are `Empty`. The sample needs at least one of them.
5. Put every block against the walls it belongs on. A side is **closed** (a wall) only where
   the mesh edge is naked and not on a window. Training uses the mesh topology, which joins
   vertices that are exactly coincident. So to put a wall between two rooms in one sample mesh,
   pull one room's vertices on the shared edge about 1 cm away. Keep cells square: at an inside
   corner, move the vertex 1 cm along both axes. The two bedrooms in `Interior.3dm` are split
   from the living room this way, so the wardrobe backs are walls.
   `cabinets_are_trained_with_their_back_to_a_wall` in the tests checks this for cabinets.

**Inputs**, the same as the old `TRAINING` node: `sampleMesh`, `JSONPath`, `Train`,
`modulePoints` and `moduleTypes` (one branch per block instance), `blockNames`, `blockCategories`,
`types`, `Tolerance` and `WindowLines`. The node finds each branch's block instance in the
document by matching the transformed `WFC_Type` points, so it needs no extra inputs.

**Output:** `<JSONPath>_v3.json`, for example `Templates/WFC_template_v3.json`. The version 2
file at `JSONPath` is never overwritten.

**What is learned:**
- Each sample block becomes a pattern. Its cells come in a canonical order: breadth-first from
  the root that gives the smallest JSON. Each cell keeps its closed and open sides, and `links`
  record which cell sides touch. Identical patterns are merged, and `count` records how many there
  were.
- Edge transitions, diagonal transitions, diagonal limits and boundary signatures are counted over
  the whole sample.
- Version 3 also writes the toon asset per block and the frames per pattern (described below).

## Model file format

JSON, `"version": 3`. The Rust loader also accepts version 2, which is the same without
`assets` and `frames`.

```jsonc
{
  "version": 3,
  "units": "m",                      // units of all geometry below
  "cell_size": 1.2,                  // median edge length of the training sample
  "direction_convention": ["AB", "BC", "CD", "DA"],
  "diagonal_convention": "shared_topology_vertex_without_shared_edge",
  "sample_faces": 178,
  "tiles": { "Cabinet": { "frequency": 8 }, "Empty": { "frequency": 94 }, ... },
  "transitions":          { "Cabinet": { "Cabinet": 5, "Empty": 14, ... }, ... },  // edge contacts
  "diagonal_transitions": { ... },                                             // corner contacts
  "diagonal_limits":      { "Cabinet": { "Cabinet": 0, ... }, ... },           // max corner neighbours
  "limits":               { ... },                     // max edge neighbours (not used by the solver)
  "boundaries":           { "closed": { "0": { ... } }, "open": { ... } },    // stats only
  "boundary_signatures":  { "Cabinet": [[0, 0], [1, 0], [2, 0]], ... },        // allowed (closed, open)
  "patterns": [
    {
      "block_name": "Toilet",
      "category": "Toilet",
      "count": 1,
      "cells": [ { "tile": "Toilet", "closed": [1], "open": [] },
                 { "tile": "Free",   "closed": [],  "open": [] } ],
      "links": [ [0, 3, 1, 1] ],          // side 3 of cell 0 touches side 1 of cell 1
      "frames": [                          // v3: one per cell, block-definition coordinates
        { "tile": "Toilet", "point": [0.0082, -0.6575], "dir": [0.0, -1.0] },
        { "tile": "Free",   "point": [0.0082,  0.4648], "dir": [0.0, -1.0] }
      ]
    }
  ],
  "assets": {                              // v3: one per block
    "Toilet": {
      "mesh": { "vertices": [[x, y, z], ...], "faces": [[a, b, c, d], [a, b, c], ...],
                "colors": [[r, g, b], ...] },          // one colour per vertex
      "control_points": [ { "tile": "Toilet", "point": [x, y] }, ... ]
    }
  }
}
```

(Values from the current model; the toilet pattern is the first of its four trained variants.)

**Frames** tie a pattern to its block. For cell `k`:
- `point` is the block's `WFC_Type` point for that tile.
- `dir` is the direction of side 0 of the sample face under the cell, rotated into the block's
  own coordinates.

To place a block, find the rigid transform that sends every `point` to its target face's centre
and every `dir` to the direction of target side `r_k`. Mapped through the sample instance's own
transform, every pattern's frames land inside the right sample faces and run along their side 0.

## Toon assets

Each block's asset mesh is a simplified, flat-coloured version of the block definition geometry,
in block coordinates:

- Closed Breps and extrusions are meshed with the fewest faces: planar faces become single
  polygons, so a box has 6 faces.
- Open surfaces (backrests, shower walls) are thickened into slabs 3.75 % of a cell thick (4.5 cm) and drawn in the
  **accent** colour.
- Small solid parts (bounding box under 30 % of the block's) become a single box in the
  **detail** colour (taps, shower heads, side tables). Everything else is **base**.
- Each block has its own `(base, accent, detail)` palette (`PALETTES` in the training script).
  Points and curves are skipped.
- **Explicit colour.** A part with the user text `Toon_Color = r,g,b` (0–255) keeps its own
  shape (no box simplification, no slab offset) and takes that colour. Use it for
  details that should read from above: the kitchens use it for the countertop, cooktop,
  burners, sink, bowl and tap.

Vertices are not shared between parts, so faces render flat-shaded. All 14 current assets
together have 895 faces (Kitchen_Small 133, Kitchen_corner 159, Bed_large 66).

### Adding detail to an asset

1. In `Interior.3dm`, edit the block definition (`BlockEdit`) and model the detail as closed
   solids in metres. Keep it inside the block's footprint, and put it on top of the existing parts if it
   should show in plan.
2. Give each part the user text `Toon_Color` (for example `34,34,38` for a black cooktop).
3. Run TRAINING_v3 in `Gridification.gh` with a tolerance of `0.00375`. It rewrites
   `Templates/WFC_template_v3.json`. Then copy that file to `tests/fixtures/gridification/` and
   run `cargo test --test layout_examples`.

## Rust API

```rust
use floorplan_backend::layout::{layout_domain, layout_mesh, LayoutParams};
use floorplan_backend::layout::model::WfcModel;

let model = WfcModel::from_path("WFC_template_v3.json")?;     // parse once, reuse
let params = LayoutParams {
    windows: vec![window_polyline],                          // Vec<Vec<Pt2>>
    quotas: vec![("Bed_large".into(), 1), ("Storage".into(), 3)],  // order = priority
    seed: 5860,
    ..LayoutParams::default()   // max_attempts 1000, tolerance 1e-3, rotate true, fill false
};

// From a room polygon (meshes it with quads::quad_mesh_from_coords):
let (mesh, layout) = layout_domain(&polygon, 35.0 /* l_tar */, &model, &params)?;
// Or on an existing QuadMesh:
let layout = layout_mesh(&mut mesh, &model, &params)?;
```

`Layout` contains:
- `face_ids`, which map face index to mesh `Id`;
- `tiles` and `rotations` per face;
- `walls`: the wall (closed) sides of every face, as a bitmask;
- `assemblies`: block, category, cells, tiles, per-cell rotations, and per cell the face side the block's back
  stands against (`backs`, when it is on a wall), for snapping the drawn block to the wall;
- `status`, `boundary_errors` (unknown categories, assemblies with no valid position) and
  `constraint_errors` (quota shortfalls, and "Empty diagonal never seen" warnings).

`layout_mesh` also writes the result into the mesh:
- every face dictionary gets `wfc_tile`, `wfc_rotation` and `wfc_group` (assembly index or null);
- every boundary edge gets `wfc_open`.

The result therefore travels with the topology (`TopologyData` JSON).

**Editing by hand.** `LayoutParams::fixed` places assemblies before solving (`FixedAssembly`: pattern, cells and
rotations, as `assemblies` reports them). They count toward the quota and keep their rotation where it fits. One with
no valid position, or one that does not fit next to the fixed assemblies before it, is dropped with a boundary error.
To move or swap one assembly, fix the others and call
`layout_candidates(&mut mesh, &model, &params, &[pattern])`. It returns every position and rotation where the
pattern fits next to them, with the same face indices as `layout_mesh` gives for that mesh.

**Coordinates.** The kernel's `Pt2` is `(x, z)` with Y up. Rhino `(X, Y)` maps to `Pt2::new(X, Y)`.
`layout_mesh` makes all faces counter-clockwise first (`QuadMeshOps::orient_ccw`), which matches the
training sample. To use a mesh that came from Rhino, weld it first:
`Quads { pts, faces }.welded(tol).to_mesh()`.

**Files**

| File | Contents |
|---|---|
| `mod.rs` | `LayoutParams`, `Layout`, `layout_mesh`, `layout_candidates`, `layout_domain`, writing results to the mesh |
| `model.rs` | `WfcModel`: JSON parsing, validation, tile ids, dense transition and limit tables |
| `graph.rs` | `FaceGraph`: neighbours per face side, diagonals, closed/open sides (from `QuadMeshOps`) |
| `placements.rs` | `find_placements`: every position and rotation where a pattern fits |
| `solver.rs` | `solve`: randomised constructive search, parallel attempts |
| `rng.rs` | Seeded xoshiro256** generator (deterministic, also in wasm) |

The general quad queries the layout needs live on `QuadMeshOps` in `topology/ops.rs`:
`face_side_neighbor`, `face_vertex_neighbors`, `face_points`, `face_centroid`, `edge_points`,
`is_boundary_edge` and `orient_ccw`.

## How the solver works

1. **Face graph.** For every face side: the neighbouring face and its matching side, or, on the
   boundary, closed or open. Faces that share a vertex but no edge are diagonal neighbours.
   Quirk kept from the Python version: a face with exactly 7 faces around it is treated as closed
   on every non-window side.
2. **Placements.** For each pattern whose category has a quota, every start face and rotation is
   tried. A placement is valid when:
   - the pattern's link tree reaches distinct faces;
   - each cell's boundary sides equal the face's boundary sides (pattern-open may land on closed,
     but a window side must be open in the pattern);
   - the trained signatures are allowed;
   - every link matches;
   - a wall-bound block keeps its back to a wall (see [Wall-bound blocks](#wall-bound-blocks)).
   Identical cell sets are merged; their rotations are kept as alternatives.
3. **One attempt:**
   - Apply the fixed placements.
   - For each category in priority order, place assemblies until its quota is met or nothing
     fits. Each pick chooses a block uniformly, then one of its positions uniformly.
   - Extend every wall run along its wall while there is room (see [Wall runs](#wall-runs)).
   - With `fill`, keep placing, weighted towards under-represented categories.
   - A placement is feasible when its faces are free, every edge contact with already placed
     tiles was seen in the sample (both directions), and every diagonal contact around it was
     seen and stays within the diagonal limits.
4. **Many attempts.** Score is `(quota met, faces covered)`, or `(faces covered, quota met)` with
   `fill`.
   - Attempts run in parallel batches of 64. Attempt `i` uses random stream `(seed, i)`.
   - The best score wins; ties go to the earliest attempt.
   - Without `fill`, the search stops at the first attempt (in attempt order) that meets every
     reachable quota.
   - The result therefore depends only on the seed, not on the thread count.
5. **Result.** One of each placement's valid rotation sets is chosen at random (separate stream),
   tiles are written per face, and the post-solve checks fill `constraint_errors`.

### Wall-bound blocks

With v3 frames, the loader learns from the sample which blocks stand against a wall, and which side is their back
(`WfcModel::walls`). Each pattern's closed sides are turned into block coordinates through its frames
(`side_normal`: side `s` of a cell whose side 0 runs along `dir` faces `dir` turned by 90° · s − 90°), and instances
are weighted by `count`.

- A block is **wall-bound** when more than half of its instances touch a wall.
- **`WallRule::Back(q)`**: every wall-touching instance had a wall on block side `q` (0 = +x, 1 = +y, 2 = −x, 3 = −y).
  If several sides qualify (a block trained in a corner), the back is the one along the most cells, counted over the
  instances. A long shower's long side wins over its end. On a tie, the lowest `q` wins.
  A placement must put that side on a closed side: every cell trained with its back to a wall keeps it there, and a
  pattern trained away from the walls needs at least one cell's back on a wall (it is usually never placed).
- **`WallRule::AnyWall`**: the instances disagree. The block only has to touch a wall, and the model gets a warning
  (`WfcModel::warnings`), which `layout_mesh` copies into `boundary_errors` for blocks in the quota.

In the current model: Cabinet +y, Kitchen_Small −x (the tap side), Toilet, Washtable_small and Bed_large −y. Bath is
`AnyWall` (long side at −x twice, +x once; its mesh is symmetric in x). Tables, Couch and Reading_chair are
free-standing. The check runs per rotation set, so the rotation picked for the result always has the back on a wall.
`cabinets_are_trained_with_their_back_to_a_wall` and `v3_model_learns_a_consistent_back_for_wall_blocks` check the
sample.

### Wall runs

Blocks in `WfcModel::wall_runs` line up along a wall. These are wall-bound, single-cell blocks with a `Back` rule
that the sample shows side by side; in the current model that is only Cabinet.

- **Partners.** Two placements are partners when they sit on neighbouring faces with their backs on the same wall:
  the wall continues across side `b + 1` of the face (the neighbour's back is then its side `gs + 1`) or across side
  `b + 3` (its side `gs + 3`), and the two back sides bend by at most 20° (`MAX_RUN_BEND_DEG`).
- **Picking.** For a category with wall-run placements, the solver first picks one that continues a run already
  placed, then one that starts a run with a free partner face, and only then falls back to the usual pick.
- **Feasibility.** Two cells of the same wall-run block may only touch as partners. So a run never turns a corner
  (the sample never has two cabinets diagonal to each other either), no cabinet stands in front of another, and
  touching cabinets all face the same way.
- **Extending.** After the quotas, runs of the requested categories are extended along their walls until a corner,
  an opening, other furniture or a bend stops them. This can place more than the quota.

`cabinets_fill_a_wall_all_facing_the_same_way` checks a closed 4 × 3 room.

## Changes from the Python solver

| | Python node (`Gridification.gh`) | Rust |
|---|---|---|
| Random numbers | `random.Random(seed)`, one stream | xoshiro256**, one stream per attempt. Same seed gives the same layout in Rust, but not the layout Python gives |
| Attempts | Sequential | Parallel batches, same stop rule |
| Topology | Rhino `TopologyEdges` | Kernel `Topology` arena. Neighbours, sides and diagonals match Python face for face on the fixture |
| Locks | `ControlPoints` with `WFC_Lock`/`WFC_Tile` user text | Removed. Manually placed assemblies will replace them (planned, see Status) |
| Diagnostics | `WFC_FULL_DIAGNOSTIC` JSON | Dropped. `status` and the two error lists remain |
| Block placement | about 35 GH nodes (two-point vector, naked-edge angle) | Frame fit from `frames` (planned) |

## Tests and fixtures

```sh
cargo test --lib layout                # unit tests: rng, graph, placements
cargo test --test layout_examples      # Gridification fixture
```

`tests/fixtures/gridification/` was exported from `Gridification.gh`:

| File | Contents |
|---|---|
| `case.json` | Room polygon, window polylines, the quad mesh GH produced (`l_tar` 35), seed, tolerance, attempts. In the old template units, from before the switch to metres |
| `WFC_template.json`, `WFC_template_v3.json` | The trained models (v2 and v3) |
| `Bed.json` | Quotas (`Bed_large` 1, `Storage` 3, `Reading_spot` 1) |
| `python_diagnostic.json` | The Python solver's diagnostic output for the same case |

The fixture tests check that:
- the face graph equals Python's (closed and open sides, edge neighbours, diagonals) on all 21 faces;
- every assembly Python placed exists among the Rust placements, with the same rotations;
- seed 5860 meets the full quota, and seeds 0–19 pass an independent rules check (no overlap,
  every contact seen in the sample, diagonal limits, quota never exceeded);
- same seed gives the same layout with 1 thread or many;
- `layout_domain` produces the same 21-face mesh as Grasshopper;
- the v3 model (metres) loads with the same patterns as v2;
- scaling the room, windows, `l_tar` and tolerance by 0.0375 gives the same mesh and layout.

To refresh the fixtures after retraining, copy the new model files into the fixture folder. The
Python diagnostic can be re-exported from the solver node's `out` output.

## Status

**Done:**
- Model loading (v2 and v3).
- `QuadMeshOps` queries.
- Face graph, placements and the parallel solver.
- `layout_mesh` and `layout_domain`.
- Training v3 with toon assets and frames.
- Fixture tests.

**Planned:**
1. Frame fit in Rust: a rigid transform per placed assembly and the placed toon mesh. The Rust
   loader reads only the frame directions (for the wall rules), not the frame points or `assets`.
2. Manual placements as locks: a user-placed block is snapped to the nearest valid placement,
   fixed, and counted toward its quota. The solver already accepts fixed placements.
3. pyo3 and wasm bindings (`WfcModel`, `layout_domain`, `layout_mesh`), and stubs in
   `floorplan_backend.pyi`.
4. One Grasshopper node replacing the about 50 nodes after `THIS GEOMETRY` in `Gridification.gh`.

**Open points:**
- The "Empty diagonal never seen" check only reports. The solver could prefer attempts without it.
- rayon in wasm is untested; it may need a sequential fallback.
- `Frame` handedness (Y up, `v = n × u`) must be checked before transforms use it.
