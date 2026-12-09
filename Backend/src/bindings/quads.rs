use crate::topology::ops::{QuadMeshOps, TopologyOps};
use opengeometry::geometry::poly2d::Pt2;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::{BTreeMap, HashMap};

use crate::quads::extract::extract_boundaries_raw;
use crate::quads::partition::{Partition, PartitionEdge, PartitionParams, StraightenParams};

type PyMesh = (Vec<[f64; 2]>, Vec<[usize; 4]>);
/// (vertices, edges as (vertex ids, face a, face b), loops {face: [loops]}, outside, failed, merged)
type PyPartition = (
    Vec<[f64; 2]>,
    Vec<(Vec<usize>, usize, usize)>,
    BTreeMap<usize, Vec<Vec<usize>>>,
    usize,
    Vec<usize>,
    BTreeMap<usize, usize>,
);

/// Indexed (vertices / inv_scale, quads) of a quad mesh.
fn mesh_to_py(mesh: &crate::quads::types::QuadMesh, inv_scale: f64) -> PyMesh {
    let vertex_ids = mesh.vertex_ids();
    let index: HashMap<_, _> = vertex_ids.iter().enumerate().map(|(i, &id)| (id, i)).collect();
    let vertices = vertex_ids
        .iter()
        .map(|&id| {
            let p = mesh.point(id).unwrap();
            [p.x * inv_scale, p.z * inv_scale]
        })
        .collect();
    let faces = mesh
        .faces()
        .map(|(_, q)| q.iter().map(|id| index[id]).collect::<Vec<_>>().try_into().unwrap())
        .collect();
    (vertices, faces)
}

fn partition_to_py(p: Partition) -> PyPartition {
    let edges = p.edges.into_iter().map(|e| (e.verts, e.faces[0], e.faces[1])).collect();
    (p.vertices, edges, p.loops, p.outside, p.failed, p.merged)
}

fn partition_from_py(
    vertices: Vec<[f64; 2]>,
    edges: Vec<(Vec<usize>, usize, usize)>,
    outside: usize,
    merged: Option<BTreeMap<usize, usize>>,
) -> PyResult<Partition> {
    let n = vertices.len();
    let edges = edges
        .into_iter()
        .map(|(verts, a, b)| {
            if verts.len() < 2 || verts.iter().any(|&v| v >= n) {
                return Err(PyValueError::new_err("every edge needs 2+ valid vertex indices"));
            }
            Ok(PartitionEdge { verts, faces: [a.min(b), a.max(b)] })
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(Partition::new(vertices, edges, outside, merged.unwrap_or_default()))
}

/// Trace the boundaries of PyTorch-contiguous (B, N, H, W) uint8 channel masks at `edge_ptr`.
/// Returns (polylines of [row, col], [[edge index, channel], ...] with two rows per edge).
#[pyfunction]
#[pyo3(signature = (edge_ptr, b, n, h, w, smoothing=2.0))]
pub fn extract_boundaries(edge_ptr: usize, b: usize, n: usize, h: usize, w: usize, smoothing: f64) -> PyResult<(Vec<Vec<[i32; 2]>>, Vec<[i64; 2]>)> {
    if b == 0 {
        return Err(PyValueError::new_err("B must be > 0"));
    }
    if n == 0 {
        return Err(PyValueError::new_err("N must be > 0"));
    }
    if n > 256 {
        return Err(PyValueError::new_err("N must be <= 256"));
    }
    if h == 0 || w == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    if edge_ptr == 0 {
        return Err(PyValueError::new_err("edge_ptr is null"));
    }
    if !smoothing.is_finite() || smoothing < 0.0 {
        return Err(PyValueError::new_err("smoothing must be finite and >= 0"));
    }
    Ok(unsafe { extract_boundaries_raw(edge_ptr as *const u8, b, n, h, w, smoothing) })
}

/// Joint SDF -> partition: `sdf_ptr` points to k contiguous float32 (r, r) SDF grids (row i, col j at
/// (x, y) = (j, i) / (r - 1)), `domain_ptr` optionally to one float32 (r, r) domain SDF (0 = union of
/// the spaces). Returns (vertices, edges, loops, outside, failed, merged); see quads::partition.
#[pyfunction]
#[pyo3(signature = (sdf_ptr, k, r, domain_ptr=0, smoothing=1.0, refine=true, max_move=1.0, simplify=1.5, sharpen=4.0, min_width=3.0))]
#[allow(clippy::too_many_arguments)]
pub fn sdf_partition(
    sdf_ptr: usize,
    k: usize,
    r: usize,
    domain_ptr: usize,
    smoothing: f64,
    refine: bool,
    max_move: f64,
    simplify: f64,
    sharpen: f64,
    min_width: f64,
) -> PyResult<PyPartition> {
    if sdf_ptr == 0 {
        return Err(PyValueError::new_err("sdf_ptr is null"));
    }
    if k == 0 || k > 255 {
        return Err(PyValueError::new_err("k must be in 1..=255"));
    }
    if r < 3 {
        return Err(PyValueError::new_err("r must be >= 3"));
    }
    let rr = r * r;
    let sdfs: Vec<f64> = unsafe { std::slice::from_raw_parts(sdf_ptr as *const f32, k * rr) }.iter().map(|&v| v as f64).collect();
    let domain: Option<Vec<f64>> = (domain_ptr != 0)
        .then(|| unsafe { std::slice::from_raw_parts(domain_ptr as *const f32, rr) }.iter().map(|&v| v as f64).collect());
    let params = PartitionParams { smoothing, refine, max_move, simplify, sharpen, min_width };
    Ok(partition_to_py(Partition::from_sdfs(&sdfs, k, r, domain.as_deref(), &params)))
}

/// Straighten a partition (vertices, edges as (vertex ids, face a, face b), outside) into straight
/// sections; shared vertices move once, so all faces stay conforming. `domain`: optional outer
/// polygon whose edges wall sections snap onto; with `exact_walls` the wall boundaries are replaced
/// by the exact domain outline (the partition then covers exactly the domain). Angles in radians. Returns the same tuple as
/// `sdf_partition`. Optional (off by default): `kink_angle` (one threshold: bends below it are straightened -- it sets
/// theta_normal, theta_merge and the chain angle), chains through junctions (`chain_tol`, `through_weight`), the
/// 90-degree frame (`theta90`, `ext`) and short off-frame sections (`collapse`); see `StraightenParams`.
#[pyfunction]
#[pyo3(signature = (vertices, edges, outside, merged=None, domain=None, theta_normal=0.3490658503988659, theta_merge=0.3490658503988659, lth=0.006, reg=0.01, max_move=0.02, wall_weight=4.0, snap_tol=0.01, exact_walls=false, kink_angle=None, chain_tol=0.0, through_weight=1.0, theta90=0.0, ext=0.0, collapse=0.0))]
#[allow(clippy::too_many_arguments)]
pub fn straighten_partition(
    vertices: Vec<[f64; 2]>,
    edges: Vec<(Vec<usize>, usize, usize)>,
    outside: usize,
    merged: Option<BTreeMap<usize, usize>>,
    domain: Option<Vec<[f64; 2]>>,
    theta_normal: f64,
    theta_merge: f64,
    lth: f64,
    reg: f64,
    max_move: f64,
    wall_weight: f64,
    snap_tol: f64,
    exact_walls: bool,
    kink_angle: Option<f64>,
    chain_tol: f64,
    through_weight: f64,
    theta90: f64,
    ext: f64,
    collapse: f64,
) -> PyResult<PyPartition> {
    let part = partition_from_py(vertices, edges, outside, merged)?;
    let mut params = StraightenParams {
        theta_normal,
        theta_merge,
        lth,
        reg,
        max_move,
        wall_weight,
        snap_tol,
        exact_walls,
        chain_theta: 0.0,
        chain_tol,
        through_weight,
        theta90,
        ext,
        collapse,
    };
    if let Some(k) = kink_angle {
        params = params.with_kink_angle(k);
    }
    Ok(partition_to_py(part.straighten(domain.as_deref(), &params)))
}

/// Quad mesh over a partition's faces (conforming across shared boundaries). Coordinates are
/// multiplied by `scale` for meshing (`l_tar`, `weld_tol` in scaled units) and the mesh is returned
/// in the partition's units. Returns (vertices, quads) like `mesh_domain`.
#[pyfunction]
#[pyo3(signature = (vertices, edges, outside, scale=1.0, l_tar=30.0, weld_tol=0.0))]
pub fn mesh_partition(
    vertices: Vec<[f64; 2]>,
    edges: Vec<(Vec<usize>, usize, usize)>,
    outside: usize,
    scale: f64,
    l_tar: f64,
    weld_tol: f64,
) -> PyResult<PyMesh> {
    if !(scale.is_finite() && scale > 0.0) {
        return Err(PyValueError::new_err("scale must be finite and > 0"));
    }
    let part = partition_from_py(vertices, edges, outside, None)?;
    let mesh = crate::quads::quad_mesh_from_partition(&part, scale, l_tar, weld_tol)
        .map_err(|err| PyValueError::new_err(err.to_string()))?;
    Ok(mesh_to_py(&mesh, 1.0 / scale))
}

/// Return segmented regions as rings of `[x, y]` points (outer ring first, then holes).
#[pyfunction]
#[pyo3(signature = (outer, field_samples=None))]
pub fn segment_domain(
    outer: Vec<[f64; 2]>,
    field_samples: Option<Vec<[f64; 4]>>,
) -> PyResult<Vec<Vec<Vec<[f64; 2]>>>> {
    let points: Vec<_> = outer.into_iter().map(|[x, y]| Pt2::new(x, y)).collect();
    let regions = crate::quads::segment_domain(&points, field_samples.as_deref())
        .map_err(|err| PyValueError::new_err(err.to_string()))?;
    Ok(regions
        .into_iter()
        .map(|region| {
            std::iter::once(region.outer)
                .chain(region.holes)
                .map(|ring| ring.into_iter().map(|p| [p.x, p.z]).collect())
                .collect()
        })
        .collect())
}

/// Build a quad mesh with optional `[x, y, cos(4*theta), sin(4*theta)]` field samples.
/// Samples are interpolated with Gaussian distance weights; the bandwidth is
/// `sqrt(domain_area / sample_count)` and weights are truncated beyond 3 sigma.
#[pyfunction]
#[pyo3(signature = (outer, holes=None, l_tar=30.0, field_samples=None))]
pub fn mesh_domain(
    outer: Vec<[f64; 2]>,
    holes: Option<Vec<Vec<[f64; 2]>>>,
    l_tar: f64,
    field_samples: Option<Vec<[f64; 4]>>,
) -> PyResult<PyMesh> {
    if holes.as_ref().is_some_and(|h| !h.is_empty()) {
        return Err(PyValueError::new_err(
            "the parity pipeline currently accepts an exterior ring only",
        ));
    }
    let outer: Vec<_> = outer.into_iter().map(|[x, y]| Pt2::new(x, y)).collect();
    let mesh = crate::quads::quad_mesh_from_coords(&outer, l_tar, field_samples.as_deref())
        .map_err(|err| PyValueError::new_err(err.to_string()))?;
    Ok(mesh_to_py(&mesh, 1.0))
}

/// Build a quad mesh from regions that already tile `outer` (skips segmentation).
/// Returns the same `(vertices, faces)` layout as `mesh_domain`.
#[pyfunction]
#[pyo3(signature = (outer, regions, l_tar=30.0))]
pub fn mesh_regions(
    outer: Vec<[f64; 2]>,
    regions: Vec<Vec<[f64; 2]>>,
    l_tar: f64,
) -> PyResult<PyMesh> {
    let to_pts = |ring: Vec<[f64; 2]>| ring.into_iter().map(|[x, y]| Pt2::new(x, y)).collect::<Vec<_>>();
    let outer = to_pts(outer);
    let regions: Vec<_> = regions.into_iter().map(to_pts).collect();
    let mesh = crate::quads::quad_mesh_from_regions(&outer, &regions, l_tar)
        .map_err(|err| PyValueError::new_err(err.to_string()))?;
    Ok(mesh_to_py(&mesh, 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quads::quad_mesh_from_coords;

    #[test]
    fn mesh_domain_binding_preserves_indexed_geometry_output() {
        let outer = vec![[0.0, 0.0], [120.0, 0.0], [120.0, 80.0], [0.0, 80.0]];
        let actual = mesh_domain(outer.clone(), None, 30.0, None).unwrap();

        // Rebuild the former binding conversion directly from the backing
        // topology, independently of the TopologyOps iterator methods.
        let points: Vec<_> = outer.into_iter().map(|[x, y]| Pt2::new(x, y)).collect();
        let mesh = quad_mesh_from_coords(&points, 30.0, None).unwrap();
        let ids: Vec<_> = mesh.topology().vert_ids();
        let index: HashMap<_, _> = ids.iter().enumerate().map(|(i, &id)| (id, i)).collect();
        let expected_vertices = ids
            .iter()
            .map(|&id| {
                let p = mesh.topology().vert(id).unwrap().coords;
                [p.x, p.z]
            })
            .collect::<Vec<_>>();
        let expected_faces = mesh
            .topology()
            .face_ids()
            .iter()
            .map(|&id| {
                mesh.topology()
                    .face_vert_ids(id)
                    .unwrap()
                    .iter()
                    .map(|vertex| index[vertex])
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap()
            })
            .collect::<Vec<[usize; 4]>>();

        assert_eq!(actual, (expected_vertices, expected_faces));
    }
}
