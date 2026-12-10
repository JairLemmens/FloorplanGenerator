//! Dense, read-only view of a quad mesh's face adjacency for the solver's inner loops. All
//! connectivity comes from the arena topology (`QuadMeshOps`); this only maps face ids to indices
//! and classifies boundary sides.

use std::collections::HashMap;

use opengeometry::geometry::poly2d::Pt2;

use crate::base_types::Id;
use crate::quads::polyline::{midpoint, point_segment_distance};
use crate::quads::types::QuadMesh;
use crate::topology::ops::{QuadMeshOps, TopologyOps};

use super::LayoutError;

#[derive(Clone, Debug)]
pub struct FaceGraph {
    /// Face ids in mesh order; index `i` here is face `i` everywhere in the layout.
    pub ids: Vec<Id>,
    /// Per face and side: `(neighbour, neighbour's side)`.
    pub nbr: Vec<[Option<(usize, usize)>; 4]>,
    /// Boundary sides as bitmasks: `open` lies on a window polyline, `closed` does not.
    pub closed: Vec<u8>,
    pub open: Vec<u8>,
    /// Faces sharing a vertex but no edge, sorted.
    pub diagonal: Vec<Vec<usize>>,
}

/// A boundary edge is open when its midpoint is within `tol` of a window polyline.
fn near_window(p: Pt2, windows: &[Vec<Pt2>], tol: f64) -> bool {
    windows.iter().any(|w| match w.as_slice() {
        [single] => point_segment_distance(p, *single, *single) <= tol,
        _ => w.windows(2).any(|s| point_segment_distance(p, s[0], s[1]) <= tol),
    })
}

impl FaceGraph {
    pub fn new(mesh: &QuadMesh, windows: &[Vec<Pt2>], tol: f64) -> Result<Self, LayoutError> {
        let ids = mesh.face_ids();
        if ids.is_empty() {
            return Err(LayoutError::Mesh("missing or empty target mesh".into()));
        }
        let index: HashMap<Id, usize> = ids.iter().enumerate().map(|(i, &id)| (id, i)).collect();
        let n = ids.len();
        let mut graph = FaceGraph {
            ids: ids.clone(),
            nbr: vec![[None; 4]; n],
            closed: vec![0; n],
            open: vec![0; n],
            diagonal: vec![Vec::new(); n],
        };
        for (fi, &id) in ids.iter().enumerate() {
            let edges = mesh.face_edge_ids(id).unwrap_or(&[]);
            if edges.len() != 4 || mesh.face_vert_ids(id).map_or(0, |v| v.len()) != 4 {
                return Err(LayoutError::Mesh("target mesh must contain quads only".into()));
            }
            for (side, &edge) in edges.iter().enumerate() {
                match mesh.edge_faces(edge).len() {
                    1 => {
                        let (a, b) = mesh.edge_points(edge).ok_or_else(|| LayoutError::Mesh("invalid edge".into()))?;
                        if near_window(midpoint(a, b), windows, tol) {
                            graph.open[fi] |= 1 << side;
                        } else {
                            graph.closed[fi] |= 1 << side;
                        }
                    }
                    2 => {
                        let (other, their) = mesh.face_side_neighbor(id, side).unwrap();
                        graph.nbr[fi][side] = Some((index[&other], their));
                    }
                    _ => return Err(LayoutError::Mesh("non-manifold mesh edge detected".into())),
                }
            }
            let around: Vec<usize> = mesh.face_vertex_neighbors(id).unwrap().iter().map(|f| index[f]).collect();
            let mut diagonal: Vec<usize> = around.iter().copied()
                .filter(|&f| !graph.nbr[fi].iter().flatten().any(|&(g, _)| g == f))
                .collect();
            diagonal.sort_unstable();
            graph.diagonal[fi] = diagonal;
            // QUIRK (ported verbatim from the Grasshopper solver): a face with exactly 7 faces
            // around it is treated as fully closed, except for its window sides.
            if around.len() == 7 {
                graph.closed[fi] = 0b1111 & !graph.open[fi];
            }
        }
        Ok(graph)
    }

    pub fn len(&self) -> usize { self.ids.len() }
    pub fn is_empty(&self) -> bool { self.ids.is_empty() }

    /// Edge neighbours of face `f`.
    pub fn edge_neighbors(&self, f: usize) -> impl Iterator<Item = usize> + '_ {
        self.nbr[f].iter().flatten().map(|&(g, _)| g)
    }

    /// Number of open (window) sides over all faces.
    pub fn open_side_count(&self) -> usize {
        self.open.iter().map(|m| m.count_ones() as usize).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quads::mesh::Quads;
    use crate::quads::polyline::point;

    fn grid(nu: usize, nv: usize) -> Quads {
        let g: Vec<Vec<Pt2>> = (0..=nu).map(|i| (0..=nv).map(|j| point(i as f64, j as f64)).collect()).collect();
        Quads::from_grid(&g)
    }

    #[test]
    fn grid_neighbours_diagonals_and_boundary() {
        let mesh = grid(3, 3).to_mesh();
        let g = FaceGraph::new(&mesh, &[], 1e-6).unwrap();
        // from_grid face (i, j) has index i * 3 + j; side 0 runs along +x at y = j.
        let center = 4;
        assert_eq!(g.edge_neighbors(center).count(), 4);
        assert_eq!(g.diagonal[center], vec![0, 2, 6, 8]);
        assert_eq!(g.closed[center], 0);
        let corner = 0;
        assert_eq!(g.edge_neighbors(corner).count(), 2);
        assert_eq!(g.diagonal[corner], vec![4]);
        assert_eq!(g.closed[corner].count_ones(), 2);
        // Neighbour relation is symmetric and the reported sides point back.
        for f in 0..g.len() {
            for s in 0..4 {
                if let Some((h, hs)) = g.nbr[f][s] {
                    assert_eq!(g.nbr[h][hs], Some((f, s)));
                }
            }
        }
    }

    #[test]
    fn window_marks_boundary_side_open() {
        let mesh = grid(2, 1).to_mesh();
        // Window along the bottom edge (y = 0) of face 0 only.
        let g = FaceGraph::new(&mesh, &[vec![point(0.0, 0.0), point(1.0, 0.0)]], 1e-6).unwrap();
        assert_eq!(g.open[0], 0b0001);
        assert_eq!(g.open[1], 0);
        assert_eq!(g.open_side_count(), 1);
    }

    #[test]
    fn seven_neighbour_quirk_closes_all_sides() {
        // 3x3 grid without one corner face: the centre face has 7 faces around it.
        let mut q = grid(3, 3);
        q.faces.remove(8);
        let mesh = q.compressed().to_mesh();
        let g = FaceGraph::new(&mesh, &[], 1e-6).unwrap();
        assert_eq!(g.closed[4], 0b1111);
    }

    #[test]
    fn orient_ccw_flips_clockwise_faces() {
        let mut q = grid(1, 1);
        q.faces[0] = [q.faces[0][0], q.faces[0][3], q.faces[0][2], q.faces[0][1]];
        let mut mesh = q.to_mesh();
        mesh.orient_ccw();
        mesh.validate().unwrap();
        let id = mesh.face_ids()[0];
        let p = mesh.face_points(id).unwrap();
        let area: f64 = (0..4).map(|i| p[i].x * p[(i + 1) % 4].z - p[(i + 1) % 4].x * p[i].z).sum();
        assert!(area > 0.0);
    }
}
