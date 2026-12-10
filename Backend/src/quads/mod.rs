pub mod conform;
pub mod douglas_peucker;
pub mod extract;
pub mod geom;
pub mod layout;
pub mod mesh;
pub mod partition;
pub mod polyline;
pub mod segment;
pub mod simplify;
pub mod types;
mod union_find;

use crate::base_types::Id;
use crate::topology::ops::QuadMeshOps;
use opengeometry::geometry::poly2d::{Pt2, dedupe_ring, self_intersects2, signed_area2};

use self::mesh::Quads;
use self::types::{EPS, PipelineTrace, QParams, QuadMesh, Region, SegmentParams};

#[derive(Debug)]
pub enum MeshError {
    TooFewVertices,
    NonFiniteCoordinate,
    DegenerateRing,
    SelfIntersectingRing,
    InvalidTargetLength,
    InvalidFieldSamples(String),
    UnsupportedHoles,
    Pipeline(String),
}

impl std::fmt::Display for MeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TooFewVertices => "coords must define at least three distinct vertices",
            Self::NonFiniteCoordinate => "coordinates must be finite",
            Self::DegenerateRing => "polygon ring has zero area",
            Self::SelfIntersectingRing => "polygon ring self-intersects",
            Self::InvalidTargetLength => "l_tar must be finite and greater than zero",
            Self::InvalidFieldSamples(message) => message,
            Self::UnsupportedHoles => "the parity pipeline currently accepts an exterior ring only",
            Self::Pipeline(message) => message,
        })
    }
}

impl std::error::Error for MeshError {}

/// Validate the input ring and return it as a counter-clockwise region.
fn input_region(coords: &[Pt2]) -> Result<Region, MeshError> {
    if coords.iter().any(|p| !p.x.is_finite() || !p.z.is_finite()) {
        return Err(MeshError::NonFiniteCoordinate);
    }
    let tol = EPS * polyline::diagonal(coords);
    let mut ring = dedupe_ring(coords, tol);
    if ring.len() < 3 {
        return Err(MeshError::TooFewVertices);
    }
    if signed_area2(&ring).abs() < tol * tol {
        return Err(MeshError::DegenerateRing);
    }
    if self_intersects2(&ring, tol) {
        return Err(MeshError::SelfIntersectingRing);
    }
    if signed_area2(&ring) < 0.0 {
        ring[1..].reverse();
    }
    Ok(Region::simple(ring))
}

/// Segment a polygon into regions without building quadrilateral patches.
pub fn segment_domain(
    coords: &[Pt2],
    field_samples: Option<&[[f64; 4]]>,
) -> Result<Vec<Region>, MeshError> {
    segment::segment_domain(input_region(coords)?, &SegmentParams::default(), field_samples)
        .map_err(MeshError::InvalidFieldSamples)
}

struct Stages {
    regions: Vec<Region>,
    patches: Vec<types::Patch>,
    initial: Quads,
    mesh: Quads,
}

fn run_pipeline(
    coords: &[Pt2],
    l_tar: f64,
    field_samples: Option<&[[f64; 4]]>,
) -> Result<Stages, MeshError> {
    if !l_tar.is_finite() || l_tar <= 0.0 {
        return Err(MeshError::InvalidTargetLength);
    }
    let domain = input_region(coords)?;
    let tol = EPS * domain.scale();
    let params = QParams {
        l_tar,
        ..QParams::default()
    };
    let regions = segment::segment_domain(domain.clone(), &SegmentParams::default(), field_samples)
        .map_err(MeshError::InvalidFieldSamples)?;
    let patches = layout::build_layout(&regions, &params, tol);
    let patches = conform::remove_tjunctions(patches, &params, tol);
    let patches = conform::refine_bad_patches(patches, &params, tol);
    let counts = conform::choose_counts(&patches, &params, tol);
    let initial = conform::mesh_layout(&patches, &counts, tol);
    let mesh = simplify::simplify(initial.clone(), &domain, &params, tol);
    Ok(Stages {
        regions,
        patches,
        initial,
        mesh,
    })
}

/// Mesh a domain that is already split into regions: skips `segment_domain` and runs
/// layout -> conform -> mesh -> simplify on the given regions. `outer` is the whole domain
/// (used for simplification); the regions should tile it.
pub fn quad_mesh_from_regions(
    outer: &[Pt2],
    regions: &[Vec<Pt2>],
    l_tar: f64,
) -> Result<QuadMesh, MeshError> {
    quad_mesh_from_regions_with_walls(outer, regions, &[], l_tar)
}

/// `quad_mesh_from_regions` whose simplification keeps `walls` (closed rings, e.g. rooms that
/// `regions` subdivide): their sides inside the domain stay on mesh edges, their corners stay mesh
/// vertices. Without walls only the outer boundary is kept and region boundaries may move.
pub fn quad_mesh_from_regions_with_walls(
    outer: &[Pt2],
    regions: &[Vec<Pt2>],
    walls: &[Vec<Pt2>],
    l_tar: f64,
) -> Result<QuadMesh, MeshError> {
    if !l_tar.is_finite() || l_tar <= 0.0 {
        return Err(MeshError::InvalidTargetLength);
    }
    if regions.is_empty() {
        return Err(MeshError::Pipeline("regions must not be empty".to_string()));
    }
    let domain = input_region(outer)?;
    let regions = regions
        .iter()
        .map(|ring| input_region(ring))
        .collect::<Result<Vec<_>, _>>()?;
    let tol = EPS * domain.scale();
    let qparams = QParams {
        l_tar,
        ..QParams::default()
    };
    let patches = layout::build_layout(&regions, &qparams, tol);
    let patches = conform::remove_tjunctions(patches, &qparams, tol);
    let patches = conform::refine_bad_patches(patches, &qparams, tol);
    let counts = conform::choose_counts(&patches, &qparams, tol);
    let initial = conform::mesh_layout(&patches, &counts, tol);
    Ok(simplify::simplify_with_walls(initial, &domain, walls, &qparams, tol).to_mesh())
}

/// Number of reflex corners (interior angle > pi + tol) of a ring in either orientation.
fn n_reflex(ring: &[Pt2], tol: f64) -> usize {
    let n = ring.len();
    let ccw = signed_area2(ring) > 0.0;
    (0..n)
        .filter(|&i| {
            let (p, a, b) = (ring[i], ring[(i + n - 1) % n], ring[(i + 1) % n]);
            let (a, b) = if ccw { (a, b) } else { (b, a) };
            let ang = ((a.z - p.z).atan2(a.x - p.x) - (b.z - p.z).atan2(b.x - p.x)).rem_euclid(std::f64::consts::TAU);
            ang > std::f64::consts::PI + tol
        })
        .count()
}

/// Merge region vertices closer than `tol`, consistently over all regions (vertices on the outer
/// boundary are taken first, so they only merge with each other and never move off it): tiny
/// edges / steps disappear while shared edges stay identical. Drops repeats, spikes and rings that
/// become degenerate.
pub fn weld_regions(regions: &[Vec<Pt2>], outer: &[Pt2], tol: f64) -> Vec<Vec<Pt2>> {
    if tol <= 0.0 {
        return regions.to_vec();
    }
    let mut reps: Vec<Pt2> = outer.to_vec();
    let snap = |p: Pt2, reps: &mut Vec<Pt2>| -> Pt2 {
        let best = reps
            .iter()
            .map(|&q| polyline::distance(p, q))
            .enumerate()
            .min_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        match best {
            Some((j, d)) if d < tol => reps[j],
            _ => {
                reps.push(p);
                p
            }
        }
    };
    let n = outer.len();
    let on_boundary = |p: Pt2| (0..n).any(|i| polyline::point_segment_distance(p, outer[i], outer[(i + 1) % n]) < 1e-6 * tol);
    for r in regions {
        for &p in r {
            if on_boundary(p) {
                snap(p, &mut reps);
            }
        }
    }
    let same = |a: Pt2, b: Pt2| a.x == b.x && a.z == b.z;
    let mut out = Vec::new();
    for r in regions {
        let mut q: Vec<Pt2> = r.iter().map(|&p| snap(p, &mut reps)).collect();
        'clean: while q.len() >= 3 {
            for i in 0..q.len() {
                let m = q.len();
                let (a, b, c) = (q[(i + m - 1) % m], q[i], q[(i + 1) % m]);
                if same(a, b) || same(a, c) {
                    q.remove(i);
                    continue 'clean;
                }
            }
            break;
        }
        if q.len() >= 3 && signed_area2(&q).abs() > tol * tol {
            out.push(q);
        }
    }
    out
}

/// Regions with reflex corners are split by `segment_domain` (the patch layout needs regions
/// without reflex corners); regions that cannot be segmented are kept as they are.
pub fn finish_regions(regions: Vec<Vec<Pt2>>) -> Vec<Vec<Pt2>> {
    let tol = 15f64.to_radians();
    regions
        .into_iter()
        .flat_map(|r| {
            if n_reflex(&r, tol) == 0 {
                return vec![r];
            }
            match segment_domain(&r, None) {
                Ok(parts) => parts.into_iter().map(|g| g.outer).collect(),
                Err(_) => vec![r],
            }
        })
        .collect()
}

/// Quad mesh of a partition (e.g. from `Partition::from_sdfs` + `straighten`): its faces become the
/// regions and its outer boundary the domain. Coordinates are multiplied by `scale` before meshing
/// (`l_tar` and `weld_tol` are in scaled units); the mesh is returned in scaled units. Pipeline:
/// weld (tol) -> split regions with reflex corners (`finish_regions`) -> weld -> `quad_mesh_from_regions`,
/// with the faces' boundaries kept as walls (the mesh has edges along every boundary between two faces).
pub fn quad_mesh_from_partition(
    part: &partition::Partition,
    scale: f64,
    l_tar: f64,
    weld_tol: f64,
) -> Result<QuadMesh, MeshError> {
    let to_pts = |ring: &[[f64; 2]]| ring.iter().map(|p| Pt2::new(p[0] * scale, p[1] * scale)).collect::<Vec<_>>();
    let outer = to_pts(
        &part
            .domain_polygon()
            .ok_or_else(|| MeshError::Pipeline("partition has no outer boundary".to_string()))?,
    );
    let regions: Vec<_> = part.polygons().iter().map(|(_, p)| to_pts(p)).collect();
    let walls = weld_regions(&regions, &outer, weld_tol);
    let regions = weld_regions(&finish_regions(walls.clone()), &outer, weld_tol);
    quad_mesh_from_regions_with_walls(&outer, &regions, &walls, l_tar)
}

/// Run the full pipeline, keeping every intermediate stage.
pub fn quad_pipeline(
    coords: &[Pt2],
    l_tar: f64,
    field_samples: Option<&[[f64; 4]]>,
) -> Result<PipelineTrace, MeshError> {
    let stages = run_pipeline(coords, l_tar, field_samples)?;
    Ok(PipelineTrace {
        regions: stages.regions,
        patches: stages.patches,
        initial: stages.initial.to_mesh(),
        mesh: stages.mesh.to_mesh(),
    })
}

/// Mesh a polygon with quads of roughly `l_tar` edge length.
pub fn quad_mesh_from_coords(
    coords: &[Pt2],
    l_tar: f64,
    field_samples: Option<&[[f64; 4]]>,
) -> Result<QuadMesh, MeshError> {
    Ok(run_pipeline(coords, l_tar, field_samples)?.mesh.to_mesh())
}

/// Mesh an exterior ring with the default target length.
pub fn mesh_domain(outer: &[Pt2], holes: &[Vec<Pt2>]) -> Result<QuadMesh, MeshError> {
    if !holes.is_empty() {
        return Err(MeshError::UnsupportedHoles);
    }
    quad_mesh_from_coords(outer, QParams::default().l_tar, None)
}

pub fn signed_quad_area(mesh: &QuadMesh, q: [Id; 4]) -> f64 {
    (0..4)
        .map(|i| {
            let a = mesh.point(q[i]).unwrap();
            let b = mesh.point(q[(i + 1) % 4]).unwrap();
            a.x * b.z - b.x * a.z
        })
        .sum::<f64>()
        * 0.5
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::ops::TopologyOps;

    #[test]
    fn mesh_from_regions_covers_two_rectangles() {
        let pts = |v: &[[f64; 2]]| v.iter().map(|&[x, y]| Pt2::new(x, y)).collect::<Vec<_>>();
        let outer = pts(&[[0.0, 0.0], [120.0, 0.0], [120.0, 80.0], [0.0, 80.0]]);
        let regions = vec![
            pts(&[[0.0, 0.0], [60.0, 0.0], [60.0, 80.0], [0.0, 80.0]]),
            pts(&[[60.0, 0.0], [120.0, 0.0], [120.0, 80.0], [60.0, 80.0]]),
        ];
        let mesh = quad_mesh_from_regions(&outer, &regions, 20.0).unwrap();
        let area: f64 = mesh.faces().map(|(_, q)| signed_quad_area(&mesh, q.to_vec().try_into().unwrap()).abs()).sum();
        assert!(mesh.faces().count() > 0);
        assert!((area - 9600.0).abs() < 1e-6 * 9600.0, "area {area}");
    }
}
