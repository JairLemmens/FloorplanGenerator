"""Type stubs for the ``floorplan_backend`` pyo3 extension module."""

from typing import Any, Mapping, Optional, Sequence, TypedDict

# Input points/rings accept any 2-sequence of floats, e.g. ``(x, y)`` or ``[x, y]``.
Point2 = Sequence[float]
# ``[x, y, cos(4*theta), sin(4*theta)]``
FieldSample = Sequence[float]

def extract_boundaries(
    edge_ptr: int,
    b: int,
    n: int,
    h: int,
    w: int,
    smoothing: float = 2.0,
) -> tuple[list[list[list[int]]], list[list[int]]]:
    """Extract boundaries from a raw ``u8`` edge buffer.

    ``edge_ptr`` is the address of a contiguous buffer (must be non-null);
    ``b > 0``, ``0 < n <= 256``, ``smoothing`` finite and ``>= 0``.
    Raises ``ValueError`` on invalid arguments. Returns ``([], [])`` if ``h`` or ``w`` is 0.
    """
    ...

def segment_domain(
    outer: Sequence[Point2],
    field_samples: Optional[Sequence[FieldSample]] = None,
) -> list[list[list[list[float]]]]:
    """Segment a domain into regions.

    Each region is a list of rings of ``[x, y]`` points (outer ring first, then holes).
    """
    ...

def mesh_domain(
    outer: Sequence[Point2],
    holes: Optional[Sequence[Sequence[Point2]]] = None,
    l_tar: float = 30.0,
    field_samples: Optional[Sequence[FieldSample]] = None,
) -> tuple[list[list[float]], list[list[int]]]:
    """Build a quad mesh. Returns ``(vertices, faces)`` where faces are 4 vertex indices.

    ``holes`` must currently be ``None`` or empty (``ValueError`` otherwise).
    """
    ...

def mesh_regions(
    outer: Sequence[Point2],
    regions: Sequence[Sequence[Point2]],
    l_tar: float = 30.0,
) -> tuple[list[list[float]], list[list[int]]]:
    """Build a quad mesh from regions that already tile ``outer`` (skips ``segment_domain``).

    Returns ``(vertices, faces)`` like ``mesh_domain``.
    """
    ...

# Partition: (vertices, edges, loops, outside, failed, merged) -- edges are (vertex ids, face a, face b)
# with a < b and b == outside for the domain boundary; loops = {face: [vertex-id loops, largest first]};
# failed = faces whose boundary could not be chained; merged = {thin face: face it was merged into}.
PartitionEdge = tuple[list[int], int, int]
Partition = tuple[list[list[float]], list[PartitionEdge], dict[int, list[list[int]]], int, list[int], dict[int, int]]

def sdf_partition(
    sdf_ptr: int,
    k: int,
    r: int,
    domain_ptr: int = 0,
    smoothing: float = 1.0,
    refine: bool = True,
    max_move: float = 1.0,
    simplify: float = 1.5,
    sharpen: float = 4.0,
    min_width: float = 3.0,
) -> Partition:
    """Joint SDF -> conforming partition (one face per space, shared boundaries).

    ``sdf_ptr``: address of ``k`` contiguous float32 ``(r, r)`` SDF grids (pixel (i, j) at
    ``(j, i) / (r - 1)``); ``domain_ptr``: optional float32 ``(r, r)`` domain SDF (0 = union).
    Pixels go to the space with the lowest SDF; faces thinner than ``min_width`` pixels or whose
    boundary does not close are merged into their longest-border neighbour. Pixel parameters:
    ``smoothing`` (tracer simplification), ``max_move`` (sub-pixel refinement), ``simplify``
    (Douglas-Peucker), ``sharpen`` (max chamfer length).
    """
    ...

def straighten_partition(
    vertices: Sequence[Point2],
    edges: Sequence[PartitionEdge],
    outside: int,
    merged: Optional[Mapping[int, int]] = None,
    domain: Optional[Sequence[Point2]] = None,
    theta_normal: float = 0.3490658503988659,
    theta_merge: float = 0.3490658503988659,
    lth: float = 0.006,
    reg: float = 0.01,
    max_move: float = 0.02,
    wall_weight: float = 4.0,
    snap_tol: float = 0.01,
    exact_walls: bool = False,
    kink_angle: Optional[float] = None,
    chain_tol: float = 0.0,
    through_weight: float = 1.0,
    theta90: float = 0.0,
    ext: float = 0.0,
    collapse: float = 0.0,
) -> Partition:
    """Straighten every shared boundary into straight sections; junction vertices are shared, so
    all faces move consistently. Wall sections along an edge of ``domain`` snap onto it; with
    ``exact_walls`` the wall boundaries are replaced by the exact ``domain`` outline.

    Optional, off by default (angles in radians, lengths in coordinate units):
    ``kink_angle``: one threshold between noise and deliberate bends (sets theta_normal, theta_merge
    and the chain angle); ``chain_tol``: end sections continuing each other at a junction (angle <
    kink_angle, lines within chain_tol) share one line; ``through_weight``: weight of such a chain
    at the junctions it passes through; ``theta90``: interior lines within this angle of the plan's
    90-degree frame take the frame direction; ``ext``: snapped lines within ext of the parallel line
    through an outline vertex move onto it; ``collapse``: short off-frame interior sections are
    removed (the neighbouring lines meet instead)."""
    ...

def mesh_partition(
    vertices: Sequence[Point2],
    edges: Sequence[PartitionEdge],
    outside: int,
    scale: float = 1.0,
    l_tar: float = 30.0,
    weld_tol: float = 0.0,
) -> tuple[list[list[float]], list[list[int]]]:
    """Conforming quad mesh over a partition's faces (weld -> split reflex faces -> mesh_regions).

    Coordinates are multiplied by ``scale`` for meshing (``l_tar``/``weld_tol`` in scaled units);
    vertices are returned in the partition's units.
    """
    ...

class Id:
    index: int
    generation: int
    def __init__(self, index: int, generation: int) -> None: ...

class JointRef(TypedDict):
    face_Id: str
    layer_idx: int

class LayerGeometry(TypedDict):
    name: str
    uuid: str
    area: float
    joints: list[Optional[JointRef]]
    inner: list[tuple[float, float, float]]
    outer: list[tuple[float, float, float]]

class Building:
    @staticmethod
    def from_json(topology_json: str, construction_json: str) -> Building: ...
    @staticmethod
    def from_data(topology: Mapping[str, Any], construction: Mapping[str, Any]) -> Building: ...
    def face_ids(self) -> list[Id]: ...
    def face_neighbors(self, face_id: Id) -> list[Id]: ...
    def layer_geometry(self, face_id: Id) -> dict[str, list[LayerGeometry]]:
        """Return ``{face_uuid: [layer, ...]}`` for the given face."""
        ...
    def solve_joints(self) -> None: ...
