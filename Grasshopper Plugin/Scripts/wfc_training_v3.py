# WFC training, model version 3.
#
# Same as the TRAINING node (version 2) plus, for the Rust kernel:
#   model["assets"][block_name] = {
#       "mesh": {"vertices": [[x, y, z]], "faces": [[a, b, c(, d)]], "colors": [[r, g, b]]},
#       "control_points": [{"tile": str, "point": [x, y]}]}
#   pattern["frames"] = [{"tile": str, "point": [x, y], "dir": [dx, dy]}]   (one per cell)
# All asset data is in block-definition coordinates. "dir" is the direction of the sample face's
# side 0 (edge AB) under that cell, so pattern side s of cell k maps onto target side (s + r_k) % 4.
# Asset meshes are simple flat-coloured ("toon") versions of the block definition geometry.
#
# Inputs (unchanged from TRAINING): sampleMesh, JSONPath, Train, modulePoints, moduleTypes,
# blockNames, blockCategories, types, Tolerance, WindowLines. The model is written next to
# JSONPath with a "_v3" suffix, so the version 2 model is never overwritten.
#
# Units: everything is written in the Rhino document's units (the template is in metres, one
# cell = 1.2 m). The model records them as "units" and the sample's median edge as "cell_size";
# lay out rooms in the same units with a grid near cell_size.

import Rhino
import Rhino.Geometry as rg
import Rhino.DocObjects as rd
import json, os
from collections import defaultdict, deque


# ------------------------------------------------------------
# HELPERS
# ------------------------------------------------------------

def unwrap(x):
    return getattr(x, "Value", x)


def get_tree_branches(x):
    x = unwrap(x)
    if x is None:
        return [("{0}", [])]
    if hasattr(x, "Branches") and hasattr(x, "Paths"):
        return [(str(p), list(b)) for p, b in zip(x.Paths, x.Branches)]
    return [("{0}", list(x))]


def as_point(x):
    x = unwrap(x)
    if isinstance(x, rg.Point3d):
        return x
    if isinstance(x, rg.Point):
        return x.Location
    if hasattr(x, "Location"):
        return x.Location
    raise Exception("A module point is not a Rhino point.")


def is_open_edge(mesh, ei, windows, tol):
    mid = mesh.TopologyEdges.EdgeLine(ei).PointAt(0.5)
    for c in windows:
        rc, t = c.ClosestPoint(mid)
        if rc and c.PointAt(t).DistanceTo(mid) <= tol:
            return True
    return False


def r4(v):
    return round(float(v), 4)


# ------------------------------------------------------------
# MESH TOPOLOGY
# ------------------------------------------------------------

def face_vertices(mesh, fi):
    f = mesh.Faces[fi]
    if not f.IsQuad:
        raise Exception("Only quad meshes are supported.")
    return [f.A, f.B, f.C, f.D]


def topology_vertex(mesh, vi):
    return mesh.TopologyVertices.TopologyVertexIndex(vi)


def edge_index(mesh, a, b):
    return mesh.TopologyEdges.GetEdgeIndex(topology_vertex(mesh, a), topology_vertex(mesh, b))


def build_topology(mesh, windows, tol):
    n = mesh.Faces.Count
    edge_adj = [[] for _ in range(n)]
    closed = [[] for _ in range(n)]
    open_ = [[] for _ in range(n)]
    edge_map = defaultdict(list)
    vertex_faces = defaultdict(set)

    for fi in range(n):
        v = face_vertices(mesh, fi)
        for x in v:
            vertex_faces[topology_vertex(mesh, x)].add(fi)
        for s in range(4):
            edge_map[edge_index(mesh, v[s], v[(s + 1) % 4])].append((fi, s))

    edge_pairs = set()
    for ei, occurrences in edge_map.items():
        connected = list(mesh.TopologyEdges.GetConnectedFaces(ei))
        if len(connected) == 1:
            fi, side = occurrences[0]
            if is_open_edge(mesh, ei, windows, tol):
                open_[fi].append(side)
            else:
                closed[fi].append(side)
        elif len(connected) == 2:
            (a, sa), (b, sb) = occurrences
            edge_adj[a].append((b, sa, sb))
            edge_adj[b].append((a, sb, sa))
            edge_pairs.add(tuple(sorted((a, b))))
        else:
            raise Exception("Non-manifold mesh edge detected.")

    diagonal = [set() for _ in range(n)]
    for incident in vertex_faces.values():
        ids = sorted(incident)
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                a, b = ids[i], ids[j]
                if (a, b) not in edge_pairs:
                    diagonal[a].add(b)
                    diagonal[b].add(a)

    return edge_adj, closed, open_, [sorted(x) for x in diagonal]


def build_nbr(edge_adj):
    return [{sa: (nb, sb) for nb, sa, sb in adj} for adj in edge_adj]


# ------------------------------------------------------------
# BLOCK INSTANCES AND TOON ASSETS
# ------------------------------------------------------------

def definition_points(idef):
    """{WFC_Type: Point3d} of the point objects inside a block definition."""
    pts = {}
    for o in idef.GetObjects():
        if o.ObjectType == rd.ObjectType.Point:
            label = o.Attributes.GetUserString("WFC_Type")
            if label:
                pts[str(label)] = o.Geometry.Location
    return pts


def find_instance(idef, points, labels, tol):
    """The placed instance of `idef` whose WFC_Type points coincide with the branch's points."""
    dpts = definition_points(idef)
    for inst in idef.GetReferences(0):
        xf = inst.InstanceXform
        ok = True
        for p, label in zip(points, labels):
            d = dpts.get(label)
            if d is None:
                ok = False
                break
            w = rg.Point3d(d)
            w.Transform(xf)
            if w.DistanceTo(p) > tol:
                ok = False
                break
        if ok:
            return inst
    return None


# Flat toon palettes: base (main bodies), accent (thin panels), detail (small parts).
PALETTES = {
    "Bed_large":       [(244, 236, 220), (150, 104, 66), (196, 146, 96)],
    "Couch":           [(96, 136, 186), (66, 100, 146), (230, 214, 170)],
    "Corner_Couch":    [(96, 136, 186), (66, 100, 146), (230, 214, 170)],
    "Table_Large":     [(204, 156, 100), (118, 166, 126), (118, 166, 126)],
    "Table_small":     [(204, 156, 100), (118, 166, 126), (118, 166, 126)],
    "Cabinet":         [(208, 172, 122), (150, 110, 70), (90, 90, 96)],
    "Kitchen_Small":   [(236, 236, 232), (184, 194, 204), (120, 124, 132)],
    "Kitchen_corner":  [(236, 236, 232), (184, 194, 204), (120, 124, 132)],
    "Reading_chair":   [(206, 112, 82), (160, 80, 58), (90, 70, 60)],
    "Shower":          [(228, 242, 246), (168, 210, 230), (150, 152, 162)],
    "Shower_long":     [(228, 242, 246), (168, 210, 230), (150, 152, 162)],
    "Bath":            [(246, 248, 250), (200, 220, 232), (150, 152, 162)],
    "Toilet":          [(246, 246, 246), (220, 224, 228), (150, 152, 162)],
    "Washtable_small": [(246, 246, 246), (200, 220, 232), (150, 152, 162)],
}
DEFAULT_PALETTE = [(220, 220, 220), (170, 170, 176), (110, 110, 118)]
# Thin panels are thickened to this fraction of a cell (4.5 cm at 1.2 m cells).
PANEL_RATIO = 0.0375


def minimal_meshing():
    """Fewest faces: planar faces become single polygons, curved faces a coarse render mesh."""
    mp = rg.MeshingParameters()
    mp.SimplePlanes = True
    mp.GridMinCount = 0
    mp.GridMaxCount = 0
    mp.RefineGrid = False
    mp.JaggedSeams = True
    mp.MinimumEdgeLength = 0
    mp.MaximumEdgeLength = 0
    mp.GridAngle = 0
    mp.GridAspectRatio = 0
    mp.RelativeTolerance = 0
    mp.Tolerance = 0
    return mp


def toon_color(obj):
    """Explicit part colour from the object's `Toon_Color` user text ("r,g,b"), or None."""
    raw = obj.Attributes.GetUserString("Toon_Color")
    if not raw:
        return None
    rgb = [int(round(float(x))) for x in raw.replace(";", ",").split(",")]
    if len(rgb) != 3 or not all(0 <= x <= 255 for x in rgb):
        raise Exception("Toon_Color must be 'r,g,b' (0-255), got '{}'.".format(raw))
    return tuple(rgb)


def toon_mesh(idef, panel_thickness):
    """Flat-coloured low-poly mesh of a block definition (definition coordinates). Parts with a
    `Toon_Color` user text keep their own shape and that colour; other parts get a palette role."""
    base, accent, detail = PALETTES.get(idef.Name, DEFAULT_PALETTE)
    parts = []
    for o in idef.GetObjects():
        g = o.Geometry
        if isinstance(g, rg.Extrusion):
            g = g.ToBrep()
        if isinstance(g, rg.Brep):
            m = rg.Mesh()
            for piece in rg.Mesh.CreateFromBrep(g, minimal_meshing()) or []:
                m.Append(piece)
            solid = g.IsSolid
            volume = abs(g.GetVolume()) if solid else 0.0
        elif isinstance(g, rg.Mesh):
            m = g.DuplicateMesh()
            solid = g.IsClosed
            volume = abs(g.Volume()) if solid else 0.0
        else:
            continue  # points, curves
        if m.Faces.Count == 0:
            continue
        if not solid:
            thick = m.Offset(panel_thickness, True)
            if thick is not None and thick.Faces.Count > 0:
                m = thick
        parts.append((m, solid, volume, toon_color(o)))

    # Small solid parts (taps, shower heads, side tables, chairs) are details: drawn as their
    # bounding box in the detail colour. Open panels are accents, everything else is base.
    block_box = rg.BoundingBox.Empty
    for m, _, _, _ in parts:
        block_box.Union(m.GetBoundingBox(True))
    block_size = block_box.Diagonal.Length or 1.0
    vertices, faces, colors = [], [], []
    for m, solid, volume, explicit in parts:
        box = m.GetBoundingBox(True)
        if explicit is not None:
            col = explicit
        elif not solid:
            col = accent
        elif box.Diagonal.Length < 0.3 * block_size:
            col = detail
            m = rg.Mesh.CreateFromBox(box, 1, 1, 1)
        else:
            col = base
        offset = len(vertices)
        for v in m.Vertices:
            vertices.append([r4(v.X), r4(v.Y), r4(v.Z)])
            colors.append(list(col))
        for f in m.Faces:
            idx = [f.A, f.B, f.C, f.D] if f.IsQuad else [f.A, f.B, f.C]
            faces.append([offset + i for i in idx])
    return {"vertices": vertices, "faces": faces, "colors": colors}


# ------------------------------------------------------------
# PATTERN EXTRACTION
# ------------------------------------------------------------

def canonical_pattern(root, comp, faces, nbr, closed, open_):
    local = {root: 0}
    order = [root]
    q = deque([root])
    while q:
        f = q.popleft()
        for s in range(4):
            hit = nbr[f].get(s)
            if hit and hit[0] in comp and hit[0] not in local:
                local[hit[0]] = len(order)
                order.append(hit[0])
                q.append(hit[0])

    cells = [{"tile": faces[f], "closed": sorted(closed[f]), "open": sorted(open_[f])} for f in order]
    links = []
    for f in order:
        for s in range(4):
            hit = nbr[f].get(s)
            if hit and hit[0] in comp and local[f] < local[hit[0]]:
                links.append([local[f], s, local[hit[0]], hit[1]])
    return {"cells": cells, "links": sorted(links)}, order


def cell_frames(mesh, order, faces, inverse_xform, def_points):
    """Per cell: its control point and the sample face's side-0 direction, in definition coords."""
    frames = []
    for f in order:
        v = face_vertices(mesh, f)
        a, b = mesh.Vertices[v[0]], mesh.Vertices[v[1]]
        d = rg.Vector3d(b.X - a.X, b.Y - a.Y, 0.0)
        d.Transform(inverse_xform)
        d.Z = 0.0
        d.Unitize()
        p = def_points[faces[f]]
        frames.append({"tile": faces[f], "point": [r4(p.X), r4(p.Y)], "dir": [r4(d.X), r4(d.Y)]})
    return frames


def extract_patterns(mesh, faces, edge_adj, closed, open_, face_branches,
                     block_names, block_categories, branch_inverse, branch_def_points):
    nbr = build_nbr(edge_adj)
    seen = set()
    found = {}

    for start in range(len(faces)):
        if faces[start] == "Empty" or start in seen:
            continue
        branch = face_branches[start]
        comp = {start}
        q = deque([start])
        while q:
            f = q.popleft()
            for nb, _, _ in edge_adj[f]:
                if faces[nb] != "Empty" and face_branches[nb] == branch and nb not in comp:
                    comp.add(nb)
                    q.append(nb)
        seen |= comp

        best, order = min(
            (canonical_pattern(r, comp, faces, nbr, closed, open_) for r in sorted(comp)),
            key=lambda po: json.dumps(po[0], sort_keys=True)
        )
        best["block_name"] = block_names[branch]
        best["category"] = block_categories[branch]
        key = json.dumps(best, sort_keys=True)

        if key in found:
            found[key]["count"] += 1
        else:
            best["count"] = 1
            best["frames"] = cell_frames(mesh, order, faces, branch_inverse[branch], branch_def_points[branch])
            found[key] = best

    return list(found.values())


# ------------------------------------------------------------
# TRANSITIONS
# ------------------------------------------------------------

def build_transitions(faces, neighbours, all_tiles):
    t = {a: {b: 0 for b in all_tiles} for a in all_tiles}
    for fi, a in enumerate(faces):
        for nb in neighbours(fi):
            if nb <= fi:
                continue
            b = faces[nb]
            t[a][b] += 1
            if a != b:
                t[b][a] += 1
    return t


# ------------------------------------------------------------
# MAIN
# ------------------------------------------------------------

Status = "Waiting"

if Train:
    doc = Rhino.RhinoDoc.ActiveDoc
    mesh = unwrap(sampleMesh)
    if mesh is None or mesh.Faces.Count == 0:
        raise Exception("Missing or empty sample mesh.")
    if any(not mesh.Faces[i].IsQuad for i in range(mesh.Faces.Count)):
        raise Exception("Sample mesh must contain quads.")

    edge_lengths = sorted(mesh.TopologyEdges.EdgeLine(i).Length for i in range(mesh.TopologyEdges.Count))
    cell_size = edge_lengths[len(edge_lengths) // 2]
    units = {Rhino.UnitSystem.Meters: "m", Rhino.UnitSystem.Centimeters: "cm",
             Rhino.UnitSystem.Millimeters: "mm"}.get(doc.ModelUnitSystem, str(doc.ModelUnitSystem))

    tile_types = list(dict.fromkeys(str(unwrap(t)) for t in (types or [])))
    if not tile_types:
        raise Exception("The types input must contain at least one non-Empty tile type.")

    point_branches = get_tree_branches(modulePoints)
    type_branches = get_tree_branches(moduleTypes)
    if [p for p, _ in point_branches] != [p for p, _ in type_branches]:
        raise Exception("modulePoints and moduleTypes must have identical Grasshopper paths.")

    block_names_list = [str(unwrap(n)).strip() for n in (unwrap(blockNames) or [])]
    if len(block_names_list) != len(point_branches) or any(not n for n in block_names_list):
        raise Exception("Expected {} non-empty block names, received {}.".format(len(point_branches), len(block_names_list)))
    block_names = {p: block_names_list[i] for i, (p, _) in enumerate(point_branches)}

    raw_categories = unwrap(blockCategories)
    if isinstance(raw_categories, str):
        raw_categories = [raw_categories]
    category_list = [str(unwrap(c)).strip() for c in (raw_categories or [])]
    if len(category_list) != len(point_branches) or any(not c for c in category_list):
        raise Exception("Expected {} non-empty block categories, received {}.".format(len(point_branches), len(category_list)))
    block_categories = {p: category_list[i] for i, (p, _) in enumerate(point_branches)}

    tol = float(Tolerance)
    faces = ["Empty"] * mesh.Faces.Count
    face_branches = [None] * mesh.Faces.Count
    branch_inverse, branch_def_points = {}, {}
    assets = {}

    for (branch, pts), (_, labels) in zip(point_branches, type_branches):
        if len(pts) != len(labels):
            raise Exception("Different number of points and types in branch {}.".format(branch))
        pts = [as_point(p) for p in pts]
        labels = [str(unwrap(t)) for t in labels]
        name = block_names[branch]

        idef = doc.InstanceDefinitions.Find(name)
        if idef is None:
            raise Exception("Block definition '{}' not found.".format(name))
        inst = find_instance(idef, pts, labels, tol)
        if inst is None:
            raise Exception("No placed instance of '{}' matches branch {}.".format(name, branch))
        ok, inverse = inst.InstanceXform.TryGetInverse()
        if not ok:
            raise Exception("Instance transform of '{}' is not invertible.".format(name))
        branch_inverse[branch] = inverse
        branch_def_points[branch] = definition_points(idef)
        if name not in assets:
            assets[name] = {
                "mesh": toon_mesh(idef, PANEL_RATIO * cell_size),
                "control_points": [{"tile": t, "point": [r4(p.X), r4(p.Y)]}
                                   for t, p in sorted(branch_def_points[branch].items())],
            }

        for p, tile in zip(pts, labels):
            if tile not in tile_types:
                raise Exception("Unknown training tile type: '{}'.".format(tile))
            mp = mesh.ClosestMeshPoint(p, tol)
            if mp is None:
                raise Exception("Training point is not on the sample mesh: {}".format(p))
            fi = mp.FaceIndex
            if faces[fi] != "Empty":
                raise Exception("Multiple training points assigned to sample face {}.".format(fi))
            faces[fi] = tile
            face_branches[fi] = branch

    windows = [unwrap(c) for c in (globals().get("WindowLines") or [])]
    edge_adj, closed, open_, diagonal = build_topology(mesh, windows, tol)

    all_tiles = tile_types + (["Empty"] if "Empty" not in tile_types else [])
    frequencies = {t: faces.count(t) for t in all_tiles}
    missing = [t for t in tile_types if frequencies[t] == 0]
    if missing:
        raise Exception("No sample faces found for tile type(s): {}.".format(", ".join(missing)))
    if frequencies["Empty"] == 0:
        raise Exception("The sample mesh must contain at least one unmarked Empty face.")

    transitions = build_transitions(faces, lambda fi: [nb for nb, _, _ in edge_adj[fi]], all_tiles)
    diagonal_transitions = build_transitions(faces, lambda fi: diagonal[fi], all_tiles)

    boundaries = {kind: {str(s): {t: 0 for t in all_tiles} for s in range(4)} for kind in ("closed", "open")}
    signatures = {t: set() for t in tile_types}
    for fi, a in enumerate(faces):
        if a != "Empty":
            signatures[a].add((len(closed[fi]), len(open_[fi])))
        for side in closed[fi]:
            boundaries["closed"][str(side)][a] += 1
        for side in open_[fi]:
            boundaries["open"][str(side)][a] += 1

    def max_counts(neighbours):
        limits = {a: {b: 0 for b in tile_types} for a in tile_types}
        for fi, a in enumerate(faces):
            if a == "Empty":
                continue
            counts = defaultdict(int)
            for nb in neighbours(fi):
                if faces[nb] != "Empty":
                    counts[faces[nb]] += 1
            for b in tile_types:
                limits[a][b] = max(limits[a][b], counts[b])
        return limits

    limits = max_counts(lambda fi: [nb for nb, _, _ in edge_adj[fi]])
    diagonal_limits = max_counts(lambda fi: diagonal[fi])

    patterns = extract_patterns(mesh, faces, edge_adj, closed, open_, face_branches,
                                block_names, block_categories, branch_inverse, branch_def_points)

    model = {
        "version": 3,
        "units": units,
        "cell_size": r4(cell_size),
        "direction_convention": ["AB", "BC", "CD", "DA"],
        "diagonal_convention": "shared_topology_vertex_without_shared_edge",
        "sample_faces": mesh.Faces.Count,
        "tiles": {t: {"frequency": frequencies[t]} for t in all_tiles},
        "transitions": transitions,
        "boundaries": boundaries,
        "boundary_signatures": {t: sorted([list(s) for s in sigs]) for t, sigs in signatures.items()},
        "limits": limits,
        "diagonal_transitions": diagonal_transitions,
        "diagonal_limits": diagonal_limits,
        "patterns": patterns,
        "assets": assets,
    }

    src = str(unwrap(JSONPath))
    if not src:
        raise Exception("Missing JSONPath.")
    root, ext = os.path.splitext(src)
    path = root + "_v3" + (ext or ".json")
    folder = os.path.dirname(path)
    if folder and not os.path.isdir(folder):
        os.makedirs(folder)
    with open(path, "w") as f:
        json.dump(model, f, indent=1)

    Status = "Trained {} faces, {} tile types, {} assemblies, {} assets, cell {} {}. Saved {}.".format(
        len(faces), len(tile_types), len(patterns), len(assets), r4(cell_size), units, path)
    print(Status)
