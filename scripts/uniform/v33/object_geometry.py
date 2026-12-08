"""Calibrated v33 neighbor screening and per-object outline edits."""

import math
from dataclasses import dataclass

import shapely
from shapely.affinity import affine_transform, scale
from shapely.geometry import LineString, Point, Polygon, box

MERGE_UM = 5.0
EXPANSION_UM = 20.0
BAND_QUAD_SEGS = 16
PICK_SHARE = 0.5


@dataclass(frozen=True)
class Neighbor:
    first: str
    second: str
    distance_um: float
    core_contact: str
    first_expansion: str | None
    second_expansion: str | None


def _validate_area(geometry):
    if (geometry is None or geometry.geom_type not in {"Polygon", "MultiPolygon"}
            or not geometry.is_valid or not math.isfinite(geometry.area) or geometry.area <= 0):
        raise ValueError("Expected a valid, positive-area polygonal outline")


def screen_neighbors(cores, banded, tissue, dx, dy):
    """Find nearby core pairs and their contacts with the pre-subtraction expansion."""
    if set(banded) - set(cores):
        raise ValueError("An expansion owner has no core")
    if not (math.isfinite(dx) and math.isfinite(dy) and dx > 0 and dy > 0):
        raise ValueError("Missing or invalid native pixel calibration")
    _validate_area(tissue)
    ids = sorted(cores)
    for outline in cores.values():
        _validate_area(outline)
    native = [scale(cores[uid], xfact=dx, yfact=dy, origin=(0, 0)) for uid in ids]
    allowed = scale(tissue, xfact=dx, yfact=dy, origin=(0, 0))
    expansion = {
        i: geometry.buffer(EXPANSION_UM, quad_segs=BAND_QUAD_SEGS).intersection(allowed)
        for i, geometry in enumerate(native) if ids[i] in banded
    }

    def contact(owner, other):
        outer = expansion.get(owner)
        if outer is None or not outer.intersects(other):
            return None
        if outer.covers(other):
            return "within"
        return "touching" if outer.touches(other) else "intersecting"

    tree = shapely.STRtree(native)
    result = []
    for i, j in sorted(zip(*tree.query(native, predicate="dwithin", distance=EXPANSION_UM))):
        if i >= j:
            continue
        a, b = native[i], native[j]
        distance = a.distance(b)
        relation = "touching" if a.touches(b) else "overlapping" if a.intersects(b) else "separate"
        left, right = contact(i, b), contact(j, a)
        if distance <= MERGE_UM or left is not None or right is not None:
            result.append(Neighbor(ids[i], ids[j], distance, relation, left, right))
    return result


def merged_core_groups(cores, neighbors, original_areas=None):
    """Return survivor -> sorted source UUIDs and the dissolved footprint of each merge."""
    parents = {uid: uid for uid in cores}

    def root(uid):
        while parents[uid] != uid:
            parents[uid] = parents[parents[uid]]
            uid = parents[uid]
        return uid

    for pair in neighbors:
        if pair.distance_um <= MERGE_UM:
            a, b = root(pair.first), root(pair.second)
            if a != b:
                parents[max(a, b)] = min(a, b)

    components = {}
    for uid in sorted(cores):
        components.setdefault(root(uid), []).append(uid)
    output = {}
    areas = original_areas if original_areas is not None else {uid: g.area for uid, g in cores.items()}
    for members in components.values():
        if len(members) < 2:
            continue
        survivor = min(members, key=lambda uid: (-areas[uid], uid))
        combined = shapely.union_all([cores[uid] for uid in members])
        _validate_area(combined)
        output[survivor] = (tuple(members), combined)
    return output


def fill_interior_rings(outline):
    """Fill a single object's rings; do not close gaps between objects or polygon parts."""
    _validate_area(outline)
    parts = list(shapely.get_parts(outline))
    if not any(part.interiors for part in parts):
        return outline
    filled = shapely.union_all([Polygon(part.exterior) for part in parts])
    _validate_area(filled)
    return filled


def ring_additions(outline, allowed):
    """Split interior ring area into fillable and protected portions without adding excluded area."""
    missing = fill_interior_rings(outline).difference(outline)
    if missing.is_empty:
        return missing, missing
    return missing.intersection(allowed), missing.difference(allowed)


def validate_physical_bands(rows):
    """Require one nonempty peri area per physical Islet/Cluster, keyed by its actual core UUID."""
    if not rows.index.is_unique or rows.index.hasnans:
        raise ValueError("Invalid physical core UUIDs")
    owner = rows.new_class.isin(["Islet", "EndocrineCluster"])
    if not rows.new_class.isin(["Islet", "EndocrineCluster", "EndocrineSingle"]).all():
        raise ValueError("Invalid class in the physical geometry table")
    wrong = rows.index[owner.ne(rows.core_plus_peri_wkb.notna())]
    if len(wrong):
        raise ValueError(f"Physical band roster differs from Islet/Cluster owners: {wrong[:5].tolist()}")
    banded = rows.loc[owner]
    core = shapely.from_wkb(banded.core_wkb.to_numpy())
    combined = shapely.from_wkb(banded.core_plus_peri_wkb.to_numpy())
    for uid, a, b in zip(banded.index, core, combined):
        _validate_area(a)
        if b.geom_type == "GeometryCollection" and b.is_valid:
            b = shapely.union_all([part for part in shapely.get_parts(b) if part.geom_type in {"Polygon", "MultiPolygon"}])
        _validate_area(b)
        # Ignore roundoff along coincident boundaries, but never a nonzero interior offset.
        if a.difference(b).area > 1e-8 or b.difference(a).area <= 0:
            raise ValueError(f"{uid}: band does not cover its core or has no positive peri area")


def reassociate_added_area(cores, additions, cell_index, cell_ids, assigned):
    """Reconsider whole cells touched by added core area; report conflicts without replacing their owners."""
    ids = sorted(cores)
    if set(additions) - set(ids):
        raise ValueError("Added area lacks its candidate core")
    shapes = [cores[uid] for uid in ids]
    core_index = shapely.STRtree(shapes)
    affected = set()
    for uid, added in additions.items():
        if added.is_empty:
            continue
        if not cores[uid].covers(added):
            raise ValueError(f"{uid}: added area lies outside its candidate core")
        for i in cell_index.query(added, predicate="intersects"):
            if added.intersection(cell_index.geometries[i]).area > 0:
                affected.add(i)
    moves, conflicts = {}, {}
    for i in sorted(affected, key=lambda i: cell_ids[i]):
        cell = cell_index.geometries[i]
        uid = cell_ids[i]
        _validate_area(cell)
        fraction = PICK_SHARE * cell.area
        choices = []
        for j in core_index.query(cell, predicate="intersects"):
            area = shapes[j].intersection(cell).area
            if area >= fraction:
                choices.append((area, ids[j]))
        if not choices:
            continue
        choices.sort(reverse=True)
        area, owner = choices[0]
        previous = assigned.get(uid)
        ties = [core for a, core in choices if math.isclose(a, area, rel_tol=1e-12)]
        if len(ties) != 1 or (previous is not None and owner != previous):
            conflicts[uid] = dict(previous=previous, candidates=choices)
        elif previous is None and owner in additions:
            moves[uid] = owner
    return moves, conflicts


def _notch_axis(pocket, mouth):
    """Map a single straight-mouthed, nonbranching pocket to a mouth-depth coordinate system."""
    if mouth.geom_type != "LineString" or mouth.is_empty:
        return None
    (x, y), (x2, y2) = mouth.coords[0], mouth.coords[-1]
    span = math.hypot(x2 - x, y2 - y)
    if span == 0 or not math.isclose(span, mouth.length, rel_tol=1e-9, abs_tol=1e-8):
        return None
    tx, ty = (x2 - x) / span, (y2 - y) / span
    nx, ny = -ty, tx
    if nx * (pocket.centroid.x - x) + ny * (pocket.centroid.y - y) < 0:
        nx, ny = -nx, -ny
    forward = (tx, ty, nx, ny, -tx * x - ty * y, -nx * x - ny * y)
    inverse = (tx, nx, ty, ny, x, y)
    local = affine_transform(pocket, forward)
    left, start, right, end = local.bounds
    epsilon = 1e-8
    if abs(start) > epsilon:
        return None
    depths = []
    for depth in sorted(point[1] for point in local.exterior.coords):
        if not depths or depth - depths[-1] > epsilon:
            depths.append(depth)
    centers = [(span / 2, 0)]
    for lo, hi in zip(depths, depths[1:]):
        level = (lo + hi) / 2
        section = local.intersection(LineString([(left - 1, level), (right + 1, level)]))
        # A branched pocket has more than one cross section: no single two-cell depth is defined.
        if section.geom_type != "LineString" or section.length == 0:
            return None
        mid = section.interpolate(0.5, normalized=True)
        centers.append((mid.x, mid.y))
    tip = local.intersection(LineString([(left - 1, end), (right + 1, end)]))
    if tip.is_empty:
        return None
    centers.append((tip.centroid.x, end))
    axis = LineString(centers)
    if not local.buffer(epsilon).covers(axis):
        return None
    return local, axis, forward, inverse


def limit_invaginations(outline, cell_index, cell_ids, allowed):
    """Fill past two pre-QC cell outlines along measurable open notches, reporting ambiguous cases."""
    _validate_area(outline)
    changes, review = [], []
    for part in shapely.get_parts(outline):
        shell = Polygon(part.exterior)
        hull = shell.convex_hull
        for pocket in shapely.get_parts(hull.difference(shell)):
            if pocket.is_empty or pocket.area == 0:
                continue
            # Fewer than two actual segmentations anywhere in the pocket cannot define a two-cell cut,
            # even if its tiny or branching mouth cannot be traced unambiguously.
            intersecting = [i for i in cell_index.query(pocket, predicate="intersects")
                            if pocket.intersection(cell_index.geometries[i]).area > 0]
            if len(intersecting) < 2:
                continue
            mouth = pocket.boundary.intersection(hull.boundary)
            if mouth.geom_type == "MultiLineString":
                mouth = shapely.line_merge(mouth)
            trace = _notch_axis(pocket, mouth)
            if trace is None:
                review.append(dict(pocket=pocket, mouth=mouth, reason="ambiguous_notch"))
                continue
            local, axis, forward, inverse = trace
            samples = []
            for i in intersecting:
                roi = affine_transform(cell_index.geometries[i], forward)
                segments = [p for p in shapely.get_parts(axis.intersection(roi)) if p.length > 1e-8]
                if not segments:
                    continue
                distances = [axis.project(Point(coord)) for segment in segments for coord in segment.coords]
                samples.append((min(distances), max(distances), cell_ids[i], len(segments)))
            samples.sort()
            measured = [(entry, exit, uid) for entry, exit, uid, _ in samples[:2]]
            if len(samples) < 2:
                review.append(dict(pocket=pocket, mouth=mouth, cells=measured, reason="fewer_than_two_cells"))
                continue
            first, second = samples[:2]
            if first[3] != 1 or second[3] != 1 or second[0] < first[1] - 1e-8:
                review.append(dict(pocket=pocket, mouth=mouth, cells=measured, reason="ambiguous_cell_order"))
                continue
            threshold = axis.interpolate(second[1]).y
            xmin, _, xmax, ymax = local.bounds
            if ymax - threshold <= 1e-8:
                continue
            tail = local.intersection(box(xmin - 1, threshold, xmax + 1, ymax + 1))
            fill = affine_transform(tail, inverse).intersection(pocket).intersection(allowed)
            pieces = [p for p in shapely.get_parts(fill) if p.geom_type == "Polygon" and p.area > 0]
            if pieces:
                addition = shapely.union_all(pieces)
                changes.append(addition)
                review.append(dict(pocket=pocket, mouth=mouth, cells=measured, addition=addition, reason="filled"))
            else:
                review.append(dict(pocket=pocket, mouth=mouth, cells=measured, reason="protected_tail"))
    if not changes:
        return outline, review
    result = shapely.union_all([outline, *changes])
    _validate_area(result)
    return result, review
