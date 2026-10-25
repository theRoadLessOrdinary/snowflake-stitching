#!/usr/bin/env python3
"""
Snowflake Explode

Pulls a route apart where its passes overlap or touch, so it can be
followed by eye:

1. Lanes. Nodes closer together than the separation count as one point, so
   lines that run out and back over (nearly) the same place count as one
   line covered more than once. Each line covered k times gets k lanes side
   by side, the separation apart, centred on it. Passes start out keeping to
   the same side of their own direction (out and back on opposite sides);
   then each doubled line's lanes are swapped wherever that makes the route
   cross itself fewer times.

   Where the route turns through one junction five or more times (the
   centre of a star), each turn's node goes outward along the middle of its
   own corner, onto a ring around the junction (like the polygon tool's
   spoke ratio), big enough to keep neighbouring corners two separations
   apart, but never more than 15% of the shortest line at that junction. Corners
   already farther out than the ring stay where they are. Where the route turns, the node goes to the corner
   where its two lanes meet. At a U-turn (an arm tip) the node becomes two,
   one at the end of each lane, so the tip is a short flat end.

2. Clearance. A node closer than half the separation to the middle of a
   line it is not part of is pushed off it. Two nodes on (almost) the same
   spot, as where a route crosses itself, are pushed apart, each into its
   own corner. Only a short stretch of each of its own lines bends; a fixed
   node is added a little way back along each long line.

Running it again on its own unchanged result explodes further: it starts
over from the path as it was before the first run, with two, then three...
times the separation. Any other change to the path starts the count over.

Each selected group, and each set of selected paths side by side in the
same group or layer, is exploded on its own, so separate drawings do not
push each other around.

This changes the path itself. It is meant for looking at the route, not for
sewing.
"""
import math

import inkex
from inkex import EffectExtension, Layer
from inkex.paths import CubicSuperPath, Path

from snowflake_stitching import selected_items

PARALLEL = 0.2       # |sin| of the turn angle below which lanes are averaged
MITER_LIMIT = 4.0    # longest corner offset, in separations
JOG = 2.0            # length of the bent stretch at a pushed node, in clearances
RING_MIN = 5         # turns through one junction that put its corners on a ring
RING_MAX = 8.0       # largest ring radius, in separations
RING_SPACING = 2.0   # gap between neighbouring corners on a ring, in separations
RING_SHARE = 0.15    # largest ring radius, as a share of the shortest line there
SAME_SPOT = 0.5      # nodes closer than this many clearances count as one spot

TRLO = 'http://theroadlessordinary.com/namespace'
inkex.NSS['trlo'] = TRLO
SOURCE_ATTR = inkex.addNS('explode_source', 'trlo')
RESULT_ATTR = inkex.addNS('explode_result', 'trlo')
LEVEL_ATTR = inkex.addNS('explode_level', 'trlo')


def shifted(node, move):
    """A copy of a node (handle, point, handle) moved by move."""
    return [[part[0] + move[0], part[1] + move[1]] for part in node]


def unit(v):
    length = math.hypot(v[0], v[1])
    return (v[0] / length, v[1] / length) if length > 1e-12 else (0.0, 0.0)


def corner(p, d1, o1, d2, o2, sep):
    """Where lane p+o1 along d1 meets lane p+o2 along d2."""
    if o1 == (0.0, 0.0) and o2 == (0.0, 0.0):
        return p
    cross = d1[0] * d2[1] - d1[1] * d2[0]
    avg = (p[0] + (o1[0] + o2[0]) / 2, p[1] + (o1[1] + o2[1]) / 2)
    if abs(cross) < PARALLEL:
        return avg
    rx, ry = o2[0] - o1[0], o2[1] - o1[1]
    t = (rx * d2[1] - ry * d2[0]) / cross
    q = (p[0] + o1[0] + t * d1[0], p[1] + o1[1] + t * d1[1])
    if math.dist(q, p) > MITER_LIMIT * sep:
        return avg
    return q


def segments_cross(p1, p2, q1, q2):
    """True if the two segments cross at a point inside both (touching at
    an end does not count)."""
    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2 = orient(q1, q2, p1), orient(q1, q2, p2)
    d3, d4 = orient(p1, p2, q1), orient(p1, p2, q2)
    eps = 1e-12
    return (d1 * d2 < -eps) and (d3 * d4 < -eps)


# -- 1. lanes -------------------------------------------------------------------

def cluster_points(csps, tol):
    """{(path, subpath, node): cluster id} and {cluster id: centre}; nodes
    closer than tol (chained) share a cluster."""
    refs = [(pi, si, ni) for pi, csp in enumerate(csps)
            for si, sub in enumerate(csp) for ni in range(len(sub))]
    pts = [tuple(csps[pi][si][ni][1]) for pi, si, ni in refs]
    parent = list(range(len(pts)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    grid = {}
    for i, (x, y) in enumerate(pts):
        grid.setdefault((math.floor(x / tol), math.floor(y / tol)), []).append(i)
    for i, (x, y) in enumerate(pts):
        cx, cy = math.floor(x / tol), math.floor(y / tol)
        for gx in (cx - 1, cx, cx + 1):
            for gy in (cy - 1, cy, cy + 1):
                for j in grid.get((gx, gy), ()):
                    if j > i and math.dist(pts[i], pts[j]) < tol:
                        parent[find(i)] = find(j)

    members = {}
    for i in range(len(pts)):
        members.setdefault(find(i), []).append(i)
    cluster, centre = {}, {}
    for cid, idx in members.items():
        centre[cid] = (sum(pts[i][0] for i in idx) / len(idx),
                       sum(pts[i][1] for i in idx) / len(idx))
        for i in idx:
            cluster[refs[i]] = cid
    return cluster, centre


def make_lanes(csps, sep, tol):
    """Rebuild every subpath with doubled lines split into lanes. Returns how
    many lines were doubled."""
    cluster, centre = cluster_points(csps, tol)

    pieces = []
    for pi, csp in enumerate(csps):
        for si, sub in enumerate(csp):
            for ni in range(len(sub) - 1):
                if cluster[(pi, si, ni)] != cluster[(pi, si, ni + 1)]:
                    pieces.append((pi, si, ni))

    def ends(piece):
        pi, si, ni = piece
        return centre[cluster[(pi, si, ni)]], centre[cluster[(pi, si, ni + 1)]]

    def line_of(piece):
        pi, si, ni = piece
        ca, cb = cluster[(pi, si, ni)], cluster[(pi, si, ni + 1)]
        return (min(ca, cb), max(ca, cb))

    by_line = {}
    for piece in pieces:
        pi, si, ni = piece
        ca, cb = cluster[(pi, si, ni)], cluster[(pi, si, ni + 1)]
        by_line.setdefault((min(ca, cb), max(ca, cb)), []).append(piece)

    offset = {}
    groups = []   # (pieces in lane order, lane offsets)
    for (ca, cb), group in by_line.items():
        if len(group) == 1:
            offset[group[0]] = (0.0, 0.0)
            continue
        a, b = centre[ca], centre[cb]
        nx, ny = unit((-(b[1] - a[1]), b[0] - a[0]))
        k = len(group)
        lanes = [((m - (k - 1) / 2) * sep * nx, (m - (k - 1) / 2) * sep * ny) for m in range(k)]
        # Start with every pass keeping to the same side of its own
        # direction (out and back on opposite sides).
        forward = [pc for pc in group if cluster[pc] == ca]
        backward = [pc for pc in group if cluster[pc] != ca]
        order = forward + backward[::-1]
        groups.append((order, lanes))
        for piece, lane in zip(order, lanes):
            offset[piece] = lane

    def build():
        """New subpaths for the current offsets, plus for each output node
        the route position (path, subpath, node) it came from."""
        # First, every node's neighbours and kind.
        info = {}
        for pi, csp in enumerate(csps):
            for si, sub in enumerate(csp):
                n = len(sub)
                closed = n > 2 and cluster[(pi, si, 0)] == cluster[(pi, si, n - 1)]
                cid_of = [cluster[(pi, si, k)] for k in range(n)]
                for ni in range(n):
                    # The nearest real line before and after this node, looking
                    # past tiny hops that stay inside the same junction.
                    k = ni
                    while k > 0 and cid_of[k - 1] == cid_of[ni]:
                        k -= 1
                    before = (pi, si, k - 1) if k > 0 else ((pi, si, n - 2) if closed else None)
                    k = ni
                    while k < n - 1 and cid_of[k + 1] == cid_of[ni]:
                        k += 1
                    after = (pi, si, k) if k < n - 1 else ((pi, si, 0) if closed else None)
                    before = before if before in offset else None
                    after = after if after in offset else None
                    c = centre[cid_of[ni]]
                    uturn = False
                    d1 = d2 = None
                    if before and after:
                        a0, a1 = ends(before)
                        b0, b1 = ends(after)
                        d1, d2 = unit((a1[0] - a0[0], a1[1] - a0[1])), unit((b1[0] - b0[0], b1[1] - b0[1]))
                        # A U-turn goes back along the same line.
                        uturn = (line_of(before) == line_of(after)
                                 and offset[before] != offset[after])
                    info[(pi, si, ni)] = (before, after, c, d1, d2, uturn)

        # Junctions the route turns through RING_MIN or more times: each
        # turn's node goes out along the middle of its own corner, onto a
        # ring just big enough to keep neighbouring corners sep apart.
        turns = {}
        for key, (before, after, c, d1, d2, uturn) in info.items():
            if before and after and not uturn:
                turns.setdefault(cluster[key], []).append(key)
        ring = {}
        for cid, keys in turns.items():
            # Hops inside a junction give several nodes the same turn.
            distinct = {(info[k][0], info[k][1]) for k in keys}
            if len(distinct) < RING_MIN:
                continue
            dirs = {}
            for key in keys:
                before, after, c, d1, d2, _ = info[key]
                back, ahead = (-d1[0], -d1[1]), d2
                mid = (back[0] + ahead[0], back[1] + ahead[1])
                if math.hypot(*mid) < PARALLEL:
                    o = offset[after]
                    side = unit(o) if o != (0.0, 0.0) else (-ahead[1], ahead[0])
                    mid = side
                dirs[key] = unit(mid)
            angles = sorted({round(math.atan2(d[1], d[0]), 9) for d in dirs.values()})
            gaps = [(angles[(i + 1) % len(angles)] - angles[i]) % (2 * math.pi)
                    for i in range(len(angles))]
            gap = max(min(gaps), 1e-3)
            spacing = RING_SPACING * sep
            radius = min(max(spacing / (2 * math.sin(gap / 2)), sep), RING_MAX * sep)
            # Never more than a fraction of the shortest line at this junction.
            shortest = min(math.dist(centre[cid], centre[cluster[(pc[0], pc[1], pc[2] + (1 if cluster[pc] == cid else 0))]])
                           for key in keys for pc in (info[key][0], info[key][1]))
            radius = min(radius, RING_SHARE * shortest)
            for key, d in dirs.items():
                ring[key] = (d, radius)

        out = []
        for pi, csp in enumerate(csps):
            subs = []
            for si, sub in enumerate(csp):
                new_sub, origin = [], []
                for ni in range(len(sub)):
                    before, after, c, d1, d2, uturn = info[(pi, si, ni)]
                    p = tuple(sub[ni][1])
                    if uturn:
                        for o in (offset[before], offset[after]):
                            new_sub.append(shifted(sub[ni], (c[0] + o[0] - p[0], c[1] + o[1] - p[1])))
                            origin.append((pi, si, ni))
                        continue
                    elif before and after:
                        q = corner(c, d1, offset[before], d2, offset[after], sep)
                        if (pi, si, ni) in ring:
                            # Only corners inside the ring move out to it.
                            d, radius = ring[(pi, si, ni)]
                            if math.dist(q, c) < radius:
                                q = (c[0] + d[0] * radius, c[1] + d[1] * radius)
                    elif before or after:
                        o = offset[before or after]
                        q = (c[0] + o[0], c[1] + o[1])
                    else:
                        q = c
                    new_sub.append(shifted(sub[ni], (q[0] - p[0], q[1] - p[1])))
                    origin.append((pi, si, ni))
                # Nodes that collapsed onto the one before them (a zero-length
                # step inside a cluster) are dropped.
                kept, kept_origin = [], []
                for node, o in zip(new_sub, origin):
                    if not kept or math.dist(node[1], kept[-1][1]) > tol * 1e-3:
                        kept.append(node)
                        kept_origin.append(o)
                subs.append((kept, kept_origin))
            out.append(subs)
        return out

    def crossings(built, touched):
        """Proper crossings between output segments that start or end at a
        node from one of the touched route positions and any other segment."""
        segs, mine = [], []
        for subs in built:
            for nodes, origin in subs:
                for i in range(len(nodes) - 1):
                    seg = (nodes[i][1], nodes[i + 1][1])
                    segs.append(seg)
                    if origin[i] in touched or origin[i + 1] in touched:
                        mine.append(len(segs) - 1)
        count = 0
        mine_set = set(mine)
        for i in mine:
            p1, p2 = segs[i]
            for j, (q1, q2) in enumerate(segs):
                if j == i or (j in mine_set and j < i):
                    continue
                if segments_cross(p1, p2, q1, q2):
                    count += 1
        return count

    # Flip a doubled line's lanes wherever that crosses fewer lines.
    for _ in range(3):
        changed = False
        for order, lanes in groups:
            touched = set()
            for pi, si, ni in order:
                touched.update({(pi, si, ni), (pi, si, ni + 1)})
            before = crossings(build(), touched)
            if not before:
                continue
            for piece, lane in zip(order[::-1], lanes):
                offset[piece] = lane
            after = crossings(build(), touched)
            if after < before:
                order.reverse()
                changed = True
            else:
                for piece, lane in zip(order, lanes):
                    offset[piece] = lane
        if not changed:
            break

    built = build()
    for pi, csp in enumerate(csps):
        for si in range(len(csp)):
            csp[si][:] = built[pi][si][0]
    doubled = len(groups)
    return doubled


# -- 2. clearance ------------------------------------------------------------------

def own_direction(sub, ni):
    """The way into this node's own corner: between its two lines, or across
    a straight pass, or along its line at an end."""
    p = sub[ni][1]
    dirs = [unit((sub[k][1][0] - p[0], sub[k][1][1] - p[1]))
            for k in (ni - 1, ni + 1) if 0 <= k < len(sub)]
    if not dirs:
        return (0.0, 0.0)
    if len(dirs) == 1:
        return dirs[0]
    s = (dirs[0][0] + dirs[1][0], dirs[0][1] + dirs[1][1])
    if math.hypot(*s) < PARALLEL:
        return (-dirs[1][1], dirs[1][0])
    return unit(s)


def clear_nodes(csps, clear, jog_len):
    """One pass, measured before any push: each node closer than clear to the
    middle of a line it is not part of, or closer than SAME_SPOT * clear to
    another node, gets pushed away. Returns how many nodes moved."""
    nodes = [(sub, ni) for csp in csps for sub in csp for ni in range(len(sub))]
    segs = [(sub, ni) for csp in csps for sub in csp for ni in range(len(sub) - 1)]
    push = {}

    def add(sub, ni, v):
        key = (id(sub), ni)
        old = push.get(key, (0.0, 0.0))
        push[key] = (old[0] + v[0], old[1] + v[1])

    # node to node
    grid = {}
    for k, (sub, ni) in enumerate(nodes):
        x, y = sub[ni][1]
        grid.setdefault((math.floor(x / clear), math.floor(y / clear)), []).append(k)
    for k, (sub, ni) in enumerate(nodes):
        p = sub[ni][1]
        cx, cy = math.floor(p[0] / clear), math.floor(p[1] / clear)
        for gx in (cx - 1, cx, cx + 1):
            for gy in (cy - 1, cy, cy + 1):
                for m in grid.get((gx, gy), ()):
                    if m <= k:
                        continue
                    osub, oni = nodes[m]
                    if osub is sub and abs(oni - ni) == 1:
                        continue
                    q = osub[oni][1]
                    d = math.dist(p, q)
                    if d >= clear * SAME_SPOT:
                        continue
                    if d > clear * 1e-3:
                        u = unit((p[0] - q[0], p[1] - q[1]))
                    else:
                        a, b = own_direction(sub, ni), own_direction(osub, oni)
                        if a[0] * b[0] + a[1] * b[1] > 0.999:
                            a = (-b[1], b[0])
                        u = unit((a[0] - b[0], a[1] - b[1]))
                    half = (clear - d) / 2
                    add(sub, ni, (u[0] * half, u[1] * half))
                    add(osub, oni, (-u[0] * half, -u[1] * half))

    # node to line
    for sub, ni in nodes:
        p = sub[ni][1]
        for ssub, sj in segs:
            if ssub is sub and sj in (ni - 1, ni):
                continue
            a, b = ssub[sj][1], ssub[sj + 1][1]
            dx, dy = b[0] - a[0], b[1] - a[1]
            length = math.hypot(dx, dy)
            if length <= clear * 2:
                continue
            along = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length
            if along <= clear or along >= length - clear:
                continue
            nx, ny = -dy / length, dx / length
            side = (p[0] - a[0]) * nx + (p[1] - a[1]) * ny
            if abs(side) >= clear * 0.999:
                continue
            if abs(side) < clear * 1e-3:
                o = own_direction(sub, ni)
                sign = 1.0 if o[0] * nx + o[1] * ny >= 0 else -1.0
            else:
                sign = 1.0 if side > 0 else -1.0
            amount = sign * clear - side
            add(sub, ni, (nx * amount, ny * amount))
            break

    for csp in csps:
        for sub in csp:
            n = len(sub)
            new_sub = []
            for ni in range(n):
                move = push.get((id(sub), ni))
                if move is None:
                    new_sub.append(sub[ni])
                    continue
                size = math.hypot(*move)
                if size > clear:
                    move = (move[0] * clear / size, move[1] * clear / size)
                p = sub[ni][1]

                def jog(k):
                    q = sub[k][1]
                    length = math.dist(p, q)
                    if length < jog_len + clear:
                        return None
                    u = unit((q[0] - p[0], q[1] - p[1]))
                    at = [p[0] + u[0] * jog_len, p[1] + u[1] * jog_len]
                    return [list(at), list(at), list(at)]

                before = jog(ni - 1) if ni > 0 else None
                after = jog(ni + 1) if ni < n - 1 else None
                if before:
                    new_sub.append(before)
                new_sub.append(shifted(sub[ni], move))
                if after:
                    new_sub.append(after)
            sub[:] = new_sub
    return len(push)


# -- the extension ---------------------------------------------------------------

class SnowflakeExplode(EffectExtension):

    def add_arguments(self, pars):
        pars.add_argument('--separation', type=float, default=0.15)

    def effect(self):
        items = [(el, paths) for el, paths, _g in selected_items(self.svg)
                 if paths and not isinstance(el, Layer)]
        if not items:
            raise inkex.AbortExtension('Select one or more paths (or groups of them) first.')
        base = self.svg.unittouu(f'{self.options.separation}mm')
        if base <= 0:
            raise inkex.AbortExtension('The separation must be more than 0.')

        # Each selected group, or set of paths side by side in one group, is
        # exploded on its own, so separate drawings do not push each other.
        changed = False
        for _el, paths in items:
            changed |= self.explode(paths, base)
        if not changed:
            self.msg('Nothing in the selection overlaps or touches, so nothing was moved.')

    @staticmethod
    def explode(paths, base):
        """Explodes paths as one drawing. True when anything moved."""
        # Run again on an unchanged result: start from the original, one
        # level further. All the paths share the lowest level among them.
        levels, sources = [], []
        for el in paths:
            if el.get(SOURCE_ATTR) and el.get(RESULT_ATTR) == el.get('d'):
                sources.append(el.get(SOURCE_ATTR))
                try:
                    levels.append(int(el.get(LEVEL_ATTR)) + 1)
                except (TypeError, ValueError):
                    levels.append(2)
            else:
                sources.append(el.get('d'))
                levels.append(1)
        level = min(levels)
        sep = base * level

        csps = [CubicSuperPath(Path(src).to_absolute().transform(el.composed_transform()))
                for el, src in zip(paths, sources)]

        doubled = make_lanes(csps, sep, base)
        moved = clear_nodes(csps, sep / 2, JOG * sep / 2)

        for el, csp, src in zip(paths, csps, sources):
            el.path = csp.to_path().transform(-el.composed_transform())
            el.set(SOURCE_ATTR, src)
            el.set(RESULT_ATTR, el.get('d'))
            el.set(LEVEL_ATTR, str(level))
        return bool(doubled or moved)


if __name__ == '__main__':
    SnowflakeExplode().run()
