#!/usr/bin/env python3
"""
Snowflake Stitching

Turns a branching path into one continuous path that covers every line of it
once, and doubles back over the least total length needed to get everywhere.

Select one or more paths, or groups of them, and run this. Each selected
group is routed on its own, and so is each set of selected paths that sit
side by side in the same group or layer. Within one of those, all the lines
are treated as one drawing:
  - lines are split where they cross, and where the end of one line touches
    the middle of another, and those points become junctions;
  - ends and crossings closer together than the join gap become one junction;
  - a line drawn twice in the same place counts once.

The route is the shortest walk that covers every line (the "route
inspection" problem with free start and end). The lines it has to cover
twice are chosen by a minimum-weight pairing of the junctions with an odd
number of lines, so the doubled length is the smallest possible. At each
junction the walk takes the straightest way on that still lets it finish.

For paths, the result replaces the first of them (same id and style) and
the others are removed. For a group, one new path takes the group's place
(the group's id, label, transform and spot in the document, with the style
and sewing settings of the first path inside it). If the lines fall into
pieces that do not touch, each piece becomes its own subpath, and Ink/Stitch
jumps between them.
"""
import heapq
import math

import inkex
from inkex import EffectExtension, Group, Layer, PathElement
from inkex.paths import CubicSuperPath, Path

try:
    import networkx
except ImportError:
    networkx = None

FLAT_SAMPLES = 32


# ---------------------------------------------------------------- geometry


def lerp(a, b, t):
    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)


def split_cubic(c, t):
    """De Casteljau split of a cubic at t. Returns (left, right)."""
    p0, p1, p2, p3 = c
    p01, p12, p23 = lerp(p0, p1, t), lerp(p1, p2, t), lerp(p2, p3, t)
    p012, p123 = lerp(p01, p12, t), lerp(p12, p23, t)
    m = lerp(p012, p123, t)
    return (p0, p01, p012, m), (m, p123, p23, p3)


def point_at(c, t):
    mt = 1 - t
    a, b, cc, d = mt ** 3, 3 * mt * mt * t, 3 * mt * t * t, t ** 3
    return (
        a * c[0][0] + b * c[1][0] + cc * c[2][0] + d * c[3][0],
        a * c[0][1] + b * c[1][1] + cc * c[2][1] + d * c[3][1],
    )


def deriv_at(c, t):
    mt = 1 - t
    a, b, cc = 3 * mt * mt, 6 * mt * t, 3 * t * t
    return (
        a * (c[1][0] - c[0][0]) + b * (c[2][0] - c[1][0]) + cc * (c[3][0] - c[2][0]),
        a * (c[1][1] - c[0][1]) + b * (c[2][1] - c[1][1]) + cc * (c[3][1] - c[2][1]),
    )


def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def flatten(c, n=FLAT_SAMPLES):
    return [point_at(c, i / n) for i in range(n + 1)]


def length(c):
    pts = flatten(c)
    return sum(dist(pts[i], pts[i + 1]) for i in range(len(pts) - 1))


def is_straight(c, tol):
    """True when both handles lie on the chord, so the segment draws as a line."""
    p0, p3 = c[0], c[3]
    chord = dist(p0, p3)
    if chord < 1e-12:
        return dist(c[1], p0) < tol and dist(c[2], p0) < tol
    for h in (c[1], c[2]):
        cross = (p3[0] - p0[0]) * (h[1] - p0[1]) - (p3[1] - p0[1]) * (h[0] - p0[0])
        if abs(cross) / chord > tol:
            return False
        along = ((h[0] - p0[0]) * (p3[0] - p0[0]) + (h[1] - p0[1]) * (p3[1] - p0[1])) / chord
        if along < -tol or along > chord + tol:
            return False
    return True


def tangent(c, at_start):
    """Unit direction of travel at the start (or end) of c, skipping a handle
    that sits on its node."""
    if at_start:
        cands = [(c[1], c[0]), (c[2], c[0]), (c[3], c[0])]
    else:
        cands = [(c[3], c[2]), (c[3], c[1]), (c[3], c[0])]
    for a, b in cands:
        d = dist(a, b)
        if d > 1e-9:
            return ((a[0] - b[0]) / d, (a[1] - b[1]) / d)
    return (0.0, 0.0)


def nearest_t(c, p):
    """Parameter of the point on c nearest p, and the distance to it."""
    pts = flatten(c)
    i = min(range(len(pts)), key=lambda k: dist(pts[k], p))
    t = i / (len(pts) - 1)
    for _ in range(20):
        q = point_at(c, t)
        d = deriv_at(c, t)
        dd = d[0] * d[0] + d[1] * d[1]
        if dd < 1e-18:
            break
        step = ((q[0] - p[0]) * d[0] + (q[1] - p[1]) * d[1]) / dd
        nt = min(max(t - step, 0.0), 1.0)
        if abs(nt - t) < 1e-12:
            t = nt
            break
        t = nt
    return t, dist(point_at(c, t), p)


def bbox(c, pad):
    xs = [p[0] for p in c]
    ys = [p[1] for p in c]
    return (min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad)


def boxes_meet(a, b):
    return not (a[2] < b[0] or b[2] < a[0] or a[3] < b[1] or b[3] < a[1])


def flatness(c):
    p0, p3 = c[0], c[3]
    chord = dist(p0, p3)
    if chord < 1e-12:
        return max(dist(c[1], p0), dist(c[2], p0))
    return max(
        abs((p3[0] - p0[0]) * (h[1] - p0[1]) - (p3[1] - p0[1]) * (h[0] - p0[0])) / chord
        for h in (c[1], c[2])
    )


def chord_hit(a0, a1, b0, b1):
    d1 = (a1[0] - a0[0], a1[1] - a0[1])
    d2 = (b1[0] - b0[0], b1[1] - b0[1])
    den = d1[0] * d2[1] - d1[1] * d2[0]
    if abs(den) < 1e-15:
        return None
    e = (b0[0] - a0[0], b0[1] - a0[1])
    s = (e[0] * d2[1] - e[1] * d2[0]) / den
    u = (e[0] * d1[1] - e[1] * d1[0]) / den
    if -1e-9 <= s <= 1 + 1e-9 and -1e-9 <= u <= 1 + 1e-9:
        return min(max(s, 0.0), 1.0), min(max(u, 0.0), 1.0)
    return None


def crossings(c1, c2, flat_tol, r1=(0.0, 1.0), r2=(0.0, 1.0), depth=0):
    """Parameters (t1, t2) where cubics c1 and c2 cross, by subdivision."""
    if not boxes_meet(bbox(c1, flat_tol), bbox(c2, flat_tol)):
        return []
    f1 = flatness(c1) < flat_tol
    f2 = flatness(c2) < flat_tol
    if (f1 and f2) or depth > 30:
        hit = chord_hit(c1[0], c1[3], c2[0], c2[3])
        if hit is None:
            return []
        p = lerp(c1[0], c1[3], hit[0])
        s = nearest_t(c1, p)[0]
        u = nearest_t(c2, p)[0]
        return [(r1[0] + s * (r1[1] - r1[0]), r2[0] + u * (r2[1] - r2[0]))]
    out = []
    h1 = [(c1, r1)] if f1 else [
        (half, rr) for half, rr in zip(
            split_cubic(c1, 0.5),
            ((r1[0], (r1[0] + r1[1]) / 2), ((r1[0] + r1[1]) / 2, r1[1])),
        )
    ]
    h2 = [(c2, r2)] if f2 else [
        (half, rr) for half, rr in zip(
            split_cubic(c2, 0.5),
            ((r2[0], (r2[0] + r2[1]) / 2), ((r2[0] + r2[1]) / 2, r2[1])),
        )
    ]
    for a, ra in h1:
        for b, rb in h2:
            out.extend(crossings(a, b, flat_tol, ra, rb, depth + 1))
    return out


def split_many(c, ts):
    """Split c at the sorted parameters ts. Returns the pieces in order."""
    pieces = []
    rest = c
    done = 0.0
    for t in ts:
        local = (t - done) / (1.0 - done)
        left, rest = split_cubic(rest, local)
        pieces.append(left)
        done = t
    pieces.append(rest)
    return pieces


# ---------------------------------------------------------------- graph


class Edge:
    __slots__ = ("a", "b", "c", "length")

    def __init__(self, a, b, c):
        self.a, self.b, self.c = a, b, c
        self.length = length(c)

    def other(self, n):
        return self.b if n == self.a else self.a

    def oriented(self, start):
        """The cubic as walked starting from node `start`."""
        if start == self.a:
            return self.c
        return (self.c[3], self.c[2], self.c[1], self.c[0])


def build_graph(segments, tol):
    """segments: list of cubics. Returns (node points, edges)."""
    n = len(segments)
    boxes = [bbox(c, tol) for c in segments]
    cuts = [[] for _ in range(n)]
    flat_tol = max(tol * 0.01, 1e-7)

    for i in range(n):
        for j in range(i + 1, n):
            if not boxes_meet(boxes[i], boxes[j]):
                continue
            for t1, t2 in crossings(segments[i], segments[j], flat_tol):
                cuts[i].append(t1)
                cuts[j].append(t2)
            # An end of one segment that touches the other one.
            for e, o in ((i, j), (j, i)):
                for end in (segments[e][0], segments[e][3]):
                    t, d = nearest_t(segments[o], end)
                    if d <= tol:
                        cuts[o].append(t)

    pieces = []
    for i, c in enumerate(segments):
        seg_len = max(length(c), 1e-12)
        ts = []
        for t in sorted(cuts[i]):
            # A cut at or right next to an end, or next to the last cut, adds
            # nothing: those points are joined by clustering below.
            if t * seg_len <= tol or (1 - t) * seg_len <= tol:
                continue
            if ts and (t - ts[-1]) * seg_len <= tol:
                continue
            ts.append(t)
        pieces.extend(split_many(c, ts))

    # Cluster the piece ends into nodes.
    ends = []
    for c in pieces:
        ends.append(c[0])
        ends.append(c[3])
    parent = list(range(len(ends)))

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    cell = max(tol, 1e-9)
    grid = {}
    for k, p in enumerate(ends):
        gx, gy = int(math.floor(p[0] / cell)), int(math.floor(p[1] / cell))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for m in grid.get((gx + dx, gy + dy), ()):
                    if dist(ends[m], p) <= tol:
                        parent[find(k)] = find(m)
        grid.setdefault((gx, gy), []).append(k)

    roots = {}
    sums = {}
    for k, p in enumerate(ends):
        r = find(k)
        s = sums.setdefault(r, [0.0, 0.0, 0])
        s[0] += p[0]
        s[1] += p[1]
        s[2] += 1
    nodes = []
    for r, (sx, sy, cnt) in sums.items():
        roots[r] = len(nodes)
        nodes.append((sx / cnt, sy / cnt))

    edges = []
    for idx, c in enumerate(pieces):
        a = roots[find(2 * idx)]
        b = roots[find(2 * idx + 1)]
        pa, pb = nodes[a], nodes[b]
        # Move the ends (and their handles with them) onto the node.
        da = (pa[0] - c[0][0], pa[1] - c[0][1])
        db = (pb[0] - c[3][0], pb[1] - c[3][1])
        c = (
            pa,
            (c[1][0] + da[0], c[1][1] + da[1]),
            (c[2][0] + db[0], c[2][1] + db[1]),
            pb,
        )
        if a == b and length(c) <= 2 * tol:
            continue
        edges.append(Edge(a, b, c))

    # A line drawn twice in the same place counts once.
    kept = []
    seen = {}
    for e in edges:
        key = (min(e.a, e.b), max(e.a, e.b))
        mid = point_at(e.c, 0.5)
        dup = False
        for other in seen.get(key, ()):
            if abs(other.length - e.length) <= 2 * tol and dist(point_at(other.c, 0.5), mid) <= tol:
                dup = True
                break
        if not dup:
            seen.setdefault(key, []).append(e)
            kept.append(e)
    return nodes, kept


def components(node_count, edges):
    adj = [[] for _ in range(node_count)]
    for k, e in enumerate(edges):
        adj[e.a].append(k)
        adj[e.b].append(k)
    seen = [False] * node_count
    comps = []
    for s in range(node_count):
        if seen[s] or not adj[s]:
            continue
        seen[s] = True
        stack = [s]
        nodes, eids = [], set()
        while stack:
            u = stack.pop()
            nodes.append(u)
            for k in adj[u]:
                eids.add(k)
                v = edges[k].other(u)
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        comps.append((nodes, sorted(eids)))
    return comps


def dijkstra(src, adj, edges, step):
    """Shortest distances from src. Each edge also costs `step`, so among
    routes of equal length the one doubling fewer pieces wins."""
    best = {src: 0.0}
    via = {}
    heap = [(0.0, src)]
    while heap:
        d, u = heapq.heappop(heap)
        if d > best.get(u, math.inf):
            continue
        for k in adj[u]:
            v = edges[k].other(u)
            nd = d + edges[k].length + step
            if nd < best.get(v, math.inf):
                best[v] = nd
                via[v] = (u, k)
                heapq.heappush(heap, (nd, v))
    return best, via


def pair_odd(odd, cost):
    """Pairs the odd nodes so the total cost is least, leaving two unpaired
    (the walk's two ends). Returns (pairs, ends)."""
    if networkx is not None:
        g = networkx.Graph()
        ends = ("end-a", "end-b")
        for i, u in enumerate(odd):
            for v in odd[i + 1:]:
                g.add_edge(u, v, weight=cost[u][v])
            for e in ends:
                g.add_edge(u, e, weight=0.0)
        g.add_edge(*ends, weight=0.0)
        pairs, loose = [], []
        for u, v in networkx.min_weight_matching(g):
            if u in ends and v in ends:
                continue
            if u in ends or v in ends:
                loose.append(v if u in ends else u)
            else:
                pairs.append((u, v))
        return pairs, loose

    # No networkx: cheapest pairs first, then swap partners while it helps.
    left = set(odd)
    pairs = []
    cand = sorted(
        (cost[u][v], u, v) for i, u in enumerate(odd) for v in odd[i + 1:]
    )
    for _c, u, v in cand:
        if len(left) <= 2:
            break
        if u in left and v in left:
            pairs.append((u, v))
            left -= {u, v}
    loose = list(left)
    improved = True
    while improved:
        improved = False
        for i in range(len(pairs)):
            for j in range(i + 1, len(pairs)):
                a, b = pairs[i]
                c, d = pairs[j]
                now = cost[a][b] + cost[c][d]
                for x, y in (((a, c), (b, d)), ((a, d), (b, c))):
                    if cost[x[0]][x[1]] + cost[y[0]][y[1]] < now - 1e-12:
                        pairs[i], pairs[j] = x, y
                        improved = True
                        break
            for k, e in enumerate(loose):
                a, b = pairs[i]
                if cost[e][b] < cost[a][b] - 1e-12:
                    pairs[i], loose[k] = (e, b), a
                    improved = True
                elif cost[a][e] < cost[a][b] - 1e-12:
                    pairs[i], loose[k] = (a, e), b
                    improved = True
    return pairs, loose


def walk(nodes, edges, eids, start):
    """Fleury's walk over the edge instances eids (an edge id listed twice is
    walked twice), taking the straightest way on that is not a bridge."""
    remaining = {}
    adj = {}
    for k in eids:
        remaining[k] = remaining.get(k, 0) + 1
    for k in remaining:
        e = edges[k]
        adj.setdefault(e.a, set()).add(k)
        adj.setdefault(e.b, set()).add(k)

    def reachable(src, dst):
        seen = {src}
        stack = [src]
        while stack:
            u = stack.pop()
            if u == dst:
                return True
            for k in adj.get(u, ()):
                v = edges[k].other(u)
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        return False

    def take(k):
        remaining[k] -= 1
        if remaining[k] == 0:
            e = edges[k]
            adj[e.a].discard(k)
            adj[e.b].discard(k)

    def is_bridge(u, k):
        if remaining[k] > 1:
            return False
        v = edges[k].other(u)
        take(k)
        ok = reachable(u, v)
        remaining[k] += 1
        adj[edges[k].a].add(k)
        adj[edges[k].b].add(k)
        return not ok

    route = []
    u = start
    heading = None
    total = sum(remaining.values())
    while len(route) < total:
        options = list(adj.get(u, ()))
        if not options:
            break
        if len(options) > 1:
            safe = [k for k in options if not is_bridge(u, k)]
            if safe:
                options = safe

        def turn(k):
            if heading is None:
                return 0.0
            out = tangent(edges[k].oriented(u), True)
            return -(heading[0] * out[0] + heading[1] * out[1])

        k = min(options, key=lambda k: (turn(k), k))
        c = edges[k].oriented(u)
        route.append(c)
        heading = tangent(c, False)
        take(k)
        u = edges[k].other(u)
    return route


def plan(nodes, edges, near):
    """One route per connected piece, nearest piece first from `near`."""
    adj = [[] for _ in range(len(nodes))]
    for k, e in enumerate(edges):
        adj[e.a].append(k)
        adj[e.b].append(k)
    total = sum(e.length for e in edges)
    step = total * 1e-9

    routes = []
    doubled = 0.0
    for comp_nodes, comp_eids in components(len(nodes), edges):
        degree = {}
        for k in comp_eids:
            degree[edges[k].a] = degree.get(edges[k].a, 0) + 1
            degree[edges[k].b] = degree.get(edges[k].b, 0) + 1
        odd = sorted(n for n in comp_nodes if degree.get(n, 0) % 2)
        cost, paths = {}, {}
        for u in odd:
            best, via = dijkstra(u, adj, edges, step)
            cost[u] = best
            paths[u] = via
        pairs, loose = pair_odd(odd, cost) if odd else ([], [])

        instances = list(comp_eids)
        for u, v in pairs:
            via = paths[u]
            n = v
            while n != u:
                prev, k = via[n]
                instances.append(k)
                doubled += edges[k].length
                n = prev
        if loose:
            starts = loose
        else:
            starts = comp_nodes
        routes.append((starts, instances))

    ordered = []
    pos = near
    pending = list(routes)
    while pending:
        best = min(
            ((dist(nodes[s], pos), i, s) for i, (starts, _) in enumerate(pending) for s in starts)
        )
        _d, i, s = best
        starts, instances = pending.pop(i)
        route = walk(nodes, edges, instances, s)
        ordered.append(route)
        pos = route[-1][3] if route else nodes[s]
    return ordered, doubled, total


# ---------------------------------------------------------------- extension


def selected_items(svg):
    """Splits the selection into items that are each routed on their own.

    A selected group is one item, made of every path inside it. Selected
    paths that sit side by side in the same group (or layer) are one item
    together, as one drawing. Anything inside another selected item is part
    of that item. A whole layer is not routed. Returns a list of
    (element, paths, is_group)."""
    chosen = list(svg.selection.values())
    marked = set(chosen)
    items = []
    by_parent = {}
    for el in chosen:
        if any(a in marked for a in el.iterancestors()):
            continue
        if isinstance(el, Layer):
            items.append((el, [], True))
        elif isinstance(el, Group):
            paths = [d for d in el.iterdescendants() if isinstance(d, PathElement)]
            items.append((el, paths, True))
        elif isinstance(el, PathElement):
            parent = el.getparent()
            if parent in by_parent:
                by_parent[parent][1].append(el)
            else:
                item = (el, [el], False)
                by_parent[parent] = item
                items.append(item)
    return items


def route_paths(paths, frame, frame_is_first, gap_uu):
    """Routes the lines of `paths` as one drawing. Returns (d, pieces), with
    d in the coordinates of `frame` (a composed transform). When
    frame_is_first, the first path already uses those coordinates."""
    to_local = -frame
    segments = []
    first_point = None
    for n, e in enumerate(paths):
        p = e.path.to_absolute()
        if not (frame_is_first and n == 0):
            p = p.transform(to_local @ e.composed_transform())
        for sub in CubicSuperPath(p):
            for i in range(len(sub) - 1):
                c = (
                    tuple(sub[i][1]),
                    tuple(sub[i][2]),
                    tuple(sub[i + 1][0]),
                    tuple(sub[i + 1][1]),
                )
                if first_point is None:
                    first_point = c[0]
                segments.append(c)
    if not segments:
        return None, 0

    # The join gap, from document units to this frame's own units.
    m = frame.matrix
    scale = math.sqrt(abs(m[0][0] * m[1][1] - m[0][1] * m[1][0])) or 1.0
    tol = max(gap_uu / scale, 1e-6)

    nodes, edges = build_graph(segments, tol)
    if not edges:
        return None, 0
    routes, _doubled, _total = plan(nodes, edges, first_point)

    straight_tol = tol * 0.01
    parts = []
    for route in routes:
        parts.append(f"M {route[0][0][0]:.10g} {route[0][0][1]:.10g}")
        for c in route:
            if is_straight(c, straight_tol):
                parts.append(f"L {c[3][0]:.10g} {c[3][1]:.10g}")
            else:
                parts.append(
                    "C " + " ".join(f"{v:.10g}" for p in c[1:] for v in p)
                )
    return str(Path(" ".join(parts))), len(routes)


# Attributes of a path that describe its shape, not how it is sewn.
SHAPE_ATTRS = {
    "id", "d", "transform", "style",
    inkex.addNS("nodetypes", "sodipodi"),
    inkex.addNS("type", "sodipodi"),
    inkex.addNS("original-d", "inkscape"),
    inkex.addNS("path-effect", "inkscape"),
}


def replace_group(group, paths, d):
    """A new path with the result takes the group's place: same id, label,
    transform and spot in the document. It keeps the sewing settings of the
    first path inside, and that path's style as the group showed it."""
    first = paths[0]
    new = PathElement()
    for key, value in first.attrib.items():
        if key not in SHAPE_ATTRS:
            new.set(key, value)
    style = inkex.Style(group.get("style") or "")
    chain = []
    a = first.getparent()
    while a is not group:
        chain.append(a)
        a = a.getparent()
    for a in reversed(chain):
        style.update(inkex.Style(a.get("style") or ""))
    style.update(inkex.Style(first.get("style") or ""))
    if str(style):
        new.set("style", str(style))
    if group.get("transform"):
        new.set("transform", group.get("transform"))
    label = group.get(inkex.addNS("label", "inkscape"))
    if label is not None:
        new.set(inkex.addNS("label", "inkscape"), label)
    new.set("d", d)
    gid = group.get("id")
    parent = group.getparent()
    parent.insert(parent.index(group), new)
    group.delete()
    if gid:
        new.set("id", gid)
    return new


class SnowflakeStitching(EffectExtension):
    def add_arguments(self, pars):
        pars.add_argument("--gap", type=float, default=0.1)

    def effect(self):
        items = selected_items(self.svg)
        if not any(paths for _el, paths, _g in items):
            raise inkex.AbortExtension(
                "Select the branching path (or paths, or a group of them) first.")
        for _el, paths, _g in items:
            for e in paths:
                if e.get("inkscape:original-d") is not None:
                    raise inkex.AbortExtension(
                        f"{e.get_id()}: has a path effect. Use Path > Object to Path "
                        "on it first, then run this again."
                    )

        gap_uu = self.svg.unittouu(f"{self.options.gap}mm")
        split = []
        empty = []
        for el, paths, is_group in items:
            if isinstance(el, Layer):
                empty.append(el.get_id())
                continue
            if not paths:
                empty.append(el.get_id())
                continue
            if is_group:
                d, pieces = route_paths(paths, el.composed_transform(), False, gap_uu)
            else:
                d, pieces = route_paths(paths, el.composed_transform(), True, gap_uu)
            if d is None:
                empty.append(el.get_id())
                continue
            if is_group:
                replace_group(el, paths, d)
            else:
                el.set("d", d)
                el.set("sodipodi:nodetypes", None)
                for e in paths[1:]:
                    e.delete()
            if pieces > 1:
                split.append((el.get_id(), pieces))

        if len(empty) == len(items):
            raise inkex.AbortExtension("The selected path has no lines in it.")
        if empty:
            inkex.errormsg(
                "Not routed (a layer, or no lines in it): " + ", ".join(empty)
                + ". Left as it was.")
        for name, pieces in split:
            inkex.errormsg(
                f"{name}: the lines fall into {pieces} pieces that do not touch "
                "each other, so the result has that many subpaths and Ink/Stitch "
                "will jump between them. A larger join gap may connect them."
            )


if __name__ == "__main__":
    SnowflakeStitching().run()
