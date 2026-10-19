#!/usr/bin/env python3
"""
Snowflake Explode

Pulls apart the passes of a route that runs over the same line more than
once (as a Snowflake Stitching result does wherever it doubles back), so the
route can be followed by eye.

Every straight piece of the route that is covered k times gets k lanes side
by side, the separation apart, centred on the original line; each pass takes
the next lane in route order. Pieces covered once stay where they are. Where
the route turns, the node goes to the corner where its two lanes meet. At a
U-turn (an arm tip) the node becomes two, one at the end of each lane, so
the lanes stay parallel and the tip is a short flat end.

This changes the path itself. It is meant for looking at the route, not for
sewing.
"""
import math

import inkex
from inkex import EffectExtension, PathElement
from inkex.paths import CubicSuperPath

PARALLEL = 0.2       # |sin| of the turn angle below which lanes are averaged
MITER_LIMIT = 4.0    # longest corner offset, in separations


def key_point(p, tol):
    return (round(p[0] / tol), round(p[1] / tol))


def corner(p, d1, o1, d2, o2, sep):
    """Where lane p+o1 along d1 meets lane p+o2 along d2."""
    if o1 == (0.0, 0.0) and o2 == (0.0, 0.0):
        return p
    cross = d1[0] * d2[1] - d1[1] * d2[0]
    avg = (p[0] + (o1[0] + o2[0]) / 2, p[1] + (o1[1] + o2[1]) / 2)
    if abs(cross) < PARALLEL:
        return avg
    # p + o1 + t*d1 = p + o2 + s*d2
    rx, ry = o2[0] - o1[0], o2[1] - o1[1]
    t = (rx * d2[1] - ry * d2[0]) / cross
    q = (p[0] + o1[0] + t * d1[0], p[1] + o1[1] + t * d1[1])
    if math.dist(q, p) > MITER_LIMIT * sep:
        return avg
    return q


def shifted(node, move):
    """A copy of a node (handle, point, handle) moved by move."""
    return [[part[0] + move[0], part[1] + move[1]] for part in node]


class SnowflakeExplode(EffectExtension):

    def add_arguments(self, pars):
        pars.add_argument('--separation', type=float, default=0.15)

    def effect(self):
        paths = [el for el in self.svg.selection.values() if isinstance(el, PathElement)]
        if not paths:
            raise inkex.AbortExtension('Select one or more paths first.')
        sep = self.svg.unittouu(f'{self.options.separation}mm')
        if sep <= 0:
            raise inkex.AbortExtension('The separation must be more than 0.')

        csps = [CubicSuperPath(el.path.to_absolute().transform(el.composed_transform()))
                for el in paths]
        size = max((abs(c) for csp in csps for sub in csp for n in sub for c in n[1]),
                   default=1.0)
        tol = max(size, 1.0) * 1e-7

        # Every straight piece, in route order: (path, subpath, node index).
        pieces = []
        for pi, csp in enumerate(csps):
            for si, sub in enumerate(csp):
                for ni in range(len(sub) - 1):
                    a, b = sub[ni][1], sub[ni + 1][1]
                    if math.dist(a, b) > tol:
                        pieces.append((pi, si, ni))

        def ends(piece):
            pi, si, ni = piece
            sub = csps[pi][si]
            return tuple(sub[ni][1]), tuple(sub[ni + 1][1])

        by_line = {}
        for piece in pieces:
            a, b = ends(piece)
            ka, kb = key_point(a, tol), key_point(b, tol)
            by_line.setdefault((min(ka, kb), max(ka, kb)), []).append(piece)

        offset = {}   # piece -> (dx, dy)
        doubled = 0
        for (ka, kb), group in by_line.items():
            if len(group) == 1:
                offset[group[0]] = (0.0, 0.0)
                continue
            doubled += 1
            a, b = ends(group[0])
            if key_point(a, tol) != ka:
                a, b = b, a
            length = math.dist(a, b)
            nx, ny = -(b[1] - a[1]) / length, (b[0] - a[0]) / length
            k = len(group)
            for m, piece in enumerate(group):
                lane = (m - (k - 1) / 2) * sep
                offset[piece] = (nx * lane, ny * lane)

        if not doubled:
            self.msg('No line in the selection is covered more than once; nothing to pull apart.')
            return

        for pi, csp in enumerate(csps):
            for si, sub in enumerate(csp):
                n = len(sub)
                closed = n > 2 and math.dist(sub[0][1], sub[-1][1]) <= tol
                new_sub = []
                for ni in range(n):
                    before = (pi, si, ni - 1) if ni > 0 else ((pi, si, n - 2) if closed else None)
                    after = (pi, si, ni) if ni < n - 1 else ((pi, si, 0) if closed else None)
                    before = before if before in offset else None
                    after = after if after in offset else None
                    p = tuple(sub[ni][1])
                    if before and after:
                        a0, a1 = ends(before)
                        b0, b1 = ends(after)
                        l1, l2 = math.dist(a0, a1), math.dist(b0, b1)
                        d1 = ((a1[0] - a0[0]) / l1, (a1[1] - a0[1]) / l1)
                        d2 = ((b1[0] - b0[0]) / l2, (b1[1] - b0[1]) / l2)
                        o1, o2 = offset[before], offset[after]
                        if d1[0] * d2[0] + d1[1] * d2[1] < -0.9 and o1 != o2:
                            # U-turn: one node at the end of each lane
                            for o in (o1, o2):
                                new_sub.append(shifted(sub[ni], o))
                            continue
                        q = corner(p, d1, o1, d2, o2, sep)
                    elif before or after:
                        o = offset[before or after]
                        q = (p[0] + o[0], p[1] + o[1])
                    else:
                        q = p
                    new_sub.append(shifted(sub[ni], (q[0] - p[0], q[1] - p[1])))
                sub[:] = new_sub

        for el, csp in zip(paths, csps):
            el.path = csp.to_path().transform(-el.composed_transform())


if __name__ == '__main__':
    SnowflakeExplode().run()
