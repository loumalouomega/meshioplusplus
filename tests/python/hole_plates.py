"""Drilled plates for the hole tests: a closed skin built in code, segmented
and fitted (``recognize_holes``, the CAD editor's hole patterns)."""

import numpy as np

import meshioplusplus as mp


def circle(x, y, r, n=32):
    a = 2 * np.pi * np.arange(n) / n
    return np.column_stack([x + r * np.cos(a), y + r * np.sin(a)])


class _Soup:
    def __init__(self):
        self.points, self.tris, self.index = [], [], {}

    def add(self, *corners):
        for p in corners:
            key = tuple(round(float(v) * 1e7) for v in p)
            if key not in self.index:
                self.index[key] = len(self.points)
                self.points.append([float(v) for v in p])
            self.tris.append(self.index[key])

    def face(self, loops, z, up):
        flat = mp.triangulate_polygon_2d(loops[0], loops[1:])
        for tri in flat.cells[0].data:
            p = np.column_stack([flat.points[tri][:, :2], np.full(3, z)])
            (ax, ay), (bx, by) = p[1, :2] - p[0, :2], p[2, :2] - p[0, :2]
            self.add(*(p if (ax * by - ay * bx > 0) == up else p[::-1]))

    def wall(self, loop, low, high, outward):
        for a, b in ((low, (low + high) / 2), ((low + high) / 2, high)):
            for p, q in zip(loop, np.roll(loop, -1, axis=0)):
                quad = [(*p, a), (*q, a), (*q, b), (*p, b)]
                if not outward:
                    quad.reverse()
                self.add(quad[0], quad[1], quad[2])
                self.add(quad[0], quad[2], quad[3])


def plate(holes, bosses=(), size=(60.0, 40.0, 5.0), segments=32):
    """``holes``: ``(x, y, radius[, depth])``, through without a depth;
    ``bosses``: ``(x, y, radius, height)`` standing on the top."""
    w, h, t = size
    outline = np.array([[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]])
    top, bottom, soup = [outline], [outline], _Soup()
    soup.wall(outline, 0.0, t, True)
    for x, y, r, *depth in holes:
        loop = circle(x, y, r, segments)
        low = t - depth[0] if depth else 0.0
        top.append(loop)
        soup.wall(loop, low, t, False)
        if depth:
            soup.face([loop], low, True)
        else:
            bottom.append(loop)
    for x, y, r, height in bosses:
        loop = circle(x, y, r, segments)
        top.append(loop)
        soup.wall(loop, t, t + height, True)
        soup.face([loop], t + height, True)
    soup.face(top, t, True)
    soup.face(bottom, 0.0, False)
    return mp.Mesh(
        np.array(soup.points), [("triangle", np.reshape(soup.tris, (-1, 3)))]
    )


def fitted(skin, tolerance=1e-5):
    return mp.fit_primitives(mp.segment(skin), tolerance=tolerance)


GRID = [(10 + 20 * i, 12 + 16 * j, 3.0) for j in range(2) for i in range(3)]


def ring(n, radius=14.0, phase=0.2, hole=3.0):
    a = phase + 2 * np.pi * np.arange(n) / n
    return [(30 + radius * np.cos(v), 20 + radius * np.sin(v), hole) for v in a]
