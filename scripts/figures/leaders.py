"""Leader-line layout check for annotated scatter plots.

check(ax, links, min_px) raises AssertionError if any two leader lines cross, or if a leader line
passes within min_px display pixels of another labeled point. links is a list of
(name, (x, y) point, (tx, ty) label position) in data coordinates; call it after the axis limits
are final.
"""
import numpy as np


def _px(ax, xy):
    return np.asarray(ax.transData.transform(np.asarray(xy, float)))


def _cross(p1, p2, q1, q2):
    def o(a, b, c):
        return np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    return o(p1, p2, q1) * o(p1, p2, q2) < 0 and o(q1, q2, p1) * o(q1, q2, p2) < 0


def _dist(p, a, b):
    ab, ap = b - a, p - a
    t = np.clip(ap @ ab / max(ab @ ab, 1e-9), 0, 1)
    return float(np.linalg.norm(ap - t * ab))


def problems(ax, links, min_px=12):
    segs = [(n, _px(ax, p), _px(ax, t)) for n, p, t in links]
    out = []
    for i in range(len(segs)):
        for j in range(i + 1, len(segs)):
            a, b = segs[i], segs[j]
            if _cross(a[1], a[2], b[1], b[2]):
                out.append('leader lines of %s and %s cross' % (a[0], b[0]))
    for n, p, t in segs:
        for m, q, _ in segs:
            if m != n and _dist(q, p, t) < min_px and np.linalg.norm(q - p) > min_px:
                out.append('leader line of %s passes within %.0f px of the %s point' % (n, _dist(q, p, t), m))
    return out


def check(ax, links, min_px=12):
    pr = problems(ax, links, min_px)
    assert not pr, '; '.join(pr)
    return len(links)
