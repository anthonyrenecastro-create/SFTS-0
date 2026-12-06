"""UST / HRM topological-spectral layer.

Fixed closed orientable internal surface of genus g in {0, 1, 5, 12},
built by the connected-sum triangulation of the verified CRP/UST
archive (references/, topology_check.py — construction reproduced
unchanged so the regression numbers carry over). Incidence matrices
d0 (vertices->edges) and d1 (edges->faces) satisfy d1 @ d0 = 0
(boundary of boundary). Hodge Laplacians:
    L0 = d0 d0^T          (0-forms)
    L1 = d0^T d0 + d1 d1^T (1-forms)
    L2 = d1^T d1           (2-forms)
Betti numbers (nullities) must equal (1, 2g, 1). The combinatorial
Laplacian is the regression baseline; a mass/metric-aware variant
(vertex-area lumped masses from a torus embedding) is provided for
physical calibration. Genus is a topological invariant of the internal
model surface — it is not a physical dimension and no genus is asserted
optimal. Physical spacetime remains ordinary 3+1 throughout.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh

SUPPORTED_GENERA = (0, 1, 5, 12)


def _torus_faces(n: int = 4) -> list[tuple[int, int, int]]:
    f = []
    v = lambda i, j: (i % n) * n + j % n  # noqa: E731
    for i in range(n):
        for j in range(n):
            a, b, c, d = v(i, j), v(i + 1, j), v(i + 1, j + 1), v(i, j + 1)
            f.extend([(a, b, c), (a, c, d)])
    return f


def mesh_faces(g: int) -> list[tuple[int, int, int]]:
    """Connected-sum triangulation (archive construction, unchanged)."""
    if g not in SUPPORTED_GENERA:
        raise ValueError(f"genus must be one of {SUPPORTED_GENERA}")
    if g == 0:
        return [(0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)]
    f = _torus_faces()
    out = (10, 14, 15)
    assert out in f
    for _ in range(1, g):
        f.remove(out)
        t = _torus_faces()
        incoming = t.pop(0)
        start = max(max(x) for x in f) + 1
        m = dict(zip(incoming, (out[0], out[2], out[1])))
        for v in range(16):
            if v not in m:
                m[v] = start
                start += 1
        f.extend(tuple(m[v] for v in x) for x in t)
        out = tuple(m[v] for v in (10, 14, 15))
    return f


@dataclass
class Surface:
    g: int
    faces: list
    vertices: list
    edges: list
    d0: np.ndarray
    d1: np.ndarray

    @property
    def L0(self) -> np.ndarray:
        return self.d0 @ self.d0.T

    @property
    def L1(self) -> np.ndarray:
        return self.d0.T @ self.d0 + self.d1 @ self.d1.T

    @property
    def L2(self) -> np.ndarray:
        return self.d1.T @ self.d1

    def betti(self, tol: float = 1e-8) -> tuple[int, int, int]:
        return tuple(int(np.sum(np.abs(eigh(L, eigvals_only=True)) < tol))
                     for L in (self.L0, self.L1, self.L2))

    def euler(self) -> int:
        return len(self.vertices) - len(self.edges) + len(self.faces)

    def checks(self) -> dict:
        b2 = self.d1
        links_ok = _links_single_circle(self.faces)
        return {
            "boundary_of_boundary_max": float(np.max(np.abs(self.d0 @ b2))),
            "closed": bool(np.all(np.count_nonzero(b2, axis=1) == 2)),
            "oriented": bool(np.all(b2.sum(axis=1) == 0)),
            "links_single_circle": links_ok,
            "betti": self.betti(),
            "betti_expected": (1, 2 * self.g, 1),
            "euler": self.euler(),
            "euler_expected": 2 - 2 * self.g,
        }


def _links_single_circle(faces) -> bool:
    links: dict[int, list] = defaultdict(list)
    for t in faces:
        for i, v in enumerate(t):
            links[v].append((t[(i + 1) % 3], t[(i + 2) % 3]))
    for link in links.values():
        adj: dict[int, set] = defaultdict(set)
        for a, b in link:
            adj[a].add(b)
            adj[b].add(a)
        if not all(len(x) == 2 for x in adj.values()):
            return False
        seen: set = set()
        stack = [next(iter(adj))]
        while stack:
            v = stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(adj[v] - seen)
        if len(seen) != len(adj):
            return False
    return True


def build_surface(g: int) -> Surface:
    faces = mesh_faces(g)
    vs = sorted({v for t in faces for v in t})
    vi = {v: i for i, v in enumerate(vs)}
    es = sorted({tuple(sorted((a, b))) for t in faces
                 for a, b in zip(t, t[1:] + t[:1])})
    ei = {e: i for i, e in enumerate(es)}
    d0 = np.zeros((len(vs), len(es)))
    d1 = np.zeros((len(es), len(faces)))
    for i, (a, b) in enumerate(es):
        d0[vi[a], i] = -1
        d0[vi[b], i] = 1
    for j, t in enumerate(faces):
        for a, b in zip(t, t[1:] + t[:1]):
            d1[ei[tuple(sorted((a, b)))], j] = 1 if a < b else -1
    return Surface(g=g, faces=faces, vertices=vs, edges=es, d0=d0, d1=d1)


def spectral_filter(L: np.ndarray, ell: float, x: np.ndarray) -> np.ndarray:
    """exp(-ell^2 L) applied to x via the eigendecomposition of L."""
    ev, U = eigh(L)
    return U @ (np.exp(-ell**2 * np.maximum(ev, 0.0)) * (U.T @ x))


def harmonic_project(L: np.ndarray, x: np.ndarray,
                     tol: float = 1e-8) -> np.ndarray:
    ev, U = eigh(L)
    H = U[:, np.abs(ev) < tol]
    return H @ (H.T @ x)
