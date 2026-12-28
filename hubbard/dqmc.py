"""Finite-temperature half-filled square-lattice determinant Monte Carlo.

Nearest neighbors only, hopping and k_B = 1, even L, grand canonical, mu=U/2.
After particle-hole transformation of the second spin, both determinants
are real and identical. All HS averages here are at a *finite* time step.
"""

import ctypes
import math
from pathlib import Path

import numpy as np
from scipy.linalg import qr


def update_python(g, s, uniforms, field):
    """Flip HS signs in place and update the cyclic equal-time Green matrix."""
    count = 0
    pos = math.exp(2 * field)
    for i in range(len(s)):
        prefactor = pos if s[i] > 0 else 1 / pos
        gamma = 1 / prefactor - 1
        r = 1 + gamma * (1 - g[i, i])
        ratio = prefactor * r * r
        if uniforms[i] < ratio / (1 + ratio):
            count += 1
            s[i] = -s[i]
            v = -g[i].copy()
            v[i] += 1
            g -= np.outer(g[:, i], v * (gamma / r))
    return count


def compiled(library):
    """Load only an explicitly selected, locally compiled update.cpp."""
    routine = ctypes.CDLL(str(Path(library).resolve())).heatbath
    ptr = np.ctypeslib.ndpointer
    flags = ("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")
    routine.argtypes = (
        ctypes.c_int,
        ptr(np.float64, ndim=2, flags=flags),
        ptr(np.float64, ndim=1, flags=flags),
        ptr(np.float64, ndim=1, flags=flags[:2]),
        ctypes.c_double,
    )
    routine.restype = ctypes.c_int

    def update(g, s, uniforms, field):
        n = len(s)
        if g.shape != (n, n) or uniforms.shape != (n,) or not 0 < n < 32768:
            raise ValueError("inconsistent local update dimensions")
        return routine(n, g, s, uniforms, field)

    return update


def advance(chunk, qdt):
    """Pivot columns to avoid mixing growing and decaying singular directions."""
    q, d, t = qdt
    u, r, p = qr((chunk @ q) * d, pivoting=True, check_finite=False)
    scale = abs(r.diagonal())
    if scale.min() <= 0 or not np.isfinite(scale).all():
        raise FloatingPointError("breakdown of the pivoted QR decomposition")
    return u, scale, (r / scale[:, None]) @ t[p]


def greens(left, right_t, displaced=False):
    """G=(I+LR)^-1, X=GL, Y=RG given QDT factors of L and R^T.

    Use two-sided scaling before summing identity and product. No long
    chain of slice matrices or their inverses is materialized.
    """
    ql, dl, tl = left
    qr_, dr, tr = right_t
    a = ql.T / np.maximum(dl, 1)[:, None]
    b = qr_ / np.maximum(dr, 1)
    c = np.minimum(dl, 1)[:, None] * tl
    d = tr.T * np.minimum(dr, 1)
    inv = np.linalg.inv(a @ b + c @ d)
    if displaced:
        return b @ inv @ c, d @ inv @ a
    return b @ inv @ a


def logdet(qdt):
    """Log |det(1+P)| for any QDT decomposition of P or its transpose."""
    q, d, t = qdt
    scale = np.maximum(d, 1)
    val = q.T / scale[:, None] + np.minimum(d, 1)[:, None] * t
    return np.linalg.slogdet(val)[1] + np.log(scale).sum()


class Square:
    """Periodic L by L. For the 2 by 2 test each link is counted once (z=2)."""

    def __init__(self, size):
        if size % 2 or size < 2:
            raise ValueError("even side length required")
        self.size = size
        self.n = n = size**2
        rows, cols = np.indices((size, size)).reshape(2, -1)
        x = (cols[:, None] - cols) % size
        y = (rows[:, None] - rows) % size
        x = np.minimum(x, size - x)
        y = np.minimum(y, size - y)
        # Point-group projection to inequivalent absolute displacements.
        keys = np.minimum(x, y) * size + np.maximum(x, y)
        _, ind, cnt = np.unique(keys.ravel(), return_inverse=True, return_counts=True)
        self.displacements = ind
        self.tally = cnt
        self.first_row = ind[:n].reshape(size, size)
        self.eps = (-1.0) ** (rows + cols)
        hor = ((x == 1) & (y == 0)).astype(float)
        ver = ((y == 1) & (x == 0)).astype(float)
        self.adj = hor + ver
        self.i, self.j = np.nonzero(self.adj)
        self.forms = np.array([self.adj, hor - ver]) / np.linalg.norm(self.adj)
        fk = np.fft.fft2(self.forms[:, 0, :].reshape(2, size, size))
        self.weight = abs(fk) ** 2

    def kinetic(self, step):
        e, q = np.linalg.eigh(self.adj)
        return (q * np.exp(step * e)) @ q.T

    def bubble(self, averaged_propagator, dt):
        """Evaluate only after averaging the one-body Green over HS fields."""
        gk = np.fft.fft2(averaged_propagator[:, self.first_row])
        return dt * np.sum(self.weight * (abs(gk) ** 2).sum(axis=0), axis=(1, 2))

    def static(self, g):
        """Physical equal-time observables at this HS cut after undoing PH."""
        i, j = self.i, self.j
        m = 0.5 - g.diagonal()
        single = 0.5 + 2 * np.mean(m**2)
        cov = -2 * np.mean(g[i, j] * g[j, i])
        cz = -4 * np.mean(m[i] * m[j]) - cov
        ct = 2 * np.mean(g[i, j] ** 2)
        kinetic = -np.mean(g[i, j])
        return np.array([single, cz, ct, cov, kinetic])

    def channels(self, x, y):
        """Spin-averaged G(τ) and both singlet C_F(τ) on a fixed HS field."""
        # Down propagator D=E Y^T E. The full susceptibility uses <X D>,
        # whereas the bubble needs the product of separately averaged legs.
        down = self.eps[:, None] * y.transpose(0, 2, 1) * self.eps
        g = (x + down) / 2
        legs = np.array([np.bincount(self.displacements, a.ravel()) for a in g]) / self.tally
        pairs = np.array([np.einsum("tij,tij->t", f @ x @ f, down) for f in self.forms])
        return pairs, legs


OBS = ("single", "cz", "ct", "cov", "kinetic", "chi_s", "chi_d", "mid_s", "mid_d", "end_s", "end_d")


class DQMC:
    """Local heat-bath updates alternating with independent stabilized rebuilds."""

    def __init__(self, size, u, temp, slices, block, seed, update=update_python):
        if u < 0 or temp <= 0 or slices < 2 or slices % 2 or block < 1 or slices % block:
            raise ValueError("need U>=0, T>0, even time slices divisible by block")
        self.graph = Square(size)
        self.slices = slices
        self.block = block
        self.dt = 1.0 / (temp * slices)
        self.lam = math.acosh(math.exp(self.dt * u / 2))
        self.rng = np.random.default_rng(seed)
        self.signs = self.rng.choice([-1.0, 1.0], size=(slices, self.graph.n))
        self.update = update
        self.half, self.undo = (self.graph.kinetic(a * self.dt) for a in (0.5, -0.5))
        self.k, self.kinv = self.half @ self.half, self.undo @ self.undo
        eye = np.eye(self.graph.n)
        self.unit = (eye, np.ones(self.graph.n), eye)
        self.stops = range(0, slices, block)

    def chunks(self):
        """All short forward products B_{j+r} ... B_{j+1}, B=D K."""
        step = self.k * np.exp(self.lam * self.signs)[:, :, None]
        piece = step[:: self.block]
        for j in range(1, self.block):
            piece = step[j :: self.block] @ piece
        return piece

    def suffixes(self, chunks):
        result = [self.unit]
        for mat in chunks[::-1]:
            result.append(advance(mat.T, result[-1]))
        return result[::-1]

    def column_move(self, right, site, random):
        """Symmetric proposal reversing a whole field world line, before a sweep."""
        exponent = 2 * self.lam * self.signs[:, site].sum()
        self.signs[:, site] *= -1
        proposal = self.suffixes(self.chunks())
        log_ratio = exponent + 2 * (logdet(proposal[0]) - logdet(right[0]))
        if random < math.exp(min(0, log_ratio)):
            return proposal, True
        self.signs[:, site] *= -1
        return right, False

    def sweep(self, column=False):
        """One full space-time sweep. Return fraction flipped and max relative drift."""
        random = self.rng.random(self.signs.shape)
        left = self.unit
        right = self.suffixes(self.chunks())
        self.changed = False
        if column:
            right, self.changed = self.column_move(
                right, self.rng.integers(self.graph.n), self.rng.random()
            )
        g = greens(left, right[0])
        drift, count = 0.0, 0
        for k, start in enumerate(self.stops):
            product = None
            for j in range(start, start + self.block):
                signs = self.signs[j]
                d = np.exp(self.lam * signs)
                g = (d[:, None] * self.k) @ g @ (self.kinv / d)
                count += self.update(g, signs, random[j], self.lam)
                b = np.exp(self.lam * signs)[:, None] * self.k
                product = b if product is None else b @ product
            left = advance(product, left)
            fresh = greens(left, right[k + 1])
            err = abs(fresh - g).max() / max(1, abs(fresh).max())
            if not np.isfinite(err):
                raise FloatingPointError("nonfinite update")
            drift = max(drift, err)
            g = fresh
        return count / self.signs.size, drift

    def displaced(self):
        """All time slices from one origin, at symmetric kinetic half steps."""
        chunks = self.chunks()
        right = self.suffixes(chunks)
        left = self.unit
        x = np.empty((self.slices, self.graph.n, self.graph.n))
        y = np.empty_like(x)
        field = np.exp(self.lam * self.signs)
        for k, start in enumerate(self.stops):
            x[start], y[start] = greens(left, right[k], displaced=True)
            for j in range(start, start + self.block - 1):
                x[j + 1] = (field[j, :, None] * self.k) @ x[j]
                y[j + 1] = y[j] @ (self.kinv / field[j])
            left = advance(chunks[k], left)
        return self.half @ x @ self.undo, self.half @ y @ self.undo

    def measure(self, rotate=True):
        if rotate:
            self.signs = np.roll(self.signs, self.rng.integers(self.slices), axis=0)
        x, y = self.displaced()
        static = self.graph.static(x[0])
        pairs, legs = self.graph.channels(x, y)
        result = np.r_[static, pairs.sum(axis=1) * self.dt, pairs[:, self.slices // 2], pairs[:, 0]]
        return result, legs
