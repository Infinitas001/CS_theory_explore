"""Number-conserving route to a bond singlet's imaginary-time correlator.

No particle-number-changing matrix elements are built here. Canonical current
traces are resolved by eta^2. For even bipartite clusters only N=L,L-1,L-2
are used for these traces. Integer labels j,k,m below are TWICE the
pseudospin and its z component. Energies are centered at half filling.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.sparse import coo_matrix


def stagger(model):
    """Bipartite sign with the cycle ordering of ed.py."""
    sub = (-1.0) ** np.arange(model.n)
    if model.n % 2 or np.any(model.hopping[sub[:, None] == sub[None, :]] != 0):
        raise ValueError("a bipartite even cycle with opposite-sublattice hopping is required")
    return sub


def hop(state, to, src):
    """Move one charge, never change the particle number."""
    if to == src or state >> to & 1 or not state >> src & 1:
        return None
    a, b = sorted((to, src))
    between = (state >> (a + 1)) & ((1 << (b - a - 1)) - 1)
    return state ^ (1 << src) ^ (1 << to), (-1) ** between.bit_count()


def eta_squared(n, states, m):
    """eta^+ eta^- + eta_z(eta_z-1), at fixed N, via doublon-hole swaps."""
    rows = {x: i for i, x in enumerate(states)}
    a = np.eye(len(states)) * (m / 2) * (m / 2 - 1)
    for col, x in enumerate(states):
        both = (x >> n) & x & ((1 << n) - 1)
        a[col, col] += both.bit_count()
        for j in range(n):
            if not both >> j & 1:
                continue
            for i in range(n):
                up = hop(x, i, j)
                down = hop(x, i + n, j + n)
                if up and down:
                    new = x ^ up[0] ^ down[0]
                    a[rows[new], col] = up[1] * down[1] * (-1) ** (i + j)
    return a


@lru_cache(maxsize=96)
def projectors(n, states, m):
    eig, basis = np.linalg.eigh(eta_squared(n, states, m))
    labels = np.rint(np.sqrt(1 + 4 * eig) - 1).astype(int)
    np.testing.assert_allclose(eig, labels * (labels + 2) / 4, atol=1e-11, rtol=0)
    return [(int(j), basis[:, labels == j]) for j in np.unique(labels)]


def current(sector, orbital):
    """Matrix of -i J, a real skew-symmetric bilinear, for one spin-summed source."""
    n = len(orbital)
    entries = np.argwhere(orbital).tolist()
    x, y, v = [], [], []
    for col, state in enumerate(sector.states):
        for i, j in entries:
            for shift in (0, n):
                out = hop(state, i + shift, j + shift)
                if out:
                    x.append(sector.rows[out[0]])
                    y.append(col)
                    v.append(out[1] * orbital[i, j])
    return coo_matrix((v, (x, y)), shape=(len(sector.states),) * 2).tocsr()


def cg2(j, k, m, q):
    """Squared Clebsch-Gordan coefficient <j m, 1 q | k m+q>², q=0 or 1."""
    if q not in (0, 1):
        raise ValueError("expected q=0,1")
    if (
        min(j, k) < 0
        or abs(m) > j
        or abs(m + 2 * q) > k
        or (j - m) % 2
        or (j - k) % 2
        or abs(j - k) > 2
    ):
        return 0.0
    r, z = j / 2, m / 2
    if k == j + 2:
        return ((r + 1) ** 2 - z * z if q == 0 else (r + z + 1) * (r + z + 2) / 2) / (
            (r + 1) * (2 * r + 1)
        )
    if k == j - 2:
        return (r * r - z * z if q == 0 else (r - z) * (r - z - 1) / 2) / (r * (2 * r + 1))
    if j == 0:
        return 0.0
    return (z * z if q == 0 else (r - z) * (r + z + 1) / 2) / (r * (r + 1))


def slice_for(j, k):
    """One common canonical sector with a nonvanishing neutral coefficient."""
    return -1 if j % 2 else (-2 if j == k else 0)


def branches(n):
    return [(j, k) for j in range(n + 1) for k in range(n + 1) if cg2(j, k, slice_for(j, k), 0) > 0]


@dataclass(frozen=True)
class Block:
    j: int
    energy: np.ndarray
    vectors: np.ndarray


@dataclass
class Link:
    j: int
    k: int
    left: np.ndarray
    right: np.ndarray
    weights: np.ndarray


def resolve(h, sector, m):
    """Joint H_0, eta² eigenspaces. Accidental degeneracies are allowed."""
    blocks = []
    for j, p in projectors(h.n, tuple(sector.states), m):
        u = sector.vectors.T @ p
        hsub = u.T @ (sector.energy[:, None] * u)
        energy, basis = np.linalg.eigh(hsub)
        vec = p @ basis
        # A symmetry-breaking one-body term must not be silently projected out.
        resid = sector.vectors @ (sector.energy[:, None] * (sector.vectors.T @ vec)) - vec * energy
        if np.max(abs(resid)) > 1e-9:
            raise ValueError("H_0 does not preserve eta²")
        blocks.append(Block(j, energy - h.u * m / 2, vec))
    return blocks


class Neutral:
    def __init__(self, h, forms):
        self.u = h.u
        self.n = h.n
        self.names = list(forms)
        sub = stagger(h)
        self.levels = {j: [] for j in range(h.n + 1)}
        self.links = []
        orbitals = []
        for f in forms.values():
            if (
                not np.isrealobj(f)
                or not np.allclose(f, f.T)
                or np.any(f[sub[:, None] == sub[None, :]])
            ):
                raise ValueError("real symmetric opposite-sublattice sources only")
            orbitals.append(sub[:, None] * f / np.sqrt(2))
        # h.sectors contains all number sectors, but this loop only visits the
        # three slices. Each trace is a number-conserving matrix product.
        for sector_id, sector in h.sectors.items():
            m = sum(sector_id) - h.n
            if m not in (0, -1, -2):
                continue
            blocks = resolve(h, sector, m)
            if m != -2:
                for b in blocks:
                    self.levels[b.j].extend(b.energy)
            ops = [current(sector, a) for a in orbitals]
            for left in blocks:
                for right in blocks:
                    j, k = left.j, right.j
                    if m != slice_for(j, k) or cg2(j, k, m, 0) == 0:
                        continue
                    weight = np.stack([(left.vectors.T @ (o @ right.vectors)) ** 2 for o in ops])
                    self.links.append(Link(j, k, left.energy, right.energy, weight))
        self.levels = {j: np.array(energies) for j, energies in self.levels.items()}
        if sum((j + 1) * len(v) for j, v in self.levels.items()) != 4**h.n:
            raise ArithmeticError("incomplete multiplet partition")
        self.origin = np.array([v.min() for v in self.levels.values()])

    def thermal(self, t, mu):
        """Total partition and average density from the two central number slices."""
        field = self.u - 2 * mu
        minimum = min(e - abs(field) * j / 2 for j, e in enumerate(self.origin))
        z, number = 0.0, 0.0
        for j, levels in self.levels.items():
            for m in range(-j, j + 1, 2):
                part = np.exp(-(levels + field * m / 2 - minimum) / t).sum()
                z += part
                number += (self.n + m) * part
        return minimum, z, number / (self.n * z)

    def trace(self, t, fractions):
        """S_{jk}(s) for neutral J with separately shifted canonical energies."""
        s = np.asarray(fractions)
        if t <= 0 or not (np.all(0 <= s) and np.all(s <= 1)):
            raise ValueError("T must be positive and 0<=tau/beta<=1")
        result = {jk: np.zeros((len(s), len(self.names))) for jk in branches(self.n)}
        for link in self.links:
            a = (link.left - self.origin[link.j]) / t
            b = (link.right - self.origin[link.k]) / t
            left = np.exp(-np.outer(1 - s, a))
            right = np.exp(-np.outer(s, b))
            result[link.j, link.k] += np.einsum(
                "sia,sa->si", (left @ link.weights).transpose(1, 0, 2), right
            )
        return result

    def coefficients(self, t, mu, fractions, q):
        """Thermal SU(2) transfer factors. q=0 recovers the physical current trace."""
        s = np.asarray(fractions)
        field = self.u - 2 * mu
        ground, z, _ = self.thermal(t, mu)
        coeff = {}
        for j, k in branches(self.n):
            value = np.zeros_like(s, dtype=float)
            for m in range(-j, j + 1, 2):
                weight = cg2(j, k, m, q)
                if weight:
                    a = self.origin[j] + field * m / 2 - ground
                    b = self.origin[k] + field * (m / 2 + q) - ground
                    value += weight * np.exp(-((1 - s) * a + s * b) / t)
            coeff[j, k] = value / (z * cg2(j, k, slice_for(j, k), 0))
        return coeff

    def transfer(self, t, mu, fractions, traces, q):
        weights = self.coefficients(t, mu, fractions, q)
        return sum(weights[jk][:, None] * traces[jk] for jk in weights)
