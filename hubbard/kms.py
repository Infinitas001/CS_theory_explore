"""A thermal Ward identity requiring one extra mixed, number-conserving trace.

Every operator in the code preserves both spin populations separately.
The support cut is by excitation energy, not pseudospin. For h=U-2*mu>=0
the initial state of the shifted trace has energy at least h above the
grand ground state. Exploit this *before* multiplying thermal factors.
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix

from .neutral import current, hop, stagger


def transfer(state, to, src):
    """Action of c^dagger_to c_src, including the density case."""
    if to == src:
        return (state, 1) if (state >> src) & 1 else None
    return hop(state, to, src)


def mixed(block, f, eps):
    """Sum F_ij eps_l (c†_{i↑} c_{l↑}) (c†_{j↓} c_{l↓}) / sqrt(2)."""
    n = len(eps)
    rows, cols, values = [], [], []
    links = np.argwhere(f).tolist()
    for col, state in enumerate(block.states):
        for l in range(n):
            if not (state & (state >> n) & (1 << l)):
                continue
            for i, j in links:
                a = transfer(state, i, l)
                b = transfer(state, j + n, l + n)
                if a is not None and b is not None:
                    final = state ^ a[0] ^ b[0]
                    rows.append(block.rows[final])
                    cols.append(col)
                    values.append(a[1] * b[1] * eps[l] * f[i, j] / np.sqrt(2))
    return coo_matrix((values, (rows, cols)), shape=(len(block.states),) * 2).tocsr()


@dataclass
class Traces:
    ordinary: np.ndarray
    shifted: np.ndarray
    total: np.ndarray
    l1: np.ndarray
    leakage: float


class Thermal:
    """Fixed-H matrix elements of J and the composite, in ordinary energy blocks."""

    def __init__(self, h, forms):
        eps = stagger(h)
        self.u = h.u
        self.n = h.n
        self.names = list(forms)
        self.entries = {}
        for key, block in h.sectors.items():
            v = block.vectors
            jj, jv = [], []
            for f in forms.values():
                if not np.isrealobj(f) or not np.allclose(f, f.T) or np.any(f[eps[:, None] == eps]):
                    raise ValueError("need real symmetric opposite-sublattice sources")
                t = v.T @ (current(block, eps[:, None] * f / np.sqrt(2)) @ v)
                y = v.T @ (mixed(block, f, eps) @ v)
                jj.append(t * t)
                jv.append(t * y.T)
            self.entries[key] = np.stack(jj), np.stack(jv)

    def evaluate(self, state, temp, s, cut=True):
        """Return C_F(beta*s); the unsafe control is for numerical tests only."""
        mu, energy, prob = state
        field = self.u - 2 * mu
        if field < -1e-10 or temp <= 0:
            raise ValueError("use particle-hole conjugation for electron doping")
        s = np.asarray(s, dtype=float)
        if s.ndim != 1 or not np.all((0 <= s) & (s <= 1)):
            raise ValueError("need vector of times in [0,1]")
        min_e = min(v.min() for v in energy.values())
        iz = max(v.max() for v in prob.values())
        h = max(field, 0.0)
        a = np.zeros((len(s), len(self.names)))
        b = np.zeros_like(a)
        magnitude = np.zeros_like(a)
        leakage = 0.0
        for key, (jj, jv) in self.entries.items():
            e = energy[key] - min_e
            tol = 1e-10 * max(1.0, abs(h))
            allowed = e >= h - tol
            if (~allowed).any():
                leakage = max(leakage, abs(jv[:, ~allowed]).max())
            left = np.exp(-np.outer(1 - s, e / temp))
            right = np.exp(-np.outer(s, e / temp))
            a += np.einsum("pti,ti->tp", left @ jj, right)
            if not cut:
                allowed[:] = True
            if not allowed.any():
                continue
            inp = np.exp(-np.outer(1 - s, (e[allowed] - h) / temp))
            prod = jv[:, allowed]
            b += np.einsum("pti,ti->tp", inp @ prod, right)
            magnitude += np.einsum("pti,ti->tp", inp @ abs(prod), right)
        a *= iz
        b *= iz
        weighted = a * np.exp(-s[:, None] * (h / temp))
        coeff = -np.expm1(-h / temp)
        return Traces(a, b, weighted + coeff * b, weighted + coeff * iz * magnitude, leakage)

    def static(self, state, temp):
        """Static integral from the identity, no interpolation or time grid."""
        mu, energy, prob = state
        field = self.u - 2 * mu
        if field < -1e-10 or temp <= 0:
            raise ValueError("need h>=0 and T>0")
        h = max(0.0, field)
        scale = max(v.max() for v in prob.values())
        low = min(v.min() for v in energy.values())
        pieces = np.zeros((3, len(self.names)))

        def kernel(x, y):
            diff = np.abs(x - y)
            val = np.full_like(diff, 1 / temp)
            np.divide(-np.expm1(-diff / temp), diff, out=val, where=diff > 0)
            return val * np.exp(-np.minimum(x, y) / temp) * scale

        for key, (jj, jv) in self.entries.items():
            e = energy[key] - low
            keep = e >= h - 1.0e-10 * max(1, h)
            ordinary = kernel(e[:, None], e[None, :] + h)
            shifted = kernel(e[keep, None] - h, e[None, :]) * (-np.expm1(-h / temp))
            pieces[0] += (ordinary * jj).sum(axis=(1, 2))
            add = shifted * jv[:, keep]
            pieces[1] += add.sum(axis=(1, 2))
            pieces[2] += abs(add).sum(axis=(1, 2))
        return pieces

    def window(self, state, temp, center, width):
        """Current spectrum integrated in a fixed LAB window around center.

        Return the ordinary signal, number-weighted signal and the response
        reconstructed with the mixed observable. For comparison to pair
        removal in [-width,width], use center=h. No factor of 2*pi.
        """
        mu, energy, prob = state
        h = self.u - 2 * mu
        if h < -1e-10 or temp <= 0 or width <= 0:
            raise ValueError("need h>=0, T>0 and width>0")
        factor = np.exp(-h / temp)
        result = np.zeros((3, len(self.names)))
        for key, (jj, jv) in self.entries.items():
            e = energy[key]
            select = abs(e[:, None] - e[None, :] - center) <= width
            w = select * prob[key][None, :]
            one = (w * jj).sum(axis=(1, 2))
            result[0] += one
            result[1] += (1 - (sum(key) - self.n) / 2) * one
            result[2] += factor * one + (1 - factor) * (w * jv).sum(axis=(1, 2))
        return result
