"""Independent R3 checks using Lehmann sums. All energies are in units of |t|.

Only NumPy and SciPy are needed. This module deliberately imports no research
scripts or generated results. States use up sites first, then down sites.
"""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.special import logsumexp


@dataclass
class Sector:
    states: list[int]
    rows: dict[int, int]
    energy: np.ndarray
    vectors: np.ndarray
    doubles: np.ndarray


def remove(state, site):
    """Annihilate a particle, including its Fock-space phase."""
    bit = 1 << site
    if not state & bit:
        return None
    return state ^ bit, (-1) ** (state & (bit - 1)).bit_count()


def lattice(name):
    """Return edges counted once and unitary site-to-momentum Fourier matrix."""
    ring, layers = {"square": (4, 1), "ring": (6, 1), "prism": (3, 2)}[name]
    edges = [(j + a, (j + 1) % ring + a) for a in range(0, layers * ring, ring) for j in range(ring)]
    if layers == 2:
        edges.extend((j, j + ring) for j in range(ring))
    return edges, np.kron(
        np.fft.fft(np.eye(layers), norm="ortho"), np.fft.fft(np.eye(ring), norm="ortho")
    )


def diagonalize(sites, edges, interaction):
    """Block diagonalize H by (N_up,N_down). Include every particle sector."""
    states = {}
    for down, up in product(range(1 << sites), repeat=2):
        key = up.bit_count(), down.bit_count()
        states.setdefault(key, []).append(up | down << sites)
    sectors = {}
    for key, basis in states.items():
        rows = {x: i for i, x in enumerate(basis)}
        doubles = np.array([(x & (x >> sites)).bit_count() for x in basis])
        h = np.diag(float(interaction) * doubles)
        for column, state in enumerate(basis):
            for i, j in edges:
                for a in (0, sites):
                    # Insert both matrix elements when the i -> j hop is allowed.
                    if state & (1 << (i + a)) and not state & (1 << (j + a)):
                        tmp, sign = remove(state, i + a)
                        final = tmp | (1 << (j + a))
                        sign *= remove(final, j + a)[1]
                        row = rows[final]
                        h[column, row] = h[row, column] = -sign
        energy, vectors = np.linalg.eigh(h)
        sectors[key] = Sector(basis, rows, energy, vectors, doubles)
    return sectors


class Hubbard:
    def __init__(self, name, interaction):
        self.name = name
        self.edges, self.fourier = lattice(name)
        self.n = len(self.fourier)
        self.u = interaction
        self.hopping = np.zeros((self.n, self.n))
        for i, j in self.edges:
            self.hopping[i, j] = self.hopping[j, i] = -1
        self.sectors = diagonalize(self.n, self.edges, interaction)

    def chemical_potential(self, filling, temperature):
        """Balance the weights of positive and negative charge deviations.

        In an incompressible cluster <N>/L can round to 1 over a range of mu.
        Drop neutral sectors before summing, and compare in logarithms.
        """
        if filling == 1 and self.name in ("square", "ring"):
            return self.u / 2  # bipartite particle-hole symmetry
        deviation = np.arange(2 * self.n + 1) - filling * self.n
        log_z = np.array(
            [
                logsumexp(
                    np.concatenate(
                        [-s.energy / temperature for k, s in self.sectors.items() if sum(k) == q]
                    )
                )
                for q in range(len(deviation))
            ]
        )
        pos, neg = deviation > 0, deviation < 0

        def balance(mu):
            weights = log_z + mu * deviation / temperature
            return logsumexp(weights[pos], b=deviation[pos]) - logsumexp(
                weights[neg], b=-deviation[neg]
            )

        bound = 2 * (abs(self.u) + self.n) + 64 * temperature
        return brentq(balance, -bound, bound, xtol=1e-14)

    def ensemble(self, filling, temperature, mu=None):
        """Return mu, shifted grand energies and normalized Gibbs weights."""
        if not 0 < filling < 2 or temperature <= 0:
            raise ValueError("0 < n < 2 and T > 0 required")

        def weights(mu):
            energies = {k: s.energy - mu * sum(k) for k, s in self.sectors.items()}
            minimum = min(e[0] for e in energies.values())
            energies = {k: e - minimum for k, e in energies.items()}
            prob = {k: np.exp(-e / temperature) for k, e in energies.items()}
            z = sum(p.sum() for p in prob.values())
            return energies, {k: p / z for k, p in prob.items()}

        if mu is None:
            mu = self.chemical_potential(filling, temperature)
        energy, prob = weights(mu)
        density = sum(sum(k) * p.sum() for k, p in prob.items()) / self.n
        np.testing.assert_allclose(density, filling, atol=2e-12, rtol=0)
        return mu, energy, prob

    def transitions(self, pairs=False):
        for high, source in self.sectors.items():
            low = high[0] - 1, high[1] - int(pairs)
            if low in self.sectors:
                yield high, low, source, self.sectors[low]

    def single(self, source, target, project=False):
        """Energy-basis matrix elements of c_up and (optionally) its a,b parts."""
        amplitudes = []
        for i in range(self.n):
            rows, cols, values = [], [], []
            for j, state in enumerate(source.states):
                out = remove(state, i)
                if out:
                    new, sign = out
                    rows.append(target.rows[new])
                    cols.append(j)
                    values.append(sign)
            op = coo_matrix(
                (values, (rows, cols)), shape=(len(target.states), len(source.states))
            ).tocsr()
            v = op @ source.vectors
            if project:
                occupied = np.array([(x >> (self.n + i)) & 1 for x in target.states])
                amplitudes.append(
                    [target.vectors.T @ (v * mask[:, None]) for mask in (1 - occupied, occupied)]
                )
            else:
                amplitudes.append(target.vectors.T @ v)
        return np.array(amplitudes)

    def normal_ratios(self, filling, temperature, mu=None):
        """R3 (5), (3) via central moments and the lowest Matsubara frequency."""
        if self.u == 0:
            raise ValueError("the dynamical self-energy vanishes at U=0")
        mu, energy, p = self.ensemble(filling, temperature, mu)
        dispersion = np.diag(self.fourier @ self.hopping @ self.fourier.conj().T).real
        center = dispersion - mu + self.u * filling / 2
        moments = np.zeros((5, self.n))
        green = np.zeros(self.n, dtype=complex)
        z = 1j * np.pi * temperature
        for hi, lo, source, target in self.transitions():
            elements = self.single(source, target).reshape(self.n, -1)
            spectral = np.abs(self.fourier @ elements) ** 2
            spectral *= (p[lo][:, None] + p[hi]).ravel()
            omega = (energy[hi] - energy[lo][:, None]).ravel()
            green += spectral @ (1 / (z - omega))
            for k in range(self.n):
                delta = omega - center[k]
                weight = spectral[k].copy()
                for row in moments:
                    row[k] += weight.sum()
                    weight *= delta
        norm, first, c2, c3, c4 = moments
        amplitude = self.u**2 * filling / 2 * (1 - filling / 2)
        np.testing.assert_allclose(norm, 1, atol=1e-11, rtol=0)
        np.testing.assert_allclose(first, 0, atol=1e-11)
        np.testing.assert_allclose(c2, amplitude, rtol=1e-10, atol=1e-12)
        variance = c4 / c2 - c2 - (c3 / c2) ** 2
        low = -(z - 1 / green).imag / (amplitude * (-green.imag).max())
        return variance / amplitude, low

    def pair_terms(self, form, kinetic, energy, probability, temperature):
        """Transitions of D0, D1, D2 and the separate D_(epsilon f)."""
        entries = np.argwhere((form != 0) | (kinetic != 0)).tolist()
        for hi, lo, source, target in self.transitions(pairs=True):
            op = np.zeros((4, len(target.states), len(source.states)))
            for col, state in enumerate(source.states):
                for i, j in entries:
                    up = remove(state, i)
                    if not up:
                        continue
                    down = remove(up[0], j + self.n)
                    if not down:
                        continue
                    row = target.rows[down[0]]
                    r = source.doubles[col] - target.doubles[row]
                    op[r, row, col] += form[i, j] * up[1] * down[1]
                    op[3, row, col] += kinetic[i, j] * up[1] * down[1]
            elements = (target.vectors.T @ op @ source.vectors).reshape(4, -1)
            gap = np.abs(energy[hi] - energy[lo][:, None])
            weight = np.full_like(gap, 1 / temperature)
            np.divide(-np.expm1(-gap / temperature), gap, out=weight, where=gap > 0)
            weight *= np.maximum(probability[hi], probability[lo][:, None])
            yield elements, weight.ravel(), gap.ravel()

    def green_grid(self, energy, probability, temperature, nodes):
        """Projected -G(tau), plus the two endpoint values and -d/dtau there."""
        beta = 1 / temperature
        x, w = np.polynomial.legendre.leggauss(nodes)
        tau = beta * (x + 1) / 2
        g = np.zeros((nodes, 2 * self.n, 2 * self.n))
        endpoints = np.zeros((4, self.n, self.n))
        # Energies have a common zero at the lowest grand energy, so max p = 1/Z.
        inv_z = max(p.max() for p in probability.values())
        for hi, lo, source, target in self.transitions():
            elements = self.single(source, target, project=True).reshape(2 * self.n, -1)
            c = elements[::2] + elements[1::2]
            e = energy[hi] - energy[lo][:, None]
            for j, p in enumerate([probability[lo][:, None], probability[hi]]):
                endpoints[j] += (c * np.broadcast_to(p, e.shape).ravel()) @ c.T
                endpoints[j + 2] += (c * (p * e).ravel()) @ c.T
            low = np.exp(-np.outer(beta - tau, energy[lo]))
            high = np.exp(-np.outer(tau, energy[hi]))
            kernel = (low[:, :, None] * high[:, None, :]).reshape(nodes, -1)
            # Bound temporary storage even in the two large six-site sectors.
            for start in range(0, elements.shape[1], 4096):
                sl = slice(start, start + 4096)
                part = elements[:, sl]
                product_legs = (part[:, None] * part[None, :]).reshape(g.shape[1] ** 2, -1)
                g += (kernel[:, sl] @ product_legs.T).reshape(g.shape)
        g *= inv_z
        np.testing.assert_allclose(endpoints[0] + endpoints[1], np.eye(self.n), atol=1e-11)
        return tau, beta * w / 2, g, endpoints

    def bubble_grid(self, form, kinetic, g):
        """Project each fermion before contracting the two legs at fixed tau."""
        # A compound index labels the site and the local projector (a or b).
        sources = np.zeros((4, 2 * self.n, 2 * self.n))
        for a, b in product(range(2), repeat=2):
            sources[a + b, a::2, b::2] = form
            sources[3, a::2, b::2] = kinetic
        return np.einsum("rij,tik,tjl,skl->trs", sources, g, g, sources, optimize=True)

    def response(self, filling, temperature, form, nodes=64):
        """C and B, with the mixed kinetic row for the test of R3 (22)."""
        if form.shape != (self.n, self.n) or not np.allclose(form, form.T):
            raise ValueError("a symmetric site-pair matrix is required")
        kinetic = (self.hopping @ form + form @ self.hopping) / 2
        mu, energy, prob = self.ensemble(filling, temperature)
        pair = np.zeros((4, 4))
        for elements, weight, _ in self.pair_terms(form, kinetic, energy, prob, temperature):
            pair += (elements * weight) @ elements.T
        _, w, g, _ = self.green_grid(energy, prob, temperature, nodes)
        bubble = np.einsum("t,trs->rs", w, self.bubble_grid(form, kinetic, g))
        return mu, pair, bubble

    def source(self):
        """Unit Frobenius norm. Alternating square bonds or cos(k) on the ring."""
        if self.name == "ring":
            return -self.hopping / np.linalg.norm(self.hopping)
        if self.name != "square":
            raise ValueError("no default pair source for this geometry")
        form = np.zeros((4, 4))
        for k, (i, j) in enumerate(self.edges):
            form[i, j] = form[j, i] = (-1) ** k / np.sqrt(8)
        return form
