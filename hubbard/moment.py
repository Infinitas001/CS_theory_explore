"""Equal-time normal correlations and the first pair moment of round 04."""

import numpy as np
from scipy.sparse import coo_matrix

from .ed import remove


def orbital_annihilator(source, target, coefficients):
    """Sum_j F_ij c_{j,up} between two occupation bases."""
    rows, cols, vals = [], [], []
    for j in np.flatnonzero(coefficients).tolist():
        for col, state in enumerate(source.states):
            out = remove(state, j)
            if out:
                new, sign = out
                rows.append(target.rows[new])
                cols.append(col)
                vals.append(sign * coefficients[j])
    shape = (len(target.states), len(source.states))
    return coo_matrix((vals, (rows, cols)), shape=shape).tocsr()


def correlations(model, prob, form):
    """Two normal-state equal-time observables. No two-particle transitions.

    F need not be normalized. SU(2) is assumed, as is F_ii=0. n_F and S_F
    are bilinears of the unnormalized F-row orbital, hence already weighted.
    """
    if not np.allclose(form, form.T) or np.any(np.diag(form)) or not np.isrealobj(form):
        raise ValueError("Use a real symmetric off-site singlet source")
    x = y = 0.0
    single = np.zeros(model.n)
    occupancy = np.zeros(model.n)
    for hi, _, source, target in model.transitions():
        density = (source.vectors * prob[hi]) @ source.vectors.T
        basis = np.asarray(source.states)
        occupancy += ((basis >> np.arange(model.n)[:, None]) & 1) @ density.diagonal()
        for i, orbital in enumerate(form):
            if not orbital.any():
                continue
            a = orbital_annihilator(source, target, orbital)
            # Diagonal of rho a^dagger a, before inserting local number operators.
            diag = (a.T @ a).multiply(density).sum(axis=1).A1
            single[i] += diag.sum()
            x += ((basis >> i) & 1) @ diag
            y += ((basis >> (model.n + i)) & 1) @ diag
    # The disconnected part is site by site. Using a global mean in place
    # of <n_i,up> fails on inhomogeneous graphs even if the total n is one.
    return 1.5 * (x - y), 0.5 * (x + y) - occupancy @ single


def bond(model, i=0, j=1):
    f = np.zeros((model.n, model.n))
    f[i, j] = f[j, i] = 1 / np.sqrt(2.0)
    return f


def measure(model, form, temperature, ensemble, grid, last_index=16):
    """Three independent routes to the first moment, plus finite Matsubara data.

    The normal prediction is evaluated before any pair transitions are used.
    Entries of the vector e sum the three channels, and v represents [D,K].
    """
    mu, energies, prob = ensemble
    tau, w, g, endpoints = grid
    u = model.u
    spin, charge = correlations(model, prob, form)
    prediction = -2 * u * (spin + charge)
    g0, gb, h0, hb = endpoints
    m0 = np.sum(form**2) - 2 * np.trace(form @ gb @ form)
    m1_b = 2 * np.trace(form @ h0 @ form @ g0 - form @ hb @ form @ gb)
    kinetic = (model.hopping @ form + form @ model.hopping) / 2
    e = np.array([1.0, 1.0, 1.0, 0.0])
    v = u * np.array([0.0, 1.0, 2.0, 0.0]) - 2 * mu * e
    v[3] = 2.0
    nu = 2 * np.pi * temperature * np.arange(last_index + 1)
    pair = np.zeros((4, 4))
    chi = np.zeros_like(nu)
    m1_c = 0.0
    for elements, weight, gap in model.pair_terms(form, kinetic, energies, prob, temperature):
        pair += (elements * weight) @ elements.T
        intensity = (e @ elements) ** 2 * weight
        gap2 = gap**2
        chi[0] += intensity.sum()
        m1_c += intensity @ gap2
        for l in range(1, len(nu)):
            chi[l] += intensity @ (gap2 / (gap2 + nu[l] ** 2))
    bubble_grid = model.bubble_grid(form, kinetic, g)
    bubble = np.einsum("t,trs->rs", w, bubble_grid)
    gg = np.cos(np.outer(nu, tau)) @ (w * (e @ bubble_grid @ e))
    delta = pair - bubble
    rows = (delta @ e)[:3]
    # Separate C and B checks guard against the same error cancelling in C-B.
    for matrix, m1, stat in ((pair, m1_c, chi[0]), (bubble, m1_b, gg[0])):
        np.testing.assert_allclose(
            [v @ matrix @ v, v @ matrix @ e, e @ matrix @ e], [m1, m0, stat], atol=1e-9, rtol=0
        )
        if np.linalg.eigvalsh(matrix).min() < -1e-10:
            raise AssertionError("The static Kubo matrix must be positive semidefinite")
    np.testing.assert_allclose(m1_c - m1_b, prediction, atol=1e-9, rtol=0)
    np.testing.assert_allclose((v @ delta)[3], 0, atol=1e-9, rtol=0)
    if u == 0:
        np.testing.assert_allclose(chi, gg, atol=1e-10, rtol=0)
    result = {
        "mu": mu,
        "spin": spin,
        "charge_quarter": charge,
        "m0": m0,
        "m1_normal": prediction,
        "m1_C": m1_c,
        "m1_B": m1_b,
        "m1_direct": m1_c - m1_b,
        "m1_matrix": v @ delta @ v,
        "chi": chi[0],
        "bubble": gg[0],
        "delta": chi[0] - gg[0],
        "delta0": rows[0],
        "delta1": rows[1],
        "delta2": rows[2],
        "kinetic": delta[3] @ e,
        "eq22": v @ delta @ e,
        "offdiag": rows.sum() - np.trace(delta[:3, :3]),
    }
    for prefix, matrix in (("C", pair), ("B", bubble)):
        for i, j in zip(*np.triu_indices(4)):
            result[f"{prefix}{i}{j}"] = matrix[i, j]
    return result, nu, chi, gg
