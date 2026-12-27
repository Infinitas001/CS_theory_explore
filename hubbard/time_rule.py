"""Positive symmetric imaginary-time quadrature with a uniform first-moment bound.

Nodes are u = |1 - 2*tau/beta| in billionths. All except the midpoint need
two samples. Weights use a common denominator of 10^15, with the weight at
zero fixed by total mass one. The last number bounds the coefficient error
divided by 2*n, in units 10^-12. Only certify() needs integer arithmetic.
"""

from dataclasses import dataclass

U_SCALE = 10**9
W_SCALE = 10**15
E_SCALE = 10**12


@dataclass(frozen=True)
class Rule:
    """The midpoint is implicit in both tables."""

    u: tuple[int, ...]
    w: tuple[int, ...]
    error: int

    def samples(self):
        return [
            (0.0, (W_SCALE - sum(self.w)) / W_SCALE),
            *((i / U_SCALE, j / W_SCALE) for i, j in zip(self.u, self.w, strict=True)),
        ]

    def estimate(self, sym, temperature, m1):
        """Return center and absolute error bound for exact inputs, scalar or array."""
        if len(sym) != len(self.u) + 1:
            raise ValueError("one symmetrized value per node required")
        center = sum(w * y for (_, w), y in zip(self.samples(), sym, strict=True)) / temperature
        interval = self.error / E_SCALE * m1 / (4 * temperature**2)
        return center, interval

    def certify(self, steps=8192):
        """Check all n>=1 by rational intervals for powers plus a monotone tail.

        Each power is bracketed by two integers in units 10^-28. The
        endpoints always round outwards. Denominators are cleared before
        comparison. No float conversion or numerical solver is involved.
        """
        if not (
            len(self.u) == len(self.w)
            and tuple(sorted(set(self.u))) == self.u
            and all(0 < i < U_SCALE for i in self.u)
            and all(j > 0 for j in self.w)
            and sum(self.w) < W_SCALE
            and self.error > 0
            and steps > 0
        ):
            raise ValueError("invalid rule")
        unit = 10**28
        den = U_SCALE**2
        base = W_SCALE * unit
        lo, hi = [unit] * len(self.u), [unit] * len(self.u)
        for n in range(1, steps + 1):
            L = H = 0
            for k, (node, w) in enumerate(zip(self.u, self.w, strict=True)):
                square = node * node
                lo[k] = lo[k] * square // den
                hi[k] = (hi[k] * square + den - 1) // den
                L += w * lo[k]
                H += w * hi[k]
            p = 2 * n + 1
            if E_SCALE * max(base - p * L, p * H - base) > self.error * 2 * n * p * base:
                raise ValueError(f"bound fails at n={n}")
        # For n>steps the two nonnegative terms are separately decreasing.
        if E_SCALE * max(base, (2 * steps + 1) * H) > self.error * 2 * steps * (2 * steps + 1) * base:
            raise ValueError("not enough powers for tail certificate")


RULES = {
    1: Rule((), (), 166666666667),
    2: Rule((806015796,), (504672102272817,), 3250480000),
    4: Rule(
        (524610217, 851418341, 979060398), (441929456759064, 214276641530075, 58833019007474), 33371400
    ),
    6: Rule(
        (407212771, 712483897, 889397685, 969161931, 995818642),
        (367589643591714, 239176891493027, 120679334220020, 46633344483590, 11803421711537),
        1284620,
    ),
    8: Rule(
        (341536586, 619711266, 808290559, 916583177, 969780523, 991812166, 998903160),
        (
            317893460925995,
            234227203107043,
            144842201703569,
            76253566105412,
            34217425247336,
            12532599508227,
            3104214509597,
        ),
        85372,
    ),
}


if __name__ == "__main__":
    for count, rule in RULES.items():
        rule.certify()
        print(f"{count} symmetric nodes, {2 * count - 1} times, κ ≤ {rule.error / E_SCALE:g}")
