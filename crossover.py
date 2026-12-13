"""Finite independent-pair binary discrimination with uninformative erasures."""

from math import comb, fsum, sin


def binomial(n, p):
    return [comb(n, k) * p**k * (1 - p)**(n-k) for k in range(n+1)]


def conditional_errors(n, null, alt):
    """Equal-prior optimal error conditioned on m successful pair readouts."""
    return [fsum(map(min, binomial(m, null), binomial(m, alt))) / 2
            for m in range(n+1)]


def error(errors, pair_efficiency):
    return fsum(x * p for x, p in zip(errors, binomial(len(errors)-1, pair_efficiency)))


def crossover(n, angle, rho, eta):
    if not (1 <= n <= 128 and 0 < angle < 0.7854 and 0 < rho <= 1 and 0 < eta <= 1):
        raise ValueError("outside paired experiment")
    s2 = sin(2 * angle)**2
    product = conditional_errors(n, 0.5, (1 - rho*s2)/2)
    singlet = conditional_errors(n, s2/2, (1 - rho)*s2/2)
    target = error(product, eta**2)
    risk = error(singlet, eta**2)
    if risk > target + 1e-12:
        raise ValueError("cannot bracket a crossover")
    lo, hi = 0.0, 1.0
    for _ in range(34):
        midpoint = (lo + hi) / 2
        if error(singlet, eta**2 * midpoint) > target:
            lo = midpoint
        else:
            hi = midpoint
    if abs(error(singlet, eta**2 * hi) - target) > 1e-9:
        raise ValueError("failed risk equality")
    return dict(pairs=n, angle=angle, rho=rho, eta=eta, product_error=target,
                singlet_error=risk, relative_pair_efficiency=hi)


def run():
    return [crossover(n, angle, rho, eta)
            for n in (1, 16, 128) for angle in (0.08, 0.20, 0.26, 0.32)
            for rho in (0.50, 0.86) for eta in (0.3, 0.75, 0.9)]
