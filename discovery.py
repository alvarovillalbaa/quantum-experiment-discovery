"""Design a two-photon test for temporal correlation under an emission budget."""

import math
import random
from statistics import fmean


def distribution(kind, theta, corr, efficiency, angle_rad=None):
    """Pair outcomes including the uninformative loss of either photon."""
    if not (math.isfinite(theta) and -1 <= corr <= 1 and 0 <= efficiency <= 1):
        raise ValueError("invalid pair parameters")
    if kind == "product":
        if angle_rad is None or not math.isfinite(angle_rad):
            raise ValueError("product readout requires an analyzer angle")
        center = math.cos(2 * angle_rad) * math.cos(2 * theta)
        contrast = math.sin(2 * angle_rad) * math.sin(2 * theta)
        joint = center**2 + corr * contrast**2
        # ++, -- and both possible mixed results combined.
        probs = [(1 + 2*center + joint) / 4, (1 - 2*center + joint) / 4,
                 (1 - joint) / 2]
    elif kind in ("singlet", "product_bell"):
        diff = (1 - corr) * math.sin(2 * theta)**2 / 2
        total = (1 + corr) * math.sin(2 * theta)**2 / 2
        if kind == "singlet":
            probs = [1 - diff, diff]
        else:
            # H tensor H followed by an ideal Bell measurement.
            probs = [(1 - diff) / 2, diff / 2, (1 - total) / 2, total / 2]
    else:
        raise ValueError("unknown design")
    return [max(0.0, p) * efficiency**2 for p in probs] + [1 - efficiency**2]


def metrics(p, q):
    """Equal-prior information per photon and optimal single-pair error."""
    bits = 0.0
    risk = 0.0
    for left, right in zip(p, q, strict=True):
        risk += min(left, right) / 2
        for value in (left, right):
            if value:
                bits += value * math.log2(2 * value / (left + right)) / 4
    return bits, risk


def _repeat(rng, p, q, blocks_per_arm, pairs):
    # Log likelihood of the entire block. The test parameters give common support.
    ratios = [math.log(b/a) if a and b else 0.0 for a, b in zip(p, q, strict=True)]
    errors = 0
    for label, probabilities in enumerate((p, q)):
        for _ in range(blocks_per_arm):
            observed = rng.choices(ratios, weights=probabilities, k=pairs)
            errors += int(math.fsum(observed) > 0) != label
    return errors / (2 * blocks_per_arm)


def run(seed):
    """Search local readouts, then compare with ideal joint measurements."""
    designs = []
    for kind in ("product", "product_bell", "singlet"):
        angles = [i * math.pi / 24 for i in range(7)] if kind == "product" else [None]
        for angle in angles:
            for lag in (1, 2, 4, 8):
                scores = []
                for theta in (0.08, 0.20, 0.32):
                    for rho in (0.5, 0.95):
                        for eta in (0.3, 0.9):
                            null = distribution(kind, theta, 0, eta, angle)
                            alt = distribution(kind, theta, rho**lag, eta, angle)
                            scores.append(metrics(null, alt)[0])
                designs.append({"kind": kind, "angle_rad": angle, "lag": lag,
                                "bits_per_photon": fmean(scores)})
    rng = random.Random(seed)
    test = {"theta_rad": 0.26, "rho": 0.86, "efficiency": 0.75,
            "blocks_per_arm": 512, "pairs": 128}
    checks = []
    for kind in ("product", "product_bell", "singlet"):
        best = max((d for d in designs if d["kind"] == kind),
                   key=lambda d: d["bits_per_photon"])
        p, q = (distribution(kind, test["theta_rad"], corr, test["efficiency"],
                             best["angle_rad"])
                for corr in (0, test["rho"]**best["lag"]))
        bits, risk = metrics(p, q)
        checks.append({"design": best, "test_bits_per_photon": bits,
                       "one_pair_error": risk,
                       "block_error": _repeat(rng, p, q, test["blocks_per_arm"], test["pairs"])})
    return {"best_product": checks[0]["design"], "grid": designs,
            "repeat_test": test, "readout_comparisons": checks}
