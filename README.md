# QP-02 • Quantum experiment discovery

[Quantum lab](https://github.com/alvarovillalbaa/quantum) · [Study results](https://github.com/alvarovillalbaa/quantum/blob/main/docs/synthesis/findings.md)

The search uses [photonic noise](https://github.com/alvarovillalbaa/photonic-noise) assumptions and supplies an analyzer setting to [adaptive control](https://github.com/alvarovillalbaa/adaptive-quantum-control).

**Hypothesis.** Optimizing analyzer angle and separation can reveal polarization
memory with fewer emitted photons. An ideal joint measurement on a product
input provides a control for the effect of using a singlet.
[Correlated-channel experiments](https://arxiv.org/abs/quant-ph/0403024)
motivate comparing inputs under the same channel.

`discovery.run(seed)` exhaustively scores 36 designs on a fixed grid of 12
physical conditions. The binary question is independent rotations versus
stationary correlated signs at a specified θ and ρ. The hypotheses have equal
prior probability. The objective is their Jensen–Shannon divergence in bits
divided by two emitted photons, averaged across conditions. Each treated
pair starts an independent trajectory. Loss is independent for each photon
and only coincidences carry information. Elapsed separation is reported in
slots. The optimization charges photons and leaves receiver complexity out.

| Input and readout | Search |
|---|---|
| H ⊗ H with local linear analyzers | Seven common angles from 0 to π/4, lags 1, 2, 4 and 8 |
| H ⊗ H with ideal Bell measurement | Same four lags |
| Singlet with ideal return projection | Same four lags |

With ±45° local readout and detection efficiency η, the optimal one-pair
error for these three designs is `1/2 − η² |ρ|ᵏ sin²(2θ)/4`. A tie on that
metric can coexist with different likelihood distributions. A separate fixed
parameter combination tests each winner on 512 independent blocks per
hypothesis and 128 pairs per block. The repeated test assumes the true
parameter values are known. Its error rates are Monte Carlo diagnostics.

Only the best local analyzer angle in radians transfers to
[QP-03](https://github.com/alvarovillalbaa/adaptive-quantum-control). QP-03 chooses the timestamps.
Ideal Bell measurements are model assumptions. The comparison establishes
no laboratory advantage or global optimum outside the search grid.

Run `python3.12 -B -m unittest discover -s tests/unit` here for loss,
normalization, analytic one-pair ties, the null and search coverage.

The [follow-up](crossover.py) conditions on how many pairs survive, then
sums the minimum of two binomial likelihoods for the observed count.
The [72 cases](docs/results/optics-v2/crossover.json) vary coincidence
readout efficiency independently of photon loss. The crossing is relative
to the product probe's coincidence probability, given equal prior odds.
Only the separate local readout enters this comparison. It cannot isolate
the role of entanglement from the assumed joint detector.
