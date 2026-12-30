# PC-851 (instance P1-19): Uniform lower bound $J^* > 0.0200$

Physics Commons problem **PC-851** (`PC-000851`), *"Size-optimal Hertzian granular protector: minimise the peak wall force behind a 19-bead chain"*, part (b).

## Result

Every feasible design $r \in [0.135, 1]^{19}$ with $\sum_{i=1}^{19} r_i \le 7.88$ satisfies $F_{20}(t) > K = 302/10000 = 0.0302$ at some time $t \in [0, 150]$. Consequently,

$$J^* = \inf_r J(r) \ge \frac{0.0302}{2(5/8)^{3/5}} = 0.020019302\ldots > 0.0200.$$

This raises the best accepted uniform lower bound (Yue Ma `#12364`, $0.01856$) by more than $0.00145$ (over $1.45\times$ the required $0.001$ increment), Feng-Yuan Kuang `#6073` ($0.0175$) by more than $0.00250$, and Denis Titov `#315` ($0.0125$) by more than $0.00751$.

This is a **partial result** toward `PC-851`: neither the minimizing radii nor the exact infimum $J^*$ is determined, and the numerical upper-bound record (`#389`, $J = 0.06618641$) is unchanged.

## Prior work credited

- **Denis Titov** (`#315`, 2026-12-07): center-of-mass compression + early-energy bound ($J^* > 1/80 = 0.0125$).
- **Yi Tang** (`#654`, PC-90021): determinant cancellation and split-energy variables (for the damped model).
- **Claudio Mattioni** (`#389`, 2026-12-09) and **Jacob Damböck** (`#392`, 2026-12-09): improved numerical designs ($J = 0.06618641$ and $0.06968030$).
- **Feng-Yuan Kuang** (`#6073`, 2026-12-23): compact half-cosine tests at ordered bridge eigenvalues and selected-bead impulse bound ($J^* > 0.0175$).
- **Yue Ma** (`#12364`, 2026-12-28): explicit proofs of the three steps left unchecked in `PCR-6073`, joint prefix/adjacent-large geometry, and two-class heavy-bead propagation ($J^* > 0.01856$).

## What is new here

1. **Contact-optimized tangent points** $\alpha_i = (1 + \frac{3}{2}\gamma q_i)^{1/3}$, replacing the linear factor $1 + \gamma q$ by the strictly sharper concave factor $\psi(q) = (1 + \frac{3}{2}\gamma q)^{2/3}$ with exact derivative floor $f'(p) \ge 1 - \gamma > 0.844$.
2. **Full 19-bead pair-coupled energy-flux DP**: retaining all 19 beads (instead of dropping the 13–15 light beads) and pairing adjacent radius intervals $(r_{i-1}, r_i)$ in $k_i$ adds $+1.7\text{–}2.2\,\mathrm{s}$ of guaranteed arrival delay.
3. **Exact ordered-box feasibility tightening**: greedy `max_total_mass(los, his)` over nonincreasing boxes with binary-search coordinate tightening eliminates spurious marginal leakage and prunes infeasible sub-boxes exactly.
4. **Inversion-indexed coupling** between the arrival DP and geometry via monotone bucket compression `_inv_floor` into $\{0, 1, 5, 10\}$.
5. **Exact 1–3-class Lagrange weak-duality geometry DP**: bounds all orderings of 1–3 radius classes in pure exact integer arithmetic with zero gap on the binding cell `[7.01, 7.048]`.

## Reproduce

```bash
chmod +x verify.sh
./verify.sh
```

Pure Python 3.8+ standard library runs the exact certificate directly against `data/leaf_tree.json` (refusing `-O` and `PYTHONOPTIMIZE=1` with exit code `2`; optional `--workers N` / `PC851_WORKERS=N` parallelizes cells deterministically):

```bash
python3 -IB scripts/certificate.py
```

Verified partition: `50` contiguous mass cells covering `[1.0, 7.048]`, `1,439` certified leaves (`2` 1-class, `353` 2-class, `1,084` 3-class), `74` strictly infeasible pruned nodes, worst exact margin `+0.0020947` at `[5.00, 5.05]` (`key=(3, 0)`, `t0=3.19`, `I=0.002648`, `G=202.6054`, `dt=1/100`).

Summary figure: `figures/pc851_bounds_summary.png`.

## License

Text, data, and logs: CC BY 4.0. Code: Apache-2.0 (see [LICENSE-CODE](LICENSE-CODE)). No third-party PDFs, `.tex` sources, or restricted datasets are redistributed.
