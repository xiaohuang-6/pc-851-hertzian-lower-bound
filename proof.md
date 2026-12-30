# A uniform lower bound $J^* > 0.0200$ for the 19-bead elastic Hertzian protector

**PC-851 (`PC-000851`), instance P1-19, part (b).** This is a complete, computer-assisted proof (using exact integer and rational arithmetic in pure Python standard library, cross-checked by an independent zero-warning ISO C++17 verifier) establishing a uniform lower bound on the normalized whole-event peak wall force. It does **not** identify the global minimizer or improve the numerical design benchmark of `#389` (`J = 0.06618641`).

## 1. Statement and attribution

Let $r_0 = 1$, $m_0 = 1$, and $r = (r_1, \dots, r_{19}) \in [b, 1]^{19}$ with $b = 0.135$, $B = b^3$, and $\sum_{i=1}^{19} r_i \le 7.88$. Set $m_i = r_i^3$, $u_{20} = 0$, $\delta_i = u_{i-1} - u_i$ for $1 \le i \le 20$, and
$$F_i = k_i (\delta_i)_+^{3/2}, \qquad k_i = \left(\frac{1}{r_{i-1}} + \frac{1}{r_i}\right)^{-1/2}\ (1 \le i \le 19), \qquad k_{20} = 2\sqrt{r_{19}}.$$
The equations of motion are $m_i \dot v_i = F_i - F_{i+1}$ ($0 \le i \le 19$, $F_0 = 0$) with initial data $u_i(0) = 0$, $v_0(0) = 1$, and $v_i(0) = 0$ ($i \ge 1$). The normalized whole-event objective is $J(r) = \sup_{t \ge 0} F_{20}(t) / F_{\mathrm{ref}}$ where $F_{\mathrm{ref}} = 2(5/8)^{3/5}$ satisfies $F_{\mathrm{ref}}^5 = 125/16$.

**Main Theorem.** Every feasible P1-19 design satisfies $F_{20}(t) > K = 302/10000 = 0.0302$ at some time $t \in [0, 150]$. Consequently,
$$J^* = \inf_r J(r) \ge \frac{0.0302}{2(5/8)^{3/5}} = 0.020019302\ldots > 0.0200.$$

Exact integer checks certify:
- $K^5 > \frac{125}{16} (0.020019)^5$, so $J^* > 0.020019 > 0.0200$.
- $(K - 0.028)^5 > \frac{125}{16} (0.00145)^5$, raising the accepted lower bound of Yue Ma (`#12364`, $K = 0.028$, $J^* > 0.01856$) by more than $0.00145$ (over $1.45\times$ the required $0.001$ increment).
- $(K - 0.02642)^5 > \frac{125}{16} (0.00250)^5$, raising Feng-Yuan Kuang (`#6073`, $0.0175$) by more than $0.00250$ and Denis Titov (`#315`, $0.0125$) by more than $0.00751$.

**Prior work and exact new contributions.** We build directly on and credit:
1. Denis Titov (`#315`, 2026-12-07): center-of-mass compression and early-energy approach ($J^* > 1/80 = 0.0125$).
2. Yi Tang (`#654`, PC-90021): determinant cancellation and split-energy variables for the related damped chain problem.
3. Feng-Yuan Kuang (`#6073`, 2026-12-23): compact half-cosine tests at ordered bridge eigenvalues and selected-bead impulse bound for the elastic problem ($J^* > 0.0175$).
4. Yue Ma (`#12364`, 2026-12-28): explicit proofs of the three steps left unchecked in `PCR-6073`, joint prefix/adjacent-large compliance geometry, and two-class heavy-bead propagation ($J^* > 0.01856$, $K = 0.028$, 61 mass cells, worst margin $0.12588$ at $[6.52, 6.56]$).

Our proof introduces **five new improvements** that raise $K$ from $0.0280$ to $0.0302$ (and $J^*$ from $0.01856$ to $> 0.020019$):
1. **Contact-optimized tangent-point obstruction (`Theorem 1`).** Choosing contact-specific tangent points $\alpha_i = u_i^3 = 1 + \frac{3}{2}\gamma(1 - P_i/M)$ replaces the linear variance penalty $1 + \gamma q$ by the strictly sharper concave factor $\psi(q) = (1 + \frac{3}{2}\gamma q)^{2/3}$, proved via Young's inequality with $f'(p) \ge 1 - \gamma > 0.844$.
2. **Full 19-bead pair-coupled energy-flux propagation (`Theorem 3`).** Prior bounds (`#6073`, `#12364`) dropped the 13–15 light beads completely, leaving $+1.7\text{–}2.2\,\mathrm{s}$ of guaranteed arrival delay unused. Retaining all 19 beads and pairing adjacent interval bounds $(r_{i-1}, r_i)$ in the contact stiffness $k_i = \sqrt{r_{i-1} r_i / (r_{i-1} + r_i)}$ raises the guaranteed arrival time on the worst high-mass cell from $5.26\,\mathrm{s}$ (`#12364`) to $> 8.7\,\mathrm{s}$.
3. **Exact ordered-box feasibility tightening (`Theorem 2`).** Using the exact greedy maximum mass `max_total_mass(los, his)` over nonincreasing boxes `los[i] <= r_(i) <= his[i]` subject to $\sum r_i \le 7.88$, binary-search tightening of every $\ell_i$ and spare-length tightening of every $u_i$ eliminates spurious light-bead leakage into heavy-bead marginal floors and prunes infeasible sub-boxes exactly.
4. **Inversion-indexed coupling between arrival DP and geometry (`Theorem 4`).** Monotone lower-bound bucket compression (`_inv_floor` into $\{0, 1, 5, 10\}$) links the number of small-before-non-small inversions directly to the exact prefix-mass drop in $G$, separating heavy-first chains (large $G$, long $t_0$) from light-first/heavy-at-wall chains (tiny $G$, shorter $t_0$).
5. **Exact 1–3-class Lagrange weak-duality geometry DP.** Instead of enumerating all $\binom{19}{m_1, m_2, m_3}$ orderings, a separable Lagrange dual lower bound on $\sum c_j z_j$ with exact per-class bilinear relaxation $z_a z_b \ge z_{\ell,b} z_a + z_{\ell,a} z_b - z_{\ell,a} z_{\ell,b}$ yields a fast, exact, self-contained DP over all orderings of 1–3 radius classes (zero gap on the binding cell `[7.01, 7.048]`).

---

## 2. Theorem 1 — Optimized tangent-point compact half-cosine obstruction

Multiplying $m_i \dot v_i = F_i - F_{i+1}$ by $2v_i$ and summing gives conservation of doubled energy:
$$\sum_{\ell=0}^{19} m_\ell v_\ell^2 + \frac{4}{5}\sum_{i=1}^{20} k_i (\delta_i)_+^{5/2} = 1.$$
The vector field is locally Lipschitz and velocities are uniformly bounded ($|v_\ell| \le m_\ell^{-1/2}$), so a unique global $C^1$ solution exists for all $t \ge 0$ (and $\delta_i$ is $C^2$ for $i \ge 2$ since $v_i(0) = v_{i-1}(0) = 0$ and $F_i(0) = F_{i+1}(0) = 0$, extending by $0$ to $t < 0$ as a $C^2$ function).

Define, for $1 \le i \le 20$:
$$P_i = \sum_{\ell=0}^{i-1} m_\ell, \qquad M = P_{20}, \qquad c_i = k_i^{-2/3}, \qquad h_i = P_i c_i, \qquad q_i = 1 - \frac{P_i}{M}.$$
Suppose $F_{20}(t) \le K$ on $[0, 150]$ and $\int_0^{t_0} F_{20}(t)\,dt \le I < 1$ for some $t_0 \in [0, 10]$. Let $\gamma = (\pi^2/4 - 2)/3 < 0.155801$ and
$$\psi(q) = \left(1 + \frac{3}{2}\gamma q\right)^{2/3} \qquad (q \in [0, 1]).$$

**Claim (1).** Every such trajectory obeys
$$\frac{(1-I)^2}{2K} + (1-I)t_0 \le K^{2/3} \sum_{i=1}^{20} h_i\,\psi\!\left(1 - \frac{P_i}{M}\right). \tag{1}$$

**Proof.** Fix the chain radii $r$ (hence constants $P_i, M, c_i, h_i, q_i$). Set $x = Kt$, $\lambda = K^{5/3}$, $\beta = \frac{2}{3}\lambda$, $a = K t_0$, $g_i = F_i/K$, $w = g_{20}$, $y_i = \delta_i / (c_i K^{2/3})$, and extend displacements and contact forces by $0$ for $x < 0$. Primes denote $\partial_x$.

For each contact $i$, fix $u_i = \big(1 + \frac{3}{2}\gamma q_i\big)^{1/3} \ge 1$. Since $y_i \le (g_i)_+^{2/3}$ and the map $s \mapsto s^{2/3}$ is concave on $[0, \infty)$, the tangent line at $s = u_i^3$ gives
$$y_i \le \frac{1}{3} u_i^2 + \frac{2}{3} u_i^{-1} g_i \qquad (1 \le i \le 20),$$
which holds for open contacts ($g_i = 0$, $y_i \le 0$) as well. Summing $m_\ell \dot v_\ell = F_\ell - F_{\ell+1}$ from $\ell = i$ to $19$ and substituting $u_\ell = \sum_{j > \ell} \delta_j$ yields
$$g_i = w + \lambda \sum_{j > i} c_j (P_j - P_i) y_j'', \qquad S(x) := K \sum_{\ell=0}^{19} m_\ell u_\ell = \lambda \sum_{i=1}^{20} h_i y_i.$$
By total momentum, $S(x) = x - \int_0^x (x - z) w(z)\,dz$ for $x \ge 0$. Splitting the integral at $a$ and using $\int_0^a w(z)\,dz = \int_0^{t_0} F_{20}(t)\,dt \le I$ (so $\int_0^a (x - z) w(z)\,dz \le Ix$) together with $w(z) \le 1$ on $[a, 150K]$, we get
$$S(x) \ge (1 - I)x - \frac{1}{2}(x - a)^2 \qquad (x \le 150K),$$
which holds for $x < 0$ as well since $S(x) = 0$ and $(1 - I)x - \frac{1}{2}(x - a)^2 \le 0$ for $x < 0$.

Set $\tilde c_i = c_i u_i^{-1}$ and $\tilde h_i = h_i u_i^{-1} = P_i \tilde c_i$. For a compactly supported probability density $\phi$ centered at $\mu = 1 - I + a$, define distributions recursively:
$$\phi_j = \phi + \beta \sum_{i < j} \tilde h_i \left(1 - \frac{P_i}{P_j}\right) \phi_i'' \qquad (1 \le j \le 20). \tag{2}$$

**Determinant minor identity and simultaneous positivity.** Define the symmetric matrix $\tilde B_j$ ($1 \le i, \ell < j$) by
$$\tilde B_j(i, \ell) = \sqrt{\tilde c_i \tilde c_\ell}\,\left(\min(P_i, P_\ell) - \frac{P_i P_\ell}{P_j}\right).$$
For any increasing sequence $i_1 < \dots < i_d < j$, append $i_{d+1} = j$ and write $p_s = P_{i_s}$, $p_0 = 0$. The $(d+1)\times(d+1)$ matrix $(\min(p_s, p_t))_{s,t=1}^{d+1}$ factors as $L \operatorname{diag}(p_s - p_{s-1}) L^\top$ where $L_{st} = \mathbf{1}_{s \ge t}$ ($\det L = 1$). Taking the Schur complement at the final entry $(d+1, d+1)$ divides the determinant by $p_{d+1}$ and yields $\det(\min(p_s, p_t) - p_s p_t / p_{d+1})_{s,t=1}^d = \prod_{s=1}^{d+1}(p_s - p_{s-1}) / p_{d+1}$. Scaling rows and columns by $\sqrt{\tilde c_{i_s}}$ gives the principal minor
$$\left(\prod_{s=1}^d \tilde c_{i_s}\right) \frac{\prod_{s=1}^{d+1}(p_s - p_{s-1})}{p_{d+1}} = \prod_{s=1}^d \tilde h_{i_s} \left(1 - \frac{p_s}{p_{s+1}}\right).$$
Iterating (2) down to $\phi$ generates each increasing chain $i_1 < \dots < i_d < j$ exactly once, matching the coefficient of $z^d$ in $\det(\mathrm{Id} + z \tilde B_j)$. Hence $\phi_j = \det(\mathrm{Id} + \beta \tilde B_j \partial_x^2)\phi$ as an operator polynomial (empty determinant $= 1$).

All principal minors are positive, so $\tilde B_{20}$ is positive definite with decreasing eigenvalues $\tau_1 \ge \dots \ge \tau_{19} > 0$ satisfying $\sum_{\ell=1}^{19} \tau_\ell = \beta \tilde D$, where $\tilde D = \operatorname{tr}(\tilde B_{20}) = \sum_{i=1}^{19} \tilde h_i q_i$. Moreover, the leading $(j-1)\times(j-1)$ principal block of $\tilde B_{20}$ minus $\tilde B_j$ equals $(1/P_j - 1/M) v v^\top \succeq 0$ with $v_i = \sqrt{\tilde c_i} P_i$. By the Courant–Fischer min-max principle, the eigenvalues of $\beta \tilde B_j$ (padded with zeros) satisfy $0 \le \theta_\ell \le \tau_\ell$ for every $1 \le \ell \le 19$.

Let $\phi$ be the translate to mean $\mu = 1 - I + a$ of the convolution of the 19 compact half-cosine densities
$$f_{\tau_\ell}(x) = \frac{1}{2\sqrt{\tau_\ell}} \cos\!\left(\frac{x}{\sqrt{\tau_\ell}}\right) \mathbf{1}_{\{|x| \le \pi\sqrt{\tau_\ell}/2\}}.$$
Each $f_\tau$ is continuous at $\pm\pi\sqrt{\tau}/2$ with derivative jumping by $\frac{1}{2\tau}$ at each endpoint, so $(1 + \tau \partial_x^2) f_\tau = \frac{1}{2}(\delta_{-\pi\sqrt{\tau}/2} + \delta_{+\pi\sqrt{\tau}/2})$, a probability measure. For any $0 \le \theta \le \tau$,
$$(1 + \theta \partial_x^2) f_\tau = \frac{\theta}{\tau}(1 + \tau \partial_x^2) f_\tau + \left(1 - \frac{\theta}{\tau}\right) f_\tau$$
is a convex mixture of two probability measures. Pairing factor $(1 + \theta_\ell \partial_x^2)$ with $f_{\tau_\ell}$ proves that every $\phi_j$ is a nonnegative probability measure.

**Support and variance.** Adding variances across the 19 independent factors ($\int_{-\pi/2}^{\pi/2} s^2 \frac{\cos s}{2}\,ds = \frac{\pi^2}{4} - 2 = 3\gamma$) gives $\operatorname{Var}(\phi) = 3\gamma \beta \tilde D = 2\lambda \gamma \tilde D$. Since $u_i \ge 1$, $\tilde D \le D \le \frac{1}{4} \cdot 19 \cdot C_{00} \cdot 7.048 < 83$. By Cauchy–Schwarz, the half-width of $\operatorname{supp}(\phi_j)$ is at most $\frac{\pi}{2}\sum_\ell \sqrt{\tau_\ell} \le \frac{\pi}{2}\sqrt{19 \beta \tilde D}$. Using $\pi < 22/7$, $t_0 \le 10$, $I \ge 0$, and $K = 0.0302$, the exact check verifies $(150K - 1 - 10K)^2 > (11/7)^2 \cdot 19 \cdot \frac{2}{3} K \widehat{K^{2/3}} \cdot 83$, so $\operatorname{supp}(\phi_j) \subseteq [0, 150K]$ for every $j$. (Note: $x < 0$ is permitted since the lower bound on $S$ holds on all of $(-\infty, 150K]$.)

**Cancellation.** Multiply $y_i \le \frac{1}{3} u_i^2 + \frac{2}{3} u_i^{-1} g_i$ by $h_i \phi_i$ and sum over $i = 1, \dots, 20$. Since $w \le 1$ on $\operatorname{supp}(\phi_i)$ (and $w = 0 \le 1$ for $x < 0$), $\int w\,d\phi_i \le 1$. Approximating each $C^2$ function $y_j$ ($j \ge 2$) uniformly with its first two derivatives on a neighborhood of the compact support justifies integration by parts:
$$\sum_{i=1}^{20} h_i \int y_i\,d\phi_i \le \sum_{i=1}^{20} h_i \left(\frac{1}{3} u_i^2 + \frac{2}{3} u_i^{-1}\right) + \beta \sum_{i < j} \tilde h_i c_j (P_j - P_i) \int y_j''\,d\phi_i.$$
The double sum equals $\sum_{j=1}^{20} h_j \int y_j\,d(\phi_j - \phi)$ by (2). Canceling $\sum_j h_j \int y_j\,d\phi_j$ and multiplying by $\lambda$ yields
$$\int S\,d\phi \le \lambda \sum_{i=1}^{20} h_i \left(\frac{1}{3} u_i^2 + \frac{2}{3} u_i^{-1}\right).$$
Meanwhile $\int S\,d\phi \ge \frac{(1-I)^2}{2} + (1 - I)a - \frac{1}{2}\operatorname{Var}(\phi) = \frac{(1-I)^2}{2} + (1 - I)a - \lambda \gamma \tilde D$. Moving $\lambda\gamma\tilde D$ to the right side, note that $\frac{1}{3} u_i^2 + \frac{2}{3}(1 + \frac{3}{2}\gamma q_i) u_i^{-1} = \big(1 + \frac{3}{2}\gamma q_i\big)^{2/3} = \psi(q_i)$ at $u_i = (1 + \frac{3}{2}\gamma q_i)^{1/3}$ (noting $q_{20} = 0$, $u_{20} = 1$, $\psi(0) = 1$). Dividing by $K$ establishes (1). $\square$

**Monotonicity lemma.** For fixed $U \ge M$, put $f(p) = p\,\psi(1 - p/U)$ on $p \in [0, U]$. Writing $q = 1 - p/U \in [0, 1]$ and using $(1 + \frac{3}{2}\gamma q)^{1/3} \le 1 + \frac{1}{2}\gamma q$,
$$f'(p) = \frac{1 + \gamma(\frac{5}{2}q - 1)}{(1 + \frac{3}{2}\gamma q)^{1/3}} \ge \frac{1 - \gamma + \frac{5}{2}\gamma q}{1 + \frac{1}{2}\gamma q} = 1 - \gamma + \frac{(2\gamma + \frac{1}{2}\gamma^2)q}{1 + \frac{1}{2}\gamma q} \ge 1 - \gamma > 0.844.$$
Hence for any $P_i \le p_i \le U$, since $c_i \ge 2^{1/3} > 1.2599$ and $1.2599 \times 0.844 > 1.06$,
$$h_i \psi(1 - P_i/M) \le c_i f(P_i) \le c_i f(p_i) - 1.06\,(p_i - P_i).$$

---

## 3. Theorem 2 — Exact ordered-box mass bounds and exhaustive tree partitioning

1. **Ordered-box maximum mass.** Given nonincreasing lower and upper box bounds $b \le \ell_i \le r_i \le u_i \le 1$ ($\ell_i \ge \ell_{i+1}$, $u_i \ge u_{i+1}$) and $\sum_{i=1}^{19} r_i \le 7.88$, starting at $r_i = \ell_i$ and greedily spending spare length from $i = 1$ to $19$ up to $u_i$ maximizes $1 + \sum_{i=1}^{19} r_i^3$. *Proof:* Swapping any pair $i < j$ with $r_i < r_j$ preserves feasibility since $\ell_j \le \ell_i \le r_i < r_j \le u_j \le u_i$, so a maximizer may be sorted decreasingly ($r_i \ge r_j$). If $r_i < u_i$ and $r_j > \ell_j$, shifting $\epsilon = \min(u_i - r_i, r_j - \ell_j) > 0$ from $j$ to $i$ preserves feasibility and changes $\sum r^3$ by $3\epsilon(r_i^2 - r_j^2) + 3\epsilon^2(r_i - r_j) + 2\epsilon^3 > 0$, contradiction. In particular, for unconstrained radii, $M \le 1 + 6(1)^3 + 0.26^3 + 12(0.135)^3 = 7.0471005 < 7.048$.
2. **Rigorous box tightening (`tighten_sorted_box`).** Any feasible sorted design in a box $[\ell, u]$ with $M \in [L, U]$ satisfies $\sum \ell_i \le 7.88$ and `max_total_mass(los, his) >= L`; otherwise the box is strictly infeasible (`kind: "infeasible"`). Upper bounds tighten via $u_i \leftarrow \min(u_i, u_{i-1}, \ell_i + 7.88 - \sum \ell_k)$. For each coordinate $i$, if capping $r_j \le a_q$ for all $j \ge i$ gives `max_total_mass < L` (certified strictly at scale $10^{-3}$ by binary search), every feasible sorted design satisfies $r_q \ge r_i > a_q$ for all $q \le i$, so $\ell_q \leftarrow \max(\ell_q, a_q)$. Repeating the spare-length cap yields a strictly valid tightened box $[\ell', u']$ containing every feasible sorted design of $[\ell, u]$.
3. **Exhaustive partition of $[1, 7.048]$.** Fifty contiguous mass cells (`[1.0, 4.0], [4.0, 4.4], [4.4, 4.65], [4.65, 4.80]`, step `0.05` on `[4.80, 6.85]`, step `0.04` on `[6.85, 7.01]`, and `[7.01, 7.048]`) cover all feasible total masses with zero gaps. Every cell starts from the ordered box $r_{(1)}, \dots, r_{(19)} \in [b, 1]$ and applies exact binary splits $r_{(j)} \le t$ (setting $u_q \leftarrow \min(u_q, t)$ for $q \ge j$) vs $r_{(j)} \ge t$ (setting $\ell_q \leftarrow \max(\ell_q, t)$ for $q \le j$), grouping sorted coordinates into 1, 2, or 3 contiguous radius classes (with per-class interval $[ \min_{i \in g} \ell'_i, \max_{i \in g} u'_i ]$). Because every physical permutation of a sorted design maps to a valid ordering of its class multiset, taking the worst case over all class orderings is sound. The untrusted search tool `scripts/search_tree.cpp` exports a compact covering tree (`1,439` leaves: `2` 1-class, `353` 2-class, `1,084` 3-class; `74` strictly infeasible nodes; $\Delta t^{-1} \in \{25, 50, 100, 200\}$) to `data/leaf_tree.json`; zero trust is placed in the generator, as every cell, split, pruning, and leaf margin is re-proved from scratch in exact rational/integer arithmetic by `scripts/certificate.py` and independently re-verified node-by-node by `scripts/verify_cpp.cpp`.

---

## 4. Theorem 3 — Full 19-bead pair-coupled energy-flux arrival bound

Define suffix energies $X_i = \sum_{\ell=i}^{19} m_\ell v_\ell^2 + \frac{4}{5}\sum_{\ell=i}^{20} k_\ell (\delta_\ell)_+^{5/2}$ ($1 \le i \le 20$) and $Y_i = X_i - \frac{4}{5} k_i (\delta_i)_+^{5/2}$ ($Y_0 = 1$, $Y_{20} = 0$). They interlace ($Y_{i-1} \ge X_i \ge Y_i$) and satisfy $\dot X_i = 2 F_i v_{i-1}$ and $\dot Y_i = 2 F_i v_i$ ($i < 20$). Writing $W_i = X_i^{2/5}$ and $Z_i = \sqrt{Y_i}$, wherever the output is positive,
$$\dot W_i \le \left(\frac{4}{5}\right)^{2/5} k_i^{2/5} r_{i-1}^{-3/2} \sqrt{Z_{i-1}^2 - W_i^{5/2}}, \qquad \dot Z_i \le \left(\frac{5}{4}\right)^{3/5} k_i^{2/5} r_i^{-3/2} \big(W_i^{5/2} - Z_i^2\big)^{3/5}\ (i < 20).$$

**Whole-step comparison lemma.** If continuous $q \ge 0$ satisfies $q(t_n) \le v$, is $C^1$ where $q > 0$ with $\dot q \le R(u, q)$ on $[t_n, t_n + \Delta]$ ($u$ a whole-step upper bound on the input, $R \ge 0$ nondecreasing in $u$ and nonincreasing in $q$), then $q(t) \le v + \Delta R(u, v)$ on $[t_n, t_n + \Delta]$. *Proof:* If $q(t) > v$ for some $t \in (t_n, t_n + \Delta]$, let $s = \sup\{\tau \in [t_n, t) : q(\tau) \le v\}$. For $v > 0$, $q > v > 0$ on $(s, t]$, so $q(t) - v \le \int_s^t R(u, q(\tau))\,d\tau \le \Delta R(u, v)$. For $v = 0$, take any $\epsilon \in (0, q(t))$ and its last crossing $s_\epsilon$; then $q(t) - \epsilon \le \Delta R(u, \epsilon) \le \Delta R(u, 0)$, and let $\epsilon \downarrow 0$.

**Pair-coupled monotonicity.** For $r_{i-1} \in [\ell_{i-1}, u_{i-1}]$ and $r_i \in [\ell_i, u_i]$:
- $k_i^{2/5} r_{i-1}^{-3/2} = \big(\frac{r_i}{r_{i-1} + r_i}\big)^{1/5} r_{i-1}^{-13/10}$ is increasing in $r_i$ and decreasing in $r_{i-1}$, so upper-bounded at $(\ell_{i-1}, u_i)$.
- $k_i^{2/5} r_i^{-3/2} = \big(\frac{r_{i-1}}{r_{i-1} + r_i}\big)^{1/5} r_i^{-13/10}$ is increasing in $r_{i-1}$ and decreasing in $r_i$, so upper-bounded at $(u_{i-1}, \ell_i)$.
- At the wall ($i = 20$), $k_{20}^{2/5} r_{19}^{-3/2} = 4^{1/5} r_{19}^{-13/10} \le 4^{1/5} \ell_{19}^{-13/10}$, and $F_{20} \le (5/4)^{3/5} 4^{1/5} u_{19}^{1/5} W_{20}^{3/2}$.

All coefficients are rounded upward in thousandths via exact 10th-power (or 5th-power) checks. All 19 beads are retained in physical order; the DP state is `(counts, last_class, inv_floor)`, where `inv_floor` compresses the exact count of `(small before heavy)` inversions downward to $\{0, 1, 5, 10\}$ (monotonically preserved under addition). At the wall, impulse is summed strictly before the first whole-step force cap $\ge K$, yielding a certified pair $(t_0, I)$ with $t_0 \in [0, 10]$ and $\int_0^{t_0} F_{20}\,dt \le I$.

---

## 5. Theorem 4 — Compliance convexity and multi-class Lagrange weak-duality geometry DP

For $1 \le i \le 19$, $c_i = (m_{i-1}^{-1/3} + m_i^{-1/3})^{1/3}$ is separately convex in each mass $m > 0$ because $\partial_x^2 (x^{-1/3} + d)^{1/3} = x^{-7/3}(x^{-1/3} + d)^{-5/3}(10 x^{-1/3} + 12 d)/81 > 0$. Interpolating at the four corners with $z_j = (m_j - B)/(1 - B) \in [0, 1]$ ($z_0 = 1$) gives
$$c_i \le 2.4561 - 0.4227(z_{i-1} + z_i) - 0.3507\,z_{i-1} z_i, \qquad c_{20} \le 1.2281.$$
For any contact $i$ between classes $a, b$ with $z_{i-1} \in [z_{\ell,a}, z_{u,a}]$ ($z_{\ell,0} = 1$ for the striker) and $z_i \in [z_{\ell,b}, z_{u,b}]$, the nonnegative product $(z_{i-1} - z_{\ell,a})(z_i - z_{\ell,b}) \ge 0$ gives the exact bilinear lower bound
$$z_{i-1} z_i \ge z_{\ell,b} z_{i-1} + z_{\ell,a} z_i - z_{\ell,a} z_{\ell,b},$$
which is exact at $i = 1$ (since $z_0 = 1$) and strictly sharper than $z_{i-1} z_i \ge z_{i-1} + z_i - 1$ whenever $z_{\ell,a}$ or $z_{\ell,b}$ lies in $(0, 1)$. Combining with the monotonicity lemma gives, for every ordering of 1–3 radius classes with counts $(n_1, \dots, n_C)$ ($\sum n_c = 19$), an affine upper bound $C(\pi) - \sum_{j=1}^{19} \mathrm{cost}_j(\pi) z_j$ with $z_j \in [z_{\ell,\pi(j)}, z_{u,\pi(j)}]$ and $\sum_{j=1}^{19} z_j \in [\mathrm{low}, \mathrm{high}]$.

For any scalar multiplier $\lambda \in \mathbb{Q}$, weak duality gives
$$-\sum_{j=1}^{19} \mathrm{cost}_j z_j \le -(\lambda\,\mathrm{low}\text{ if }\lambda \ge 0\text{ else }\lambda\,\mathrm{high}) + \sum_{j=1}^{19} \max\big((\lambda - \mathrm{cost}_j) z_{\ell,\pi(j)},\, (\lambda - \mathrm{cost}_j) z_{u,\pi(j)}\big).$$
Since each contact upper bound uses only the prefix count vector (`p_i = min(1 + sum_c cnt[c] hi_c^3, U - (20-i)B)`) and adjacent classes, each bead term $j$ depends only on `(j, prefix_counts, prev2, prev1, next)`. A finite exact integer DP (scaled by $10^9$, outward-rounded via `up_div` / floor division) over `(counts, prev2, prev1, inv)` maximizes this upper bound over all orderings of the 1–3 classes, bucketed by `(inv_bucket, is_non_small_last)`. Taking the maximum over exact buckets $b_j \ge b_i$ certifies every DP state compressed by `_inv_floor` to $b_i$; taking the minimum over $\lambda \in \{0, -4, -8, -12, -16\}$ sharpens the bound with zero gap on the binding cell `[7.01, 7.048]`.

---

## 6. Exact verification and reproduction

Run (without `-O` or `PYTHONOPTIMIZE`, both refused with exit code `2`):
```bash
python3 -IB scripts/certificate.py
```
`scripts/certificate.py` uses only Python standard library (`fractions.Fraction`, `math.isqrt`, optional `concurrent.futures` via `PC851_WORKERS`/`--workers` with deterministic cell ordering), fixed-point scale $S = 10^{12}$ for `W, Z` state caps (all rounded upward, subtractions rounded downward; $10^{10}\times$ finer than $\Delta t$), scale $10^9$ for geometry dual bounds, and verifies every global constant and all `1,439` leaf margins strictly $> 0$ (worst exact margin `+0.0020947` at `[5.00, 5.05]`, 2-class `[0.793, 1.0] x 3, [0.135, 1.0] x 16`, `key=(3, 0)`, `t0=3.19`, `I=0.002648`, `G=202.6054`, `dt=1/100`). Independent components live in:
- `scripts/search_tree.cpp`: untrusted zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror -pthread`) search generator creating `data/leaf_tree.json` (flat L1-cache DP arrays, precomputed contact tables, `SAFETY_MARGIN = 0.002`).
- `scripts/verify_cpp.cpp`: zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) independent read-only verifier of all global constants, all `50` cells and `1,439` leaves, `74` infeasible prunings (`worst_margin=0.002031`, `K=0.0302`, `J_lb=0.020019`), and full-event velocity-Verlet benchmarks (`J_fpd=0.085235`, `J_lehn=0.069905`, `J_matt=0.066187`).
- `scripts/analyze_physics.py`: 80-dps `mpmath.iv` interval-arithmetic constant enclosures, SymPy symbolic verification of the minor identities (`j = 2..6`), operator recursion (`j = 5`), compliance convexity identity, and $f'(p) \ge 1 - \gamma$ identity, plus trajectory and truncation controls.
- `scripts/audit_literature.py`: dynamic primary-source audit (`13` `checked_by_calculation`, zero hardcoded booleans, flagging `AUD-01` and `AUD-05`; `14` `manual_reading_only`).
- `scripts/tamper_tests.py`: `40` adversarial tamper tests verifying rejection of forged constants, wrong rounding directions, invalid boxes, negative margins, `-O`/`PYTHONOPTIMIZE=1` (`exit 2`), overclaimed `K = 0.0350`, and tampered `data/leaf_tree.json` trees (cell gap, forged `infeasible` node, truncated `< 7.048` edge, out-of-box split).
