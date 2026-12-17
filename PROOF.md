# Proof of $C_{91} > 2750379154435 / 10^{13} = 0.2750379154435$

## 1. Setup and Inherited `[Xu2026-91a]` Contraction Inequality

Let $X_n, Y_n \in \{0, 1\}^n$ be independent uniformly random binary strings, let $d_n = \mathrm{ed}(X_n, Y_n)$ be their unit-cost Levenshtein distance, and let $\pi(X_n, Y_n)$ be their canonical optimal alignment under the lexicographic operation order $\mathrm{diag} < \mathrm{del} < \mathrm{ins}$ as in `[Kaw2026-91a]` and `[Xu2026-91a]`.

Because $X_n$ and $Y_n$ have equal length $n$, the number of deletions in $\pi(X_n, Y_n)$ equals the number of insertions; denote this common gap count by $g_n \ge 0$. Then $\pi(X_n, Y_n)$ consists of $n - g_n$ diagonal columns, $g_n$ deletion columns, and $g_n$ insertion columns, so its total column length is identically
$$L_n = n + g_n.$$

From `[Xu2026-91a]` (`full66.json` and `certificate66.json`, commit `4a288bcb7281ad07b3d47254b5466a268129476f`), the complement-quotiented finite alignment frontier automaton $G_{(6,6,6)}$ (`986,095,236` states, `3,805,187,809` arcs) with rational parameters
$$x = \frac{109503325911791}{10^{14}}, \qquad t = \frac{51676780790085}{10^{14}}, \qquad u = \frac{100049887202287}{10^{14}}$$
and 32 even Walsh weights per side admits an exact positive integer potential $V$ ($B = 2^{48}$) satisfying
$$B V_i - \sum_{e: i \to j} u_e V_j \ge \frac{426809861160027173}{553133532799} V_i \qquad \text{for every reachable state } i.$$
Setting
$$\theta := 1 - \frac{426809861160027173}{553133532799 \cdot 2^{48}} = \frac{155693247835671540548778971}{155693248262481401708806144} \in (0, 1),$$
the real transfer matrix $T$ of $G_{(6,6,6)}$ satisfies $T V \le \theta V$ entrywise. By Proposition 1 (Prefix mass bound) of `[Xu2026-91a]` (applying the prefix-free tree-unfolding mass bound, Jensen's inequality, and $\mathbb{E}[F_a] = 0$, while retaining $L_n = n + g_n$ instead of relaxing $L_n \ge n$), for every $n \ge 1$:
$$2n \log x + \mathbb{E}[d_n] \log t - (n + \mathbb{E}[g_n]) \log \theta \le C_0 := \log\frac{V_o}{\min_i V_i}.$$
Rearranging with $-\log t > 0$ and $-\log \theta > 0$ gives
$$\mathbb{E}[d_n](-\log t) - \mathbb{E}[g_n](-\log \theta) \ge n(2 \log x - \log \theta) - C_0. \tag{1}$$

## 2. Certified Gap-Rate Inequality on $G_{(3,3,3)}$

Consider the smaller complement-quotiented finite alignment frontier automaton $G_{(3,3,3)}$ (`W_x = W_y = H = 3`), which has `55,260` reachable representative states and `213,067` directed arcs. By Lemma 1 (One-sided soundness) and Section 2.3 (Complementation and path identity) of `[Xu2026-91a]`, every canonical optimal alignment $\pi(X_n, Y_n)$ survives $G_{(3,3,3)}$ and distinct pairs $(X_n, Y_n)$ map to distinct arc sequences.

For positive rational parameters $x_1 > 1$, $t_1 \in (0, 1)$, $y_1 \in (0, 1)$, $u_1 > 0$, and even Walsh weights $z_{x, S}, z_{y, S} > 0$ indexed by the four supports $S \in \mathrm{supp}_3 = \{\{0,1\}, \{0,2\}, \{0,3\}, \{0,1,2,3\}\}$ (bitmasks `3, 5, 9, 15`), assign each arc $e$ of $G_{(3,3,3)}$ the weight
$$w_e^{(1)} := \left(\frac{x_1}{2}\right)^{\ell_e} t_1^{c_e} y_1^{|\delta_e|} u_1^{\delta_e} \prod_{S \in \mathrm{supp}_3} z_{x, S}^{h_{e, x, S}} z_{y, S}^{h_{e, y, S}},$$
where $\ell_e \in \{1, 2\}$ is total bit consumption, $c_e \in \{0, 1\}$ is edit cost, $\delta_e \in \{+1, -1, 0\}$ is gap direction on $(\mathrm{del}, \mathrm{ins}, \mathrm{diag})$, and $|\delta_e| \in \{0, 1\}$ counts gap columns.

Along any canonical optimal alignment $\pi(X_n, Y_n)$ of two length-$n$ strings:
- $\sum_{e \in \pi} \ell_e = 2n$,
- $\sum_{e \in \pi} c_e = d_n$,
- $\sum_{e \in \pi} |\delta_e| = 2 g_n$,
- $\sum_{e \in \pi} \delta_e = g_n - g_n = 0$,
- $\sum_{e \in \pi} h_{e, x, S} = F_S(X_n)$ and $\sum_{e \in \pi} h_{e, y, S} = F_S(Y_n)$, each with $\mathbb{E}[F_S] = 0$.

Choose the exact rational parameters
$$x_1 = \frac{1117472}{10^6}, \quad t_1 = \frac{515}{1000}, \quad y_1 = \frac{65}{100}, \quad u_1 = \frac{99625}{10^5},$$
$$z_x = \left(\frac{1025}{1000}, \frac{1015}{1000}, \frac{1005}{1000}, \frac{10025}{10000}\right), \quad z_y = \left(\frac{1025}{1000}, \frac{10125}{10000}, \frac{1005}{1000}, \frac{10025}{10000}\right).$$

The standalone zero-float verifier `verify_c91a.py` constructs $G_{(3,3,3)}$ from scratch, computes exact upper-rounded integer arc weights $u_e^{(1)} = \lceil 2^{40} w_e^{(1)} \rceil$ across all `281` weight classes, and constructs a strictly positive integer potential $V^{(1)} \in [1, 161959198468]^{55260}$ satisfying
$$2^{40} V_i^{(1)} - \sum_{e: i \to j} u_e^{(1)} V_j^{(1)} \ge 686620036702 > 0 \qquad \text{for every } i \in \{0, \dots, 55259\}.$$
Hence $T^{(1)} V^{(1)} < V^{(1)}$ entrywise. Applying the prefix-free tree-unfolding mass bound (identical to `[Xu2026-91a, Proposition 1]` with $\theta = 1$) gives
$$1 \ge \mathbb{E}\!\left[x_1^{2n} t_1^{d_n} y_1^{2 g_n} \frac{V_{J_n}^{(1)}}{V_o^{(1)}} \prod_{S} z_{x, S}^{F_S(X_n)} z_{y, S}^{F_S(Y_n)}\right].$$
Taking logarithms, applying Jensen's inequality, and using $\mathbb{E}[F_S] = 0$ yields, for every $n \ge 1$,
$$\mathbb{E}[d_n](-\log t_1) + 2 \mathbb{E}[g_n](-\log y_1) \ge 2n \log x_1 - C_1, \qquad C_1 := \log\frac{V_o^{(1)}}{\min_i V_i^{(1)}}. \tag{2}$$

## 3. Exact Two-Variable Jensen Elimination and Zero-Float Certification

Let $[A_{\mathrm{lo}}, A_{\mathrm{hi}}]$, $[B_{\mathrm{lo}}, B_{\mathrm{hi}}]$, $[E_{\mathrm{lo}}, E_{\mathrm{hi}}]$, $[A_{1,\mathrm{lo}}, A_{1,\mathrm{hi}}]$, $[B_{1,\mathrm{lo}}, B_{1,\mathrm{hi}}]$, and $[D_{1,\mathrm{lo}}, D_{1,\mathrm{hi}}]$ be rigorous exact rational enclosures (computed via the alternating-free $\operatorname{atanh}$ series with exact geometric remainder) for $2\log x$, $-\log t$, $-\log \theta$, $2\log x_1$, $-\log t_1$, and $-2\log y_1$, respectively, all strictly positive.

Because $d_n \ge 0$ and $g_n \ge 0$, inequalities (1) and (2) imply the weakened exact-rational inequalities
$$\mathbb{E}[d_n] B_{\mathrm{hi}} - \mathbb{E}[g_n] E_{\mathrm{lo}} \ge n(A_{\mathrm{lo}} + E_{\mathrm{lo}}) - C_0,$$
$$\mathbb{E}[d_n] B_{1,\mathrm{hi}} + \mathbb{E}[g_n] D_{1,\mathrm{hi}} \ge n A_{1,\mathrm{lo}} - C_1.$$
Setting the exact positive rational multiplier $\alpha_{\mathrm{lo}} := E_{\mathrm{lo}} / D_{1,\mathrm{hi}} > 0$, multiplying the second inequality by $\alpha_{\mathrm{lo}}$, and adding to the first cancels $\mathbb{E}[g_n]$ identically:
$$\mathbb{E}[d_n]\bigl(B_{\mathrm{hi}} + \alpha_{\mathrm{lo}} B_{1,\mathrm{hi}}\bigr) \ge n\bigl(A_{\mathrm{lo}} + E_{\mathrm{lo}} + \alpha_{\mathrm{lo}} A_{1,\mathrm{lo}}\bigr) - (C_0 + \alpha_{\mathrm{lo}} C_1).$$
Dividing by $n(B_{\mathrm{hi}} + \alpha_{\mathrm{lo}} B_{1,\mathrm{hi}}) > 0$ and letting $n \to \infty$ gives
$$C_{91} \ge \frac{A_{\mathrm{lo}} + E_{\mathrm{lo}} + \alpha_{\mathrm{lo}} A_{1,\mathrm{lo}}}{B_{\mathrm{hi}} + \alpha_{\mathrm{lo}} B_{1,\mathrm{hi}}}.$$

In exact `Fraction` arithmetic, `verify_c91a.py` evaluates the right-hand side to
$$0.275037915443512943\ldots > \frac{2750379154435}{10^{13}} = 0.2750379154435,$$
completing the proof.
