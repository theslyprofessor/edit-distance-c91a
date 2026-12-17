# Exact Lower Bound for the Binary Edit Distance Constant (`C_91a`)

**Theorem ([Tir2026-91a]).** Let $X_n, Y_n \in \{0, 1\}^n$ be independent uniformly random binary strings, and let $e_n = \mathbb{E}[\mathrm{ed}(X_n, Y_n)]$ be their expected Levenshtein edit distance (unit costs for insertion, deletion, and substitution). Then
$$C_{91} := \lim_{n \to \infty} \frac{e_n}{n} > \frac{2750379154435}{10^{13}} = 0.2750379154435.$$

This strictly improves on:
- `[Xu2026-91a]` published lower bound: `0.27503791` (`+5.4435 x 10^-9`),
- `[Xu2026-91a]` direct (`theta = 1`) rate: `0.275037911099979372...`,
- `[Xu2026-91a]` contraction (`L >= n`) rate: `0.275037915252524819...` (`+1.9099 x 10^-10`),
- `[Xu2026-91a]` longer-paths (`L >= 65n/64`) rate: `0.275037915317408342...` (`+1.2610 x 10^-10`).

## Method

We combine `[Xu2026-91a]`'s certified `(6, 6, 6)` finite alignment frontier contraction factor
$$\theta = 1 - \frac{426809861160027173}{553133532799 \cdot 2^{48}} = \frac{155693247835671540548778971}{155693248262481401708806144}$$
with a new self-contained exact integer gap-rate certificate on the smaller `(3, 3, 3)` canonical alignment frontier automaton $G_{(3,3,3)}$ (`55,260` complement-quotiented states, `213,067` arcs, `4` even Walsh supports per input stream, `B_1 = 2^40`, `0` row violations), and eliminate the expected gap count $\mathbb{E}[g_n]$ directly via two-variable Jensen elimination (requiring no exponential tail bound or union bound).

See [PROOF.md](PROOF.md) for the complete mathematical proof.

## Verification

Run the standalone zero-float Python 3 standard-library verifier (zero floats, zero `assert`, zero `math`/`random`/`decimal`/`numpy` imports):

```bash
python3 verify_c91a.py
```

Expected output:
- Self-AST audit: `0 floats, 0 asserts, 0 forbidden imports [PASS]`
- Builds $G_{(3,3,3)}$ from scratch (`55,260` states, `213,067` arcs), generates and checks the exact integer potential (`min_slack = 686620036702 > 0`, `0` failures)
- Certifies `C_91a in [0.275037915443512943, 0.275037915443512944] > 0.2750379154435`
- Deterministic Wagner-Fischer soundness + exact `Fraction` weight-product audit (`100/100` pass)
- `7/7` planted-error negative controls strictly rejected
- Runtime ~`5.2s`, peak RSS ~`54 MB` on ARM64 macOS.

## Disclosure

Prepared by Nakul Tiruviluamala with AI assistance (parameter optimization, proof drafting, and zero-float verifier construction), with all mathematical steps, rational identities, and verification outputs reviewed and audited by the author.
