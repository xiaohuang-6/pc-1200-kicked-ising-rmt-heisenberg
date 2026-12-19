# PC-1200 Partial Result Package

**Title:** Exact Microscopic Symmetry/Plateau Structure and Zero-Gap Heisenberg-Scale Analysis of the Parity-Dependent Symmetric-Space Benchmarks for the Self-Dual Kicked Ising Chain

**Claim:** `partial result` (does not resolve the microscopic Heisenberg-scale limit $K(\tau) = \lim_{L\to\infty} 2^{-L}\bar{K}(\lfloor 2^L\tau\rfloor, L)$).

## Contents

- `proof.md`: Complete, self-contained proofs of Theorems 1–5 (with zero unproved claims and explicit scope boundaries in Section 8).
- `verify.py`: Independent verification script using exact `Fraction` arithmetic, `flint.arb` certified balls, `Decimal` (`ROUND_FLOOR`/`ROUND_CEILING`) intervals, exact matrix checks, and Haar Monte Carlo cross-checks.
- `check_output.txt`: Full output from `python3 -B verify.py`.
- `candidate.json`: Structured summary of claims, certified values, prior-issue checks, and scope limits.
- `log.md`: Concise research log of derivations, corrections, and verification runs.

## Reproduction

```bash
python3 -B verify.py
```

Requires Python 3 with `numpy` and `python-flint` (`flint.arb`). No external data files or network access are required.

## Summary of Results

1. **Theorem 1 (all $L \ge 1$):** Exact unitary embedding of $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] = e^{i\pi L/4} U_{\mathrm{KI}}[\boldsymbol{h}]$ into $S_-(2^{L-1}) = \mathrm{Sp}(2^{L-1})/\mathrm{U}(2^{L-1})$ (odd $L$) and the identity component $S_+(2^{L-1}) = \mathrm{O}(2^L)/[\mathrm{O}(2^{L-1})\times\mathrm{O}(2^{L-1})]$ (even $L$), with $\det = 1$, exact real traces, and $\operatorname{Tr}(J\hat{U}) = 0$ for even $L \ge 2$.
2. **Theorem 2 (all $L \ge 1$):** For every Lebesgue-absolutely-continuous disorder law on $\mathbb{R}^L$ (including i.i.d. Gaussian with any $\sigma > 0$), almost surely all $2^L$ eigenvalues of $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]$ are distinct and $\neq \pm 1$, giving the exact fixed-$L$ Cesàro plateau $\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T 2^{-L}\bar{K}(t,L) = 1$ (and a.s. $= 1$).
3. **Theorem 3 (all even $n \ge 2$):** Exact, inversion-free Legendre rank-1 formulas for the $\beta = 1$ correlation kernels $(S_\pm, D_\pm, I_\pm)$ of $S_+(n)$ and $S_-(n)$, implying exact rationality $\mathbb{E}^\pm[T_{t,L}], K_\pm(t, n) \in \mathbb{Q}$ for all even $n \ge 2$ and all $t \ge 1$.
4. **Theorem 4 (all $\tau > 1$):** Elementary zero-black-box proof of the exact parity-dependent Heisenberg-scale 1-point trace laws $g_-(\tau) = -1 + \frac{2}{\pi}E(\tau^{-2})$ and $g_+(\tau) = -\frac{2}{\pi}(K(\tau^{-2})-E(\tau^{-2})) + \frac{2}{\pi}\int_{-1}^1 \frac{dx}{(2\tau+x)\sqrt{(2\tau+x)^2-1}\sqrt{1-x^2}}$ for even $t_n = 2k_n$, $k_n/n \to \tau > 1$ (and $0$ for odd $t$).
5. **Theorem 5 (all $\tau > 1$):** Elementary zero-black-box proof that $\lim_{n\to\infty} K_+(t_n, n) = 2 - \tau\log\frac{2\tau+1}{2\tau-1} = K_{\mathrm{GOE}}(\tau)$ for every fixed $\tau > 1$ (both even and odd $t_n$), with explicit $O((\tau-1)^{-4} n^{-1/2})$ bound on the non-$\operatorname{sgn}$ remainder $E_+(t_n, n)$.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
