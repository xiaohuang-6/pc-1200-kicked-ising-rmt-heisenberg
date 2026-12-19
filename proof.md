# Partial Result on PC-1200: Exact Microscopic Symmetry/Plateau Structure and Zero-Gap Heisenberg-Scale Analysis of the Parity-Dependent Symmetric-Space Benchmarks

**Claim status:** Partial result (does **not** resolve the full open problem of computing $K(\tau) = \lim_{L\to\infty} 2^{-L}\bar{K}(\lfloor 2^L\tau\rfloor, L)$ from the microscopic kicked Ising dynamics).

---

## 1. Setup, Conventions, and Prior-Issue Context

Consider the periodic self-dual kicked Ising chain on $(\mathbb{C}^2)^{\otimes L}$ ($L \ge 1$, $\mathcal{N} = 2^L$, $\mathcal{N}' = 2^{L-1}$ for $L \ge 2$) with $J = b = \pi/4$ and periodic boundary condition $\sigma_{L+1}^z = \sigma_1^z$:
$$
U_{\mathrm{KI}}[\boldsymbol{h}] = \exp\!\left(-i\frac{\pi}{4}\sum_{j=1}^L \sigma_j^x\right)\exp\!\left(-i\sum_{j=1}^L\left[\frac{\pi}{4}\sigma_j^z\sigma_{j+1}^z + h_j\sigma_j^z\right]\right),
$$
with independent identically distributed Gaussian longitudinal fields $h_j \sim \mathcal{N}(\bar{h}, \sigma^2)$ of fixed variance $\sigma^2 > 0$ and mean $\bar{h} \in \mathbb{R}$. The averaged spectral form factor is
$$
\bar{K}(t, L) = \mathbb{E}_{\boldsymbol{h}}\!\left[\left|\operatorname{Tr}\bigl(U_{\mathrm{KI}}[\boldsymbol{h}]^t\bigr)\right|^2\right], \qquad t \in \mathbb{Z}_{\ge 1}.
$$
Following the specification of PC-1200 (and respecting the upheld disorder-law clarification in Physics Commons issue `#1372`, which separates the Gaussian benchmark from discrete Clifford laws), we assume Gaussian disorder (and in Theorem 2 more generally any Borel probability measure on $\mathbb{R}^L$ absolutely continuous with respect to Lebesgue measure). Note also that PC-1199 (issue `#599`) addresses finite-$t$ spectral gaps of the dual transfer matrix in the $L \to \infty$ limit, whereas PC-1200 concerns the Heisenberg scale $t = \lfloor 2^L \tau \rfloor$ ($\tau > 0$).

In [FBP20] (Sec. 3.1–3.2 of the arXiv source), Flack, Bertini, and Prosen identify the compact symmetric-space RMT ensembles governing the self-dual kicked Ising model:
- Odd $L$: $S_-(\mathcal{N}') = \mathrm{Sp}(\mathcal{N}')/\mathrm{U}(\mathcal{N}')$ (Cartan class CI), with joint quasienergy density on $[0, \pi]^{\mathcal{N}'}$
  $$
  P_-(\boldsymbol{\varphi}) \propto \prod_{1\le i < j \le \mathcal{N}'} |\cos\varphi_i - \cos\varphi_j| \prod_{i=1}^{\mathcal{N}'} \sin\varphi_i.
  $$
- Even $L$: $S_+(\mathcal{N}') = \mathrm{O}(2\mathcal{N}')/[\mathrm{O}(\mathcal{N}')\times \mathrm{O}(\mathcal{N}')]$ (Cartan class BDI), with joint quasienergy density on $[0, \pi]^{\mathcal{N}'}$
  $$
  P_+(\boldsymbol{\varphi}) \propto \prod_{1\le i < j \le \mathcal{N}'} |\cos\varphi_i - \cos\varphi_j|.
  $$
In both ensembles, quasienergies come in opposite pairs $\{\varphi_j, -\varphi_j\}_{j=1}^{\mathcal{N}'}$, so
$$
T_{t, L} = \operatorname{Tr}(U^t) = 2\sum_{j=1}^{\mathcal{N}'} \cos(t\varphi_j) \in \mathbb{R}, \qquad K_\pm(t, \mathcal{N}') = \frac{1}{2\mathcal{N}'}\,\mathbb{E}^\pm\!\left[T_{t, L}^2\right].
$$
Throughout, let $P_k$ denote the $k$-th Legendre polynomial on $[-1, 1]$, let $g_r = 4^{-r}\binom{2r}{r} = \prod_{m=1}^r \frac{2m-1}{2m}$ ($g_0 = 1$), and let
$$
K(z) = \int_0^{\pi/2}\frac{d\phi}{\sqrt{1 - z\sin^2\phi}} = \frac{\pi}{2}\sum_{m=0}^\infty g_m^2 z^m, \qquad
E(z) = \int_0^{\pi/2}\sqrt{1 - z\sin^2\phi}\,d\phi = \frac{\pi}{2}\sum_{m=0}^\infty \left(-\frac{1}{2m-1}\right) g_m^2 z^m
$$
be the complete elliptic integrals of the first and second kinds for $|z| < 1$. Let
$$
K_{\mathrm{GOE}}(\tau) = \begin{cases} 2\tau - \tau\log(1 + 2\tau), & 0 < \tau \le 1, \\ 2 - \tau\log\dfrac{2\tau + 1}{2\tau - 1}, & \tau > 1. \end{cases}
$$

---

## 2. Summary of Rigorously Proved Results

1. **Theorem 1 (Phase-normalized parity-dependent symmetry embedding, all $L \ge 1$).** Defining $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] = e^{i\pi L/4} U_{\mathrm{KI}}[\boldsymbol{h}]$ preserves $\bar{K}(t, L)$ identically and places $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]$ (up to explicit unitary conjugation) strictly inside $S_-(2^{L-1})$ for odd $L$ and strictly inside the exact identity component $S_+(2^{L-1}) = \{g J g^T J : g \in \mathrm{O}(2^L)\}$ for even $L$, with $\det \widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] = 1$, exact real traces $\operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t) \in \mathbb{R}$ for all $t \in \mathbb{Z}$, and $\operatorname{Tr}(J\hat{U}) = 0$ for all even $L \ge 2$.
2. **Theorem 2 (All-$L$ generic simplicity and exact Cesàro Heisenberg plateau, all $L \ge 1$).** For every $L \ge 1$ and every Borel probability measure on $\mathbb{R}^L$ absolutely continuous with respect to Lebesgue measure (in particular i.i.d. Gaussian disorder with any $\bar{h} \in \mathbb{R}$ and $\sigma > 0$), almost surely all $2^L$ eigenvalues of $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]$ are pairwise distinct and distinct from $\pm 1$. Hence
   $$
   \lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T 2^{-L}\bigl|\operatorname{Tr} U_{\mathrm{KI}}[\boldsymbol{h}]^t\bigr|^2 = 1 \quad\text{a.s.}, \qquad
   \lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T 2^{-L}\bar{K}(t, L) = 1,
   $$
   and $\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T \operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t) = 0$ a.s. and in expectation.
   *(Explicit scope note: this proves the fixed-$L$, $T \to \infty$ Cesàro plateau, not the PC-1200 double-scaling limit $L \to \infty$ at $t = \lfloor 2^L\tau\rfloor$.)*
3. **Theorem 3 (Closed-form Legendre rank-1 skew-orthogonal kernels for $S_+$ and $S_-$, all even $n \ge 2$).** For every even $n = \mathcal{N}' \ge 2$ (covering all $L \ge 2$), the $\beta = 1$ correlation kernels $(S_\pm, D_\pm, I_\pm)$ of $P_\pm$ admit exact, inversion-free closed forms as the Legendre Christoffel–Darboux kernel plus an explicit rank-1 term, proving in particular that $\mathbb{E}^\pm[T_{t, L}]$ and $K_\pm(t, n)$ are exact rational numbers for every even $n \ge 2$ and every integer $t \ge 1$.
4. **Theorem 4 (Exact parity-dependent Heisenberg-scale 1-point trace laws for all $\tau > 1$).** For every fixed $\tau > 1$ and every sequence of even integers $t_n = 2k_n$ with $t_n/(2n) \to \tau$ (while $\mathbb{E}^\pm[\operatorname{Tr} U^t] = 0$ identically for every odd $t$),
   $$
   g_-(\tau) = \lim_{n\to\infty} \mathbb{E}_{S_-(n)}[\operatorname{Tr} U^{t_n}] = -1 + \frac{2}{\pi} E(\tau^{-2}),
   $$
   $$
   g_+(\tau) = \lim_{n\to\infty} \mathbb{E}_{S_+(n)}[\operatorname{Tr} U^{t_n}] = -\frac{2}{\pi}\bigl(K(\tau^{-2}) - E(\tau^{-2})\bigr) + \frac{2}{\pi}\int_{-1}^{1}\frac{dx}{(2\tau + x)\sqrt{(2\tau+x)^2 - 1}\,\sqrt{1 - x^2}}.
   $$
   This shows that on the Heisenberg scale $\tau > 1$, the parity-dependent ensembles retain non-vanishing, opposite-sign $O(1)$ mean traces at even times (unlike COE, where $\mathbb{E}[\operatorname{Tr} U^t] = 0$ identically).
5. **Theorem 5 (Exact Heisenberg-scale SFF of the even-$L$ benchmark $S_+(n)$ for all $\tau > 1$).** For every fixed $\tau > 1$ and every sequence of positive integers $t_n$ (even or odd) with $t_n/(2n) \to \tau$,
   $$
   \lim_{n\to\infty} K_+(t_n, n) = 2 - \tau\log\frac{2\tau + 1}{2\tau - 1} = K_{\mathrm{GOE}}(\tau),
   $$
   with an explicit non-asymptotic remainder bound on the non-$\operatorname{sgn}$ kernel terms of $O\bigl((\tau - 1)^{-4} n^{-1/2}\bigr)$ for $t_n \ge 2n(1 + \delta)$, $\delta > 0$, $n \ge \max(4, 1/\delta)$.

Section 8 records clearly labeled numerical evidence (not claimed as theorems) for the remaining benchmark regime $0 < \tau \le 1$, for $S_-(n)$, and for small-$L$ microscopic comparisons.

---

## 3. Theorem 1: Phase-Normalized Parity-Dependent Embedding

**Theorem 1.** *Let $L \ge 1$ and $\boldsymbol{h} \in \mathbb{R}^L$. Set $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] = e^{i\pi L/4} U_{\mathrm{KI}}[\boldsymbol{h}]$. Then:*
1. *$|\operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t)|^2 = |\operatorname{Tr}(U_{\mathrm{KI}}[\boldsymbol{h}]^t)|^2$ for every $t \in \mathbb{Z}$, and $\det \widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] = 1$.*
2. *In the half-kick basis $\bar{U}_{\mathrm{KI}}[\boldsymbol{h}] = e^{i\frac{\pi}{8}\sum_j \sigma_j^x} \widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] e^{-i\frac{\pi}{8}\sum_j \sigma_j^x}$, we have $\bar{U}_{\mathrm{KI}}[\boldsymbol{h}]^T = \bar{U}_{\mathrm{KI}}[\boldsymbol{h}]$ and $F_y \bar{U}_{\mathrm{KI}}[\boldsymbol{h}] F_y = \bar{U}_{\mathrm{KI}}[\boldsymbol{h}]^* = \bar{U}_{\mathrm{KI}}[\boldsymbol{h}]^{-1}$, where $F_y = (\sigma^y)^{\otimes L}$.*
3. *For every $t \in \mathbb{Z}$, $\operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t) \in \mathbb{R}$.*
4. *For odd $L \ge 1$, an explicit permutation $P_1$ gives $\hat{U} = P_1 \bar{U}_{\mathrm{KI}}[\boldsymbol{h}] P_1^T \in S_-(2^{L-1})$ (unitary, $\hat{U}^T = \hat{U}$, and $\Omega^T \hat{U}^T \Omega = \hat{U}^{-1}$ for $\Omega = I_{2^{L-1}} \otimes \bigl(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\bigr)$).*
5. *For even $L \ge 2$, an explicit unitary $P_3 S^* P_2$ gives $\hat{U} = P_3 S^* P_2 \bar{U}_{\mathrm{KI}}[\boldsymbol{h}] P_2^T S P_3^T \in \mathrm{O}(2^L)$ satisfying $J \hat{U}^T J = \hat{U}$ and $\operatorname{Tr}(J\hat{U}) = 0$, where $J = \mathrm{diag}(I_{2^{L-1}}, -I_{2^{L-1}})$. Thus $J\hat{U}$ is a real symmetric orthogonal involution of signature $(2^{L-1}, 2^{L-1})$, so $\hat{U} = g J g^T J$ for some $g \in \mathrm{O}(2^L)$, i.e., $\hat{U} \in S_+(2^{L-1})$.*

*Proof.* (1) The global phase $e^{i\pi L t/4}$ has modulus $1$, leaving $|\operatorname{Tr} U^t|^2$ invariant. Writing $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}] = e^{-i\frac{\pi}{4}\sum_j \sigma_j^x} W_0 D(\boldsymbol{h})$ with
$$
W_0 = \exp\!\left(-i\frac{\pi}{4}\sum_{j=1}^L (\sigma_j^z\sigma_{j+1}^z - 1)\right), \qquad D(\boldsymbol{h}) = \exp\!\left(-i\sum_{j=1}^L h_j\sigma_j^z\right),
$$
both $\exp(-i\frac{\pi}{4}\sum_j\sigma_j^x)$ and $D(\boldsymbol{h})$ have determinant $1$ (traceless exponents). For $L = 1$, $\sigma_1^z\sigma_1^z - 1 = 0$, so $W_0 = I_2$ and $\det W_0 = 1$. For $L \ge 2$, in the computational basis $|b\rangle$ ($b \in \{0,1\}^L$, $s_j = 1 - 2b_j \in \{\pm 1\}$), let $\mathrm{dw}(s) = \#\{j \in \{1,\dots,L\} : s_j \neq s_{j+1}\}$ be the number of domain walls on the periodic ring. Since $\prod_{j=1}^L s_j s_{j+1} = 1$, $\mathrm{dw}(s)$ is always even, so
$$
(W_0)_{b, b} = \exp\!\left(i\frac{\pi}{2}\mathrm{dw}(s)\right) = (-1)^{\mathrm{dw}(s)/2} \in \{\pm 1\} \subset \mathbb{R}.
$$
Let $N_2(L) = \#\{s \in \{\pm 1\}^L : \mathrm{dw}(s) \equiv 2 \pmod 4\}$. The transfer matrix $T = \bigl(\begin{smallmatrix}1&i\\i&1\end{smallmatrix}\bigr)$ gives
$$
\sum_{s \in \{\pm 1\}^L} (-1)^{\mathrm{dw}(s)/2} = \operatorname{Tr}(T^L) = (1+i)^L + (1-i)^L = 2^{L/2+1}\cos\!\left(\frac{L\pi}{4}\right),
$$
whence $N_2(L) = \frac{1}{2}\bigl(2^L - 2^{L/2+1}\cos(L\pi/4)\bigr) = 2^{L-1} - 2^{L/2}\cos(L\pi/4)$. For $L = 2$, $N_2(2) = 2$; for $L = 3$, $N_2(3) = 4 - (-2) = 6$; for $L \ge 4$, $2^{L-1}$ is even and $2^{L/2}\cos(L\pi/4)$ equals either $0$ ($L \equiv 2 \pmod 4$), $\pm 2^{L/2}$ ($4 \mid L$, with $2^{L/2} \ge 4$), or $\pm 2^{(L-1)/2}$ (odd $L \ge 5$, with $2^{(L-1)/2} \ge 4$), all even. Hence $\det W_0 = (-1)^{N_2(L)} = 1$ for all $L \ge 1$.

(2) Since $\sigma^x$ and $\sigma^z$ are real symmetric, each factor in $\bar{U}_{\mathrm{KI}}[\boldsymbol{h}] = e^{-i\frac{\pi}{8}\sum_j \sigma_j^x} W_0 D(\boldsymbol{h}) e^{-i\frac{\pi}{8}\sum_j \sigma_j^x}$ is symmetric, and the product is palindromic, so $\bar{U}_{\mathrm{KI}}^T = \bar{U}_{\mathrm{KI}}$. Since $F_y$ is Hermitian, unitary, $F_y^2 = I$, and $F_y \sigma_j^{x,z} F_y = -\sigma_j^{x,z}$, we have $F_y e^{-i\alpha\sigma_j^{x,z}} F_y = e^{+i\alpha\sigma_j^{x,z}} = (e^{-i\alpha\sigma_j^{x,z}})^*$, while $W_0$ is real and invariant under $\sigma_j^z \mapsto -\sigma_j^z$, so $F_y W_0 F_y = W_0 = W_0^*$. Thus $F_y \bar{U}_{\mathrm{KI}} F_y = \bar{U}_{\mathrm{KI}}^* = (\bar{U}_{\mathrm{KI}}^\dagger)^T = \bar{U}_{\mathrm{KI}}^{-1}$.

(3) Taking traces of $F_y \bar{U}_{\mathrm{KI}}^t F_y = (\bar{U}_{\mathrm{KI}}^t)^*$ yields $\operatorname{Tr}(\bar{U}_{\mathrm{KI}}^t) = \overline{\operatorname{Tr}(\bar{U}_{\mathrm{KI}}^t)} \in \mathbb{R}$.

(4)–(5) Since $\sigma^y|0\rangle = i|1\rangle$ and $\sigma^y|1\rangle = -i|0\rangle$, we have $F_y|b\rangle = i^L (-1)^{|b|}|\bar{b}\rangle$, where $|b| = \sum_j b_j$ and $\bar{b}_j = 1 - b_j$ (so $|\bar{b}| = L - |b|$).
- *Odd $L$:* $(-1)^{|\bar{b}|} = -(-1)^{|b|}$. Form the $2^{L-1}$ pairs $(|b\rangle, |\bar{b}\rangle)$ ordered with $|b|$ even first, and let $P_1$ be the corresponding permutation matrix. On each pair, $F_y$ acts as $i^L\bigl(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\bigr)$, so $P_1 F_y P_1^T = i^L \Omega$. Writing $\hat{U} = P_1 \bar{U}_{\mathrm{KI}} P_1^T$, we have $\hat{U}^T = \hat{U}$ and $(i^L\Omega)\hat{U}(i^L\Omega) = \hat{U}^{-1}$; since $(i^L)^2 = -1$ and $-\Omega = \Omega^T$, this is $\Omega^T \hat{U}^T \Omega = \hat{U}^{-1}$, placing $\hat{U} \in S_-(2^{L-1})$ (as in [FBP20]).
- *Even $L \ge 2$:* $(-1)^{|\bar{b}|} = (-1)^{|b|}$. Form the $2^{L-1}$ pairs $(|b\rangle, |\bar{b}\rangle)$ with $b_1 = 0$, giving permutation $P_2$ with $P_2 F_y P_2^T = \bigoplus_{r=1}^{2^{L-1}} s_r \sigma^x$, $s_r = (-1)^{|b|+L/2} \in \{\pm 1\}$. Set $S = e^{-i\pi/4}\bigoplus_r e^{i\pi s_r\sigma^x/4}$ (unitary, symmetric, $S^\dagger = S^*$, $S^2 = P_2 F_y P_2^T$, $S^4 = I$) and let $P_3$ be the real orthogonal matrix sending each block $s_r\sigma^x$ to $\mathrm{diag}(+1, -1)$ via $\frac{1}{\sqrt{2}}\bigl(\begin{smallmatrix}1&s_r\\1&-s_r\end{smallmatrix}\bigr)$ and collecting all $+1$ coordinates first, so $P_3 S^2 P_3^T = J$. For $\hat{U} = P_3 S^* P_2 \bar{U}_{\mathrm{KI}} P_2^T S P_3^T$:
  - $\hat{U}^* = P_3 S (S^2 P_2 \bar{U}_{\mathrm{KI}} P_2^T S^2) S^* P_3^T = P_3 S^3 P_2 \bar{U}_{\mathrm{KI}} P_2^T S P_3^T = \hat{U}$ (using $S^3 = S^*$, $S^2 S^* = S$), so $\hat{U} \in \mathrm{O}(2^L)$.
  - $J\hat{U}^T J = P_3 S^2 (S P_2 \bar{U}_{\mathrm{KI}}^T P_2^T S^*) S^2 P_3^T = P_3 S^* P_2 \bar{U}_{\mathrm{KI}} P_2^T S P_3^T = \hat{U}$.
  - Finally,
    $$
    \operatorname{Tr}(J\hat{U}) = \operatorname{Tr}(S^2 P_2 \bar{U}_{\mathrm{KI}} P_2^T) = \operatorname{Tr}(F_y \bar{U}_{\mathrm{KI}}) = \operatorname{Tr}\!\left(F_y e^{-i\frac{\pi}{8}\sum_j\sigma_j^x} W_0 D(\boldsymbol{h}) e^{-i\frac{\pi}{8}\sum_j\sigma_j^x}\right) = \operatorname{Tr}\!\left(F_y W_0 D(\boldsymbol{h})\right) = 0,
    $$
    since $F_y e^{-i\frac{\pi}{8}\sum_j\sigma_j^x} = e^{+i\frac{\pi}{8}\sum_j\sigma_j^x} F_y$ cancels the opposite factor by cyclicity, and $F_y$ is strictly off-diagonal while $W_0 D(\boldsymbol{h})$ is diagonal. Since $J\hat{U}$ is a real symmetric orthogonal matrix (as $(J\hat{U})^T = \hat{U}^T J = J\hat{U}$ and $(J\hat{U})^2 = \hat{U}^T\hat{U} = I$) with trace $0$, its $+1$ and $-1$ eigenspaces both have dimension $2^{L-1}$, so $J\hat{U} = g J g^T$ for some $g \in \mathrm{O}(2^L)$, giving $\hat{U} = J g J g^T = \tilde{g} J \tilde{g}^T J \in S_+(2^{L-1})$ with $\tilde{g} = Jg \in \mathrm{O}(2^L)$. $\square$

*(Remark: The phase factor $e^{i\pi L/4}$ is needed when $U_{\mathrm{KI}}$ is defined with $\sigma_j^z\sigma_{j+1}^z$ rather than $\sigma_j^z\sigma_{j+1}^z - 1$, since otherwise $\operatorname{Tr}(U_{\mathrm{KI}}^t) \in e^{-i\pi Lt/4}\mathbb{R}$ rather than $\mathbb{R}$.)*

---

## 4. Theorem 2: All-$L$ Generic Simplicity and Exact Cesàro Heisenberg Plateau

**Theorem 2.** *Let $L \ge 1$ and let $\mu$ be any Borel probability measure on $\mathbb{R}^L$ that is absolutely continuous with respect to Lebesgue measure (in particular, i.i.d. Gaussian longitudinal fields $h_j \sim \mathcal{N}(\bar{h}, \sigma^2)$ for any $\bar{h} \in \mathbb{R}$ and $\sigma > 0$). Then for $\mu$-almost every $\boldsymbol{h} \in \mathbb{R}^L$, all $N = 2^L$ eigenvalues of $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]$ are pairwise distinct and distinct from $\pm 1$. Consequently,*
$$
\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T 2^{-L}\bigl|\operatorname{Tr} U_{\mathrm{KI}}[\boldsymbol{h}]^t\bigr|^2 = 1 \quad (\mu\text{-a.s.}), \qquad
\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T 2^{-L}\bar{K}(t, L) = 1,
$$
*and $\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T \operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t) = 0$ both $\mu$-a.s. and in expectation.*

*Proof.* Set $w_j = e^{ih_j} \in \mathbb{C}^*$ and consider the Laurent-polynomial matrix family
$$
M(w) = H^{\otimes L} W_0 D(w), \qquad H = e^{-i\frac{\pi}{4}\sigma^x} = \frac{1}{\sqrt{2}}\begin{pmatrix}1&-i\\-i&1\end{pmatrix}, \qquad D(w)_{b,b} = \prod_{j=1}^L w_j^{-s_j},
$$
where $b \in \{0,1\}^L$ is ordered lexicographically (big-endian binary index $r \in \{1,\dots,N\}$) and $s_j = 1 - 2b_j \in \{\pm 1\}$. Observe the exact LU factorization
$$
H = \begin{pmatrix}1&0\\-i&1\end{pmatrix}\begin{pmatrix}2^{-1/2}&0\\0&2^{1/2}\end{pmatrix}\begin{pmatrix}1&-i\\0&1\end{pmatrix} = L_1 D_1 U_1.
$$
Taking $L$-fold Kronecker products gives $H^{\otimes L} = L_1^{\otimes L} D_1^{\otimes L} U_1^{\otimes L}$, where $L_1^{\otimes L}$ (resp. $U_1^{\otimes L}$) is unit lower-triangular (resp. unit upper-triangular) in lexicographic order. Hence for every $1 \le k \le N$, the leading principal minor of $H^{\otimes L} W_0$ on $I_k = \{1,\dots,k\}$ satisfies
$$
c_k := \det\bigl((H^{\otimes L} W_0)_{I_k, I_k}\bigr) = \left(\prod_{r=1}^k (W_0)_{r,r}\right)\prod_{r=1}^k 2^{|b_r| - L/2} \neq 0,
$$
with $c_0 := 1$ and $|c_k/c_{k-1}| = 2^{|b_k|-L/2} \in [2^{-L/2}, 2^{L/2}]$.

Now specialize to $w_j = R^{-3^{L-j}}$ for real $R > 1$, so $D(w)_{b,b} = R^{e(b)}$ where $e(b) = \sum_{j=1}^L s_j 3^{L-j}$. For any $b < b'$ lexicographically, let $j$ be the first coordinate with $b_j \neq b'_j$ (so $s_j = 1, s'_j = -1$); then
$$
e(b) - e(b') = 2\cdot 3^{L-j} + \sum_{l=j+1}^L (s_l - s'_l)3^{L-l} \ge 2\cdot 3^{L-j} - (3^{L-j} - 1) = 3^{L-j} + 1 \ge 2.
$$
Similarly, $|e(b)| \ge 3^{L-1} - \sum_{l=2}^L 3^{L-l} = \frac{3^{L-1}+1}{2} \ge 1$. Thus the integers $e_r := e(b_r)$ satisfy $e_1 > e_2 > \dots > e_N$, $e_r - e_{r+1} \ge 2$, and $|e_r| \ge 1$.

Write $P(z; R) = \det(z I - M(w(R))) = \sum_{k=0}^N (-1)^k a_k(R) z^{N-k}$, where
$$
a_k(R) = \sum_{|I|=k} \det\bigl((H^{\otimes L} W_0)_{I,I}\bigr) R^{\sum_{r\in I} e_r}.
$$
Let $S_k = \sum_{r=1}^k e_r$ ($S_0 = 0$). For every $I \neq I_k$ of size $k$, pairing elements of $I_k\setminus I$ with elements of $I\setminus I_k$ (which have larger indices and hence smaller exponents) gives $\sum_{r\in I} e_r \le S_k - 2$. Hence $a_k(R) = c_k R^{S_k}(1 + O(R^{-2}))$. For each fixed $m \in \{1,\dots,N\}$, substitute $z = R^{e_m} u$ and divide by $R^{S_m + (N-m)e_m}$: the exponent of $R$ in the $k$-th term is
$$
S_k + (N-k)e_m - S_m - (N-m)e_m = \begin{cases}
\sum_{r=k+1}^{m-1} (e_m - e_r) \le -2(m-1-k) \le -2, & k \le m - 2, \\
0, & k \in \{m-1, m\}, \\
\sum_{r=m+1}^{k} (e_r - e_m) \le -2(k-m) \le -2, & k \ge m + 1.
\end{cases}
$$
Therefore, uniformly on compact subsets of $\mathbb{C}$,
$$
R^{-(S_m + (N-m)e_m)} P(R^{e_m} u; R) = u^{N-m}\bigl((-1)^{m-1} c_{m-1} u + (-1)^m c_m\bigr) + O_m(R^{-2}).
$$
Setting $u_m = c_m/c_{m-1} \neq 0$, Rouché's theorem on the circle $|u - u_m| = |u_m|/2$ implies that for all sufficiently large $R$, $P(z; R)$ has a root $\lambda_m(R) = R^{e_m} u_m(1 + o(1))$. Since $e_1 > \dots > e_N$ and $|e_m| \ge 1$, taking $R$ sufficiently large ensures $|\lambda_1(R)| > |\lambda_2(R)| > \dots > |\lambda_N(R)| > 0$ and $|\lambda_m(R)| \neq 1$ for every $m$.

Hence $Q(w) := \operatorname{disc}_z(\det(zI - M(w))) \cdot \det(I - M(w)) \cdot \det(-I - M(w))$ is a Laurent polynomial in $(w_1,\dots,w_L)$ that does not vanish identically on $(\mathbb{C}^*)^L$. By induction on $L$ and Fubini's theorem (a nonzero single-variable Laurent polynomial has finitely many roots on the unit circle $\{e^{ih} : h \in [0, 2\pi)\}$), the set $\{\boldsymbol{h} \in [0,2\pi)^L : Q(e^{i\boldsymbol{h}}) = 0\}$ has Lebesgue measure $0$, and hence so does $\{\boldsymbol{h} \in \mathbb{R}^L : Q(e^{i\boldsymbol{h}}) = 0\}$ by periodicity. By absolute continuity of $\mu$, almost surely the eigenvalues $\{\lambda_\alpha\}_{\alpha=1}^N$ of $\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]$ are pairwise distinct and satisfy $\lambda_\alpha \neq \pm 1$.

For any such $\boldsymbol{h}$, since $|\lambda_\alpha| = 1$, $\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T \lambda_\alpha^t = 0$ and $\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T (\lambda_\alpha\overline{\lambda_\beta})^t = \delta_{\alpha\beta}$. Thus
$$
\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T 2^{-L}|\operatorname{Tr} U_{\mathrm{KI}}[\boldsymbol{h}]^t|^2 = 2^{-L}\sum_{\alpha,\beta=1}^N \delta_{\alpha\beta} = 1, \qquad
\lim_{T\to\infty}\frac{1}{T}\sum_{t=1}^T \operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t) = 0.
$$
Since $0 \le 2^{-L}|\operatorname{Tr} U_{\mathrm{KI}}[\boldsymbol{h}]^t|^2 \le 2^L$ and $|\operatorname{Tr}(\widetilde{U}_{\mathrm{KI}}[\boldsymbol{h}]^t)| \le 2^L$, dominated convergence yields the expectation limits. $\square$

---

## 5. Theorem 3: Exact Closed-Form Legendre Rank-1 Skew-Orthogonal Kernels for $S_+(n)$ and $S_-(n)$

Fix an even integer $n \ge 2$ (in particular $n = \mathcal{N}' = 2^{L-1}$ for all $L \ge 2$). Define the skew-convolution operator on $L^1([0, \pi])$ by
$$
(\epsilon f)(\theta) := \frac{1}{2}\int_0^\pi \operatorname{sgn}(\theta - \alpha) f(\alpha)\,d\alpha,
$$
and the skew-symmetric bilinear form $\langle f, g \rangle := \int_0^\pi f(\theta)(\epsilon g)(\theta)\,d\theta$. Notice that if $G' = g$, then $(\epsilon g)(\theta) = G(\theta) - \frac{G(0)+G(\pi)}{2}$.

For any $n$-dimensional subspace $V = \mathrm{span}\{\phi_0,\dots,\phi_{n-1}\} \subset C^1([0,\pi])$ on which the Gram matrix $A_{jk} = \langle \phi_j, \phi_k \rangle$ is nonsingular (here $n$ is even), the standard $\beta = 1$ Pfaffian correlation functions of the ensemble $P(\boldsymbol{\varphi}) \propto \prod_{1\le i<j\le n}|\cos\varphi_i - \cos\varphi_j| \prod_{i=1}^n w(\varphi_i)$ (where $V = \{p(\cos\theta) w(\theta) : \deg p \le n-1\}$) are determined by
$$
S(\theta, \psi) = \sum_{j,k=0}^{n-1} (A^{-1})_{jk}\,(\epsilon\phi_j)(\theta)\,\phi_k(\psi), \qquad
D(\theta, \psi) = -\partial_\theta S(\theta, \psi), \qquad
I(\theta, \psi) = (\epsilon_\psi S)(\theta, \psi) + \frac{1}{2}\operatorname{sgn}(\theta - \psi),
$$
via $\rho_1(\theta) = S(\theta, \theta)$ and $\rho_2^c(\theta, \psi) = \rho_2(\theta, \psi) - \rho_1(\theta)\rho_1(\psi) = -S(\theta, \psi)S(\psi, \theta) + D(\theta, \psi)I(\theta, \psi)$.

*(Sign check for the normalization: $\int_0^\pi S(\theta,\theta)\,d\theta = \sum_{j,k}(A^{-1})_{jk}\int_0^\pi (\epsilon\phi_j)(\theta)\phi_k(\theta)\,d\theta = \sum_{j,k}(A^{-1})_{jk}\langle\phi_k,\phi_j\rangle = \sum_{j,k}(A^{-1})_{jk} A_{kj} = n$. Both $D$ and $I$ are manifestly skew-symmetric since $(A^{-1})^T = -A^{-1}$. For $n=2$, $\rho_1$ and $\rho_2$ are also checked directly against $P_\pm(\varphi_1, \varphi_2)$ in `verify.py`.)*

**Lemma 3.1 (Uniqueness of $S$).** *Let $A_{jk} = \langle \phi_j, \phi_k\rangle$ be invertible on $V = \mathrm{span}\{\phi_0,\dots,\phi_{n-1}\}$. A function $K : [0,\pi]^2 \to \mathbb{R}$ equals $S$ if and only if:*
- *(i) for each $\theta$, $\psi \mapsto K(\theta, \psi) \in V$;*
- *(ii) for each $\psi$, $\theta \mapsto \partial_\theta K(\theta, \psi) \in V$;*
- *(iii) $K(\theta, \psi) = (\epsilon_\theta \partial_\theta K)(\theta, \psi)$ (equivalently $K(0, \psi) + K(\pi, \psi) = 0$);*
- *(iv) $\int_0^\pi K(\theta, \psi)\phi(\theta)\,d\theta = \phi(\psi)$ for every $\phi \in V$.*

*Proof.* Necessity is immediate from the definition (using $\langle \phi_l, \phi_j\rangle = A_{lj}$ and $\sum_j A_{lj}(A^{-1})_{jk} = \delta_{lk}$). For sufficiency, (i)–(ii) give $\partial_\theta K(\theta,\psi) = \sum_{j,k} C_{jk}\phi_j(\theta)\phi_k(\psi)$, (iii) gives $K(\theta,\psi) = \sum_{j,k} C_{jk}(\epsilon\phi_j)(\theta)\phi_k(\psi)$, and (iv) gives $\sum_j A_{lj} C_{jk} = \delta_{lk}$, so $C = A^{-1}$ uniquely. $\square$

Let $K_{\mathrm{Leg}}(M; x, y) := \sum_{k=0}^{M-1}\bigl(k + \tfrac{1}{2}\bigr) P_k(x) P_k(y)$ be the Legendre Christoffel–Darboux kernel. Write $x = \cos\theta$, $y = \cos\psi$.

**Theorem 3.** *For every even $n \ge 2$:*
1. *(BDI, $S_+(n)$, $w_+(\theta) = 1$, $V_+ = \mathrm{span}\{P_k(\cos\theta)\}_{k=0}^{n-1}$):*
   $$
   S_+(n; \theta, \psi) = \sin\theta\,K_{\mathrm{Leg}}(n-1; x, y) - \frac{(n-1)^2}{2} P_{n-1}(y)\int_{\pi/2}^{\theta} P_{n-2}(\cos\alpha)\,d\alpha,
   $$
   $$
   D_+(n; \theta, \psi) = -\partial_\theta S_+(n; \theta, \psi) = \frac{1}{2}\sum_{k=0}^{n-2} (k+1)^2\bigl[P_k(x) P_{k+1}(y) - P_{k+1}(x) P_k(y)\bigr],
   $$
   $$
   I_+(n; \theta, \psi) = (\epsilon_\psi S_+)(n; \theta, \psi) + \frac{1}{2}\operatorname{sgn}(\theta - \psi).
   $$
2. *(CI, $S_-(n)$, $w_-(\theta) = \sin\theta$, $V_- = \mathrm{span}\{\sin\theta\,P_k(\cos\theta)\}_{k=0}^{n-1}$):*
   $$
   S_-(n; \theta, \psi) = \sin\psi\left[K_{\mathrm{Leg}}(n; x, y) - \frac{1}{2} P_n(x) P_{n-1}'(y)\right]
   = \sin\psi\left[K_{\mathrm{Leg}}(n; x, y) - P_n(x)\sum_{\substack{k=0\\k\text{ even}}}^{n-2}\left(k + \tfrac{1}{2}\right) P_k(y)\right],
   $$
   $$
   D_-(n; \theta, \psi) = -\partial_\theta S_-(n; \theta, \psi) = \frac{1}{2}\sum_{\substack{l=1\\l\text{ odd}}}^{n-1} (2l+1)\Bigl[\bigl(-\partial_\theta P_l(x)\bigr)\bigl(\sin\psi P_l(y)\bigr) - \bigl(\sin\theta P_l(x)\bigr)\bigl(-\partial_\psi P_l(y)\bigr)\Bigr],
   $$
   $$
   I_-(n; \theta, \psi) = (\epsilon_\psi S_-)(n; \theta, \psi) + \frac{1}{2}\operatorname{sgn}(\theta - \psi).
   $$
3. *(Exact rationality): For every even $n \ge 2$ and every integer $t \ge 1$, $\mathbb{E}^\pm[T_{t,L}] = 0$ for odd $t$, and both $\mathbb{E}^\pm[T_{t,L}]$ (for even $t$) and $K_\pm(t, n)$ (for all $t$) are exact rational numbers.*

*Proof.* First note the standard Fourier cosine expansion of Legendre polynomials:
$$
P_k(\cos\theta) = \sum_{r=0}^k g_r g_{k-r} \cos\bigl((k-2r)\theta\bigr), \qquad \sum_{r=0}^k g_r g_{k-r} = P_k(1) = 1. \tag{5.1}
$$
*(This follows directly from the generating function $(1 - 2\rho\cos\theta + \rho^2)^{-1/2} = (1 - \rho e^{i\theta})^{-1/2}(1 - \rho e^{-i\theta})^{-1/2}$ and $(1 - z)^{-1/2} = \sum_{r=0}^\infty g_r z^r$.)*

**Part 1 ($S_+$).** Set $f_+(\theta) := -\frac{(n-1)^2}{2}\int_{\pi/2}^\theta P_{n-2}(\cos\alpha)\,d\alpha$.
- (i) Clearly $\psi \mapsto S_+(n; \theta, \psi) \in \mathrm{span}\{P_0(y), \dots, P_{n-1}(y)\} = V_+$.
- (ii) Using $\partial_\theta[\sin\theta\,P_k(x)] = x P_k(x) - (1-x^2) P_k'(x)$ together with the standard Legendre identities $(2k+1)x P_k = (k+1)P_{k+1} + k P_{k-1}$ and $(2k+1)(1-x^2)P_k' = k(k+1)(P_{k-1} - P_{k+1})$, we obtain
  $$
  \left(k + \tfrac{1}{2}\right)\partial_\theta[\sin\theta\,P_k(x)] = \frac{(k+1)^2}{2} P_{k+1}(x) - \frac{k^2}{2} P_{k-1}(x) \qquad (k \ge 0,\; P_{-1} := 0).
  $$
  Summing over $0 \le k \le n-2$ and adding $f_+'(\theta) P_{n-1}(y) = -\frac{(n-1)^2}{2} P_{n-2}(x) P_{n-1}(y)$ gives
  $$
  \partial_\theta S_+(n; \theta, \psi) = \frac{1}{2}\sum_{k=0}^{n-2}(k+1)^2\bigl[P_{k+1}(x) P_k(y) - P_k(x) P_{k+1}(y)\bigr] = -D_+(n; \theta, \psi),
  $$
  which lies in $V_+$ as a function of $\theta$ (and is visibly skew-symmetric!).
- (iii) Since $n - 2$ is even, $P_{n-2}(\cos\alpha)$ is even about $\pi/2$, so $f_+(\pi) = -f_+(0)$. As $\sin 0 = \sin\pi = 0$, $S_+(n; 0, \psi) + S_+(n; \pi, \psi) = (f_+(0) + f_+(\pi))P_{n-1}(y) = 0$.
- (iv) Take $\phi(\theta) = P_j(\cos\theta)$, $0 \le j \le n-1$. By orthogonality $\int_0^\pi \sin\theta\,P_k(x) P_j(x)\,d\theta = \int_{-1}^1 P_k(x) P_j(x)\,dx = \frac{2}{2k+1}\delta_{jk}$, the $K_{\mathrm{Leg}}(n-1)$ term produces $P_j(y)$ for $0 \le j \le n-2$ and $0$ for $j = n-1$. It remains to verify $\int_0^\pi f_+(\theta) P_j(\cos\theta)\,d\theta = \delta_{j, n-1}$.
  - For even $j$, $f_+(\pi-\theta) = -f_+(\theta)$ while $P_j(\cos(\pi-\theta)) = P_j(\cos\theta)$, so the integral is $0$.
  - For odd $j$, let $Q_j(\theta) := \int_0^\theta P_j(\cos\alpha)\,d\alpha$. From (5.1), $P_j(\cos\alpha) = \sum_{r=0}^{(j-1)/2} 2 g_r g_{j-r}\cos((j-2r)\alpha)$ (all frequencies odd), so
    $$
    Q_j(\theta) = \sum_{r=0}^{(j-1)/2} \frac{2 g_r g_{j-r}}{j-2r}\sin((j-2r)\theta) = \sin\theta \sum_{r=0}^{(j-1)/2} \frac{2 g_r g_{j-r}}{j-2r} U_{j-2r-1}(x),
    $$
    where $U_m$ is the Chebyshev polynomial of the second kind (degree $m$). Thus $Q_j(0) = Q_j(\pi) = 0$, and integration by parts gives
    $$
    \int_0^\pi f_+(\theta) P_j(\cos\theta)\,d\theta = -\int_0^\pi f_+'(\theta) Q_j(\theta)\,d\theta = \frac{(n-1)^2}{2}\int_{-1}^1 P_{n-2}(x)\frac{Q_j(\arccos x)}{\sqrt{1-x^2}}\,dx.
    $$
    Since $Q_j(\arccos x)/\sqrt{1-x^2}$ is a polynomial of degree $j - 1$, this vanishes for all odd $j \le n - 3$. For $j = n - 1$, its leading term comes solely from $r = 0$: $\frac{2 g_{n-1}}{n-1} 2^{n-2} x^{n-2} = \frac{2^{n-1} g_{n-1}}{n-1} x^{n-2}$. Since the leading coefficient of $P_{n-2}(x)$ is $2^{n-2} g_{n-2}$ and $\frac{g_{n-1}}{g_{n-2}} = \frac{2n-3}{2n-2}$, the coefficient of $P_{n-2}$ is $\frac{2}{n-1}\cdot\frac{2n-3}{2n-2} = \frac{2n-3}{(n-1)^2}$. Multiplying by $\frac{(n-1)^2}{2}\int_{-1}^1 P_{n-2}(x)^2\,dx = \frac{(n-1)^2}{2n-3}$ gives $1$.

By Lemma 3.1, $S_+(n)$ is exact.

**Part 2 ($S_-$).** First recall the standard identity $P_m'(y) = \sum_{\substack{0 \le k < m \\ m-k\text{ odd}}}(2k+1) P_k(y)$, which holds by integrating $(P_{k+1}' - P_{k-1}') = (2k+1)P_k$ by telescoping. For even $n$, $m = n - 1$ is odd, so $\frac{1}{2}P_{n-1}'(y) = \sum_{k=0,\text{ even}}^{n-2}(k + \frac{1}{2})P_k(y)$, establishing the equality of the two expressions for $S_-(n)$.
- (i) $\psi \mapsto S_-(n; \theta, \psi) \in \sin\psi \cdot \mathrm{span}\{P_0(y),\dots,P_{n-1}(y)\} = V_-$.
- (ii) Differentiating in $\theta$ gives
  $$
  D_-(n; \theta, \psi) = -\partial_\theta S_-(n; \theta, \psi) = \frac{\sin\theta\sin\psi}{2}\left[\sum_{k=0}^{n-1}(2k+1) P_k'(x) P_k(y) - P_n'(x) P_{n-1}'(y)\right].
  $$
  Substituting $P_m' = \sum_{j<m,\,m-j\text{ odd}}(2j+1)P_j$ (note $n$ is even so $P_n'$ sums over odd $j \le n-1$, while $P_{n-1}'$ sums over even $l \le n-2$):
  - for $j$ odd, $l$ even with $j < l$: the coefficient of $\frac{1}{2}\sin\theta\sin\psi(2j+1)(2l+1)P_j(x)P_l(y)$ is $1 - 1 = 0$;
  - for $j$ odd, $l$ even with $j > l$: the coefficient is $0 - 1 = -1$;
  - for $j$ even, $l$ odd with $j < l$: the coefficient is $1 - 0 = +1$;
  - for $j$ even, $l$ odd with $j > l$: the coefficient is $0 - 0 = 0$;
  - for $j + l$ even: the coefficient is $0$.
  Grouping by the odd index $l \in \{1, 3, \dots, n-1\}$ and re-summing $\sum_{j<l,\,j\text{ even}}(2j+1)P_j(x) = P_l'(x)$ (with $\sin\theta P_l'(x) = -\partial_\theta P_l(x)$) yields
  $$
  D_-(n; \theta, \psi) = \frac{1}{2}\sum_{\substack{l=1\\l\text{ odd}}}^{n-1}(2l+1)\Bigl[(-\partial_\theta P_l(x))(\sin\psi P_l(y)) - (\sin\theta P_l(x))(-\partial_\psi P_l(y))\Bigr],
  $$
  which is manifestly in $V_-$ as a function of $\theta$ (and manifestly skew-symmetric).
- (iii) Since $n$ is even, $P_n(1) = P_n(-1) = 1$ and $P_k(1) + P_k(-1) = 2\cdot\mathbf{1}_{k\text{ even}}$, so
  $$
  S_-(n; 0, \psi) + S_-(n; \pi, \psi) = \sin\psi\left[\sum_{\substack{k=0\\k\text{ even}}}^{n-2}(2k+1) P_k(y) - P_{n-1}'(y)\right] = 0.
  $$
- (iv) For $\phi(\theta) = \sin\theta\,P_j(\cos\theta)$ ($0 \le j \le n-1$), $\int_0^\pi S_-(n; \theta, \psi)\sin\theta P_j(\cos\theta)\,d\theta = \sin\psi P_j(y)$ because $\int_{-1}^1 P_k(x)P_j(x)\,dx = \frac{2}{2k+1}\delta_{jk}$ and $\int_{-1}^1 P_n(x)P_j(x)\,dx = 0$.

By Lemma 3.1, $S_-(n)$ is exact.

**Part 3 (Parity and exact rationality).** Under $\theta \mapsto \pi - \theta$, $\psi \mapsto \pi - \psi$, $P_k(-x) = (-1)^k P_k(x)$, so $\rho_{1,\pm}(\pi - \theta) = \rho_{1,\pm}(\theta)$ and $\rho_{2,\pm}^c(\pi - \theta, \pi - \psi) = \rho_{2,\pm}^c(\theta, \psi)$. Since $\cos(t(\pi - \theta)) = (-1)^t\cos(t\theta)$, $\mathbb{E}^\pm[T_{t,L}] = 2\int_0^\pi \cos(t\theta)\rho_{1,\pm}(\theta)\,d\theta = 0$ for every odd $t$.

For exact rationality of $\mathbb{E}^\pm[T_{t,L}]$ and $K_\pm(t, n)$ for every even $n \ge 2$ and every $t \ge 1$, use (5.1) and the elementary integrals on $[0, \pi]$:
$$
\int_0^\pi \sin(r\theta)\,d\theta = \frac{2}{r}\mathbf{1}_{r\text{ odd}}, \qquad
\int_0^\pi \cos(r\theta)\sin(q\theta)\,d\theta = \frac{2q}{q^2 - r^2}\mathbf{1}_{r+q\text{ odd}}, \qquad
\int_0^\pi \cos(r\theta)\bigl(\theta - \tfrac{\pi}{2}\bigr)\,d\theta = \frac{-2}{r^2}\mathbf{1}_{r\text{ odd}},
$$
all of which lie in $\mathbb{Q}$.
- For $S_+(n)$: $\mathbb{E}^+[T_{t,L}]$ pairs $\cos(t\theta)$ (even $t$) with $\sin\theta P_k(x)^2$ (sine series) and $f_+(\theta) P_{n-1}(x)$ (combination of $(\theta - \pi/2)\cos(\text{odd}\cdot\theta)$ and $\sin(\text{even}\cdot\theta)\cos(\text{odd}\cdot\theta)$), all in $\mathbb{Q}$. In $K_+(t, n)$, every factor in $S_+(\theta,\psi)S_+(\psi,\theta)$ separates into $\int_0^\pi \cos(t\theta)\sin\theta P_a(x) P_b(x)\,d\theta$ and $\int_0^\pi \cos(t\psi) P_c(y) (\epsilon P_d)(y)\,d\psi$ (all in $\mathbb{Q}$); every factor in $D_+(\theta,\psi)(\epsilon_\psi S_+)(\theta,\psi)$ separates into the same two types (all in $\mathbb{Q}$); and in $D_+(\theta,\psi)\cdot\frac{1}{2}\operatorname{sgn}(\theta-\psi)$, each term pairs $\cos(a\theta)$ and $\cos(b\psi)$ with $a + b$ odd, where $\frac{1}{2}\int_0^\pi \operatorname{sgn}(\theta-\psi)\cos(q\psi)\,d\psi$ equals $\frac{\sin(q\theta)}{q}$ ($q \ge 1$) or $\theta - \frac{\pi}{2}$ ($q = 0$), so integrating against $\cos(p\theta)$ with $p + q$ odd always lies in $\mathbb{Q}$.
- For $S_-(n)$: $\mathbb{E}^-[T_{t,L}]$ and $S_-(\theta,\psi)S_-(\psi,\theta)$ separate into integrals of $\cos(t\theta)\sin\theta P_a(x) P_b(x)$ (pure $\mathbb{Q}$). In $D_-(\theta,\psi)(\epsilon_\psi S_-)(\theta,\psi)$, since $\epsilon(\sin(q\cdot))(\psi) = -\frac{\cos(q\psi)}{q} + \frac{1+(-1)^q}{2q}$ is a cosine polynomial, each variable integrates $\cos(t\theta)\sin\theta P_a(x) P_b(x)$ (pure $\mathbb{Q}$). In $D_-(\theta,\psi)\cdot\frac{1}{2}\operatorname{sgn}(\theta-\psi)$, each term pairs $\sin(p\theta)$ and $\sin(q\psi)$ with $p + q$ odd; the inner integral $\frac{1}{2}\int_0^\pi \operatorname{sgn}(\theta-\psi)\cos(t\psi)\sin(q\psi)\,d\psi$ is a $\mathbb{Q}$-linear combination of $1$ and $\cos((t\pm q)\theta)$, and integrating against $\cos(t\theta)\sin(p\theta)$ (frequencies $p \pm t$) yields pure $\mathbb{Q}$.

Hence $\mathbb{E}^\pm[T_{t,L}] \in \mathbb{Q}$ and $K_\pm(t, n) \in \mathbb{Q}$ for every even $n \ge 2$ and every integer $t \ge 1$. $\square$

---

## 6. Theorem 4: Exact Heisenberg-Scale 1-Point Trace Laws for $\tau > 1$

Let $\nu_m := \sum_{r=0}^m g_r g_{m-r}\delta_{(m-2r)/m}$ be the discrete probability measure on $[-1, 1]$ for $m \ge 1$, and let $\nu_{\mathrm{arc}}(dx) = \frac{dx}{\pi\sqrt{1-x^2}}$ be the arcsine probability measure on $[-1, 1]$ (if $X \sim \nu_{\mathrm{arc}}$, then $X \stackrel{d}{=} \cos\alpha$ with $\alpha \sim \mathrm{Unif}[0,\pi]$, so $\mathbb{E}[X^{2j}] = \frac{1}{\pi}\int_0^\pi \cos^{2j}\alpha\,d\alpha = g_j$ and $\mathbb{E}[X^{2j+1}] = 0$).

**Lemma 4.1 (Moments and weak convergence of $\nu_m$).** *Define $\mu_{m, p} := \sum_{r=0}^m g_r g_{m-r}(m - 2r)^p$ for integers $m \ge 1$, $p \ge 0$. Then:*
1. *$\mu_{m, 2j+1} = 0$, $0 \le \mu_{m, 2j} \le m^{2j}$, and $\lim_{m\to\infty} \mu_{m, 2j}/m^{2j} = g_j$ for every $j \ge 0$.*
2. *For every $m \ge 1$ and $j \ge 1$, $|\mu_{m, 2j} - \mu_{m-1, 2j}| \le 2j\,m^{2j-1}$, and $\lim_{m\to\infty} \frac{\mu_{m, 2j} - \mu_{m-1, 2j}}{2j\,m^{2j-1}} = g_j$.*
3. *$\nu_m \Rightarrow \nu_{\mathrm{arc}}$ weakly on $[-1, 1]$ as $m \to \infty$; hence for every continuous $f : [-1, 1]^2 \to \mathbb{R}$, $\lim_{m\to\infty} \int f\,d(\nu_m \otimes \nu_{m+1}) = \int f\,d(\nu_{\mathrm{arc}}\otimes \nu_{\mathrm{arc}})$ (and similarly for $\nu_m \otimes \nu_m$).*

*Proof.* From (5.1) evaluated at $\theta = i s$ ($s \in \mathbb{R}$),
$$
\sum_{p=0}^\infty \frac{\mu_{m, p}}{p!} s^p = \sum_{r=0}^m g_r g_{m-r} e^{(m-2r)s} = P_m(\cosh s).
$$
Parity immediately gives $\mu_{m, 2j+1} = 0$, and $\sum_{r=0}^m g_r g_{m-r} = 1$ with $|m-2r| \le m$ gives $0 \le \mu_{m, 2j} \le m^{2j}$. By Laplace's integral representation,
$$
P_m(\cosh s) = \frac{1}{\pi}\int_0^\pi A(\phi, s)^m\,d\phi, \qquad A(\phi, s) := \cosh s + \sinh s\,\cos\phi = e^s\cos^2\frac{\phi}{2} + e^{-s}\sin^2\frac{\phi}{2}.
$$
*(Note: for all $p \ge 0$, $A_p(\phi) := \left.\partial_s^p A(\phi, s)\right|_{s=0} = \cos^2(\phi/2) + (-1)^p\sin^2(\phi/2) \in [-1, 1]$, so $|A_p(\phi)| \le 1$.)*
Since $|A(\phi, s/m)| \le \sum_{p=0}^\infty \frac{|s/m|^p}{p!} = e^{1/m}$ for $|s| = 1$, we have $|A(\phi, s/m)^m| \le e$ and $A(\phi, s/m)^m \to e^{s\cos\phi}$ uniformly on $|s| = 1$ for each fixed $\phi \in [0,\pi]$. By Cauchy's integral formula on $|s| = 1$,
- $\frac{1}{m^{2j}}\left.\partial_s^{2j} A(\phi, s)^m\right|_{s=0} = \left.\partial_s^{2j} A(\phi, s/m)^m\right|_{s=0} \to \cos^{2j}\phi$, bounded in modulus by $e\,(2j)!$; dominated convergence yields $\mu_{m, 2j}/m^{2j} \to \frac{1}{\pi}\int_0^\pi \cos^{2j}\phi\,d\phi = g_j$.
- For $A(\phi, s)^m - A(\phi, s)^{m-1} = A(\phi, s)^{m-1}(A(\phi, s) - 1)$, every Taylor coefficient at $s = 0$ is bounded in modulus by the corresponding coefficient of $e^{(m-1)s}(e^s - 1) = e^{ms} - e^{(m-1)s}$ (since $A_0(\phi) - 1 = 0$ and $|A_p(\phi)| \le 1$ for all $p$), giving
  $$
  |\mu_{m, 2j} - \mu_{m-1, 2j}| \le m^{2j} - (m-1)^{2j} \le 2j\,m^{2j-1}.
  $$
  Moreover, on $|s| = 1$, $m\bigl(A(\phi, s/m)^m - A(\phi, s/m)^{m-1}\bigr) \to s\cos\phi\,e^{s\cos\phi}$ uniformly and is bounded in modulus by $m(e^{1/m} - 1)e \le e^2$; Cauchy's integral formula and dominated convergence yield
  $$
  \lim_{m\to\infty}\frac{\mu_{m, 2j} - \mu_{m-1, 2j}}{2j\,m^{2j-1}} = \frac{1}{2j\pi}\int_0^\pi \left.\frac{d^{2j}}{ds^{2j}}\right|_{s=0}\!\bigl(s\cos\phi\,e^{s\cos\phi}\bigr)\,d\phi = \frac{1}{\pi}\int_0^\pi \cos^{2j}\phi\,d\phi = g_j.
  $$
Finally, (1) implies $\int p\,d\nu_m \to \int p\,d\nu_{\mathrm{arc}}$ for every polynomial $p$ on $[-1, 1]$, hence for every continuous $f$ by Weierstrass approximation (and similarly on $[-1, 1]^2$ by Stone–Weierstrass). $\square$

**Theorem 4.** *For every fixed $\tau > 1$ and every sequence of even integers $t_n = 2k_n$ with $k_n/n \to \tau$ (while $\mathbb{E}^\pm[T_{t,L}] = 0$ for every odd $t$):*
1. $$
   \lim_{n\to\infty} \mathbb{E}_{S_-(n)}[\operatorname{Tr} U^{2k_n}] = -1 + \frac{2}{\pi} E(\tau^{-2}).
   $$
2. $$
   \lim_{n\to\infty} \mathbb{E}_{S_+(n)}[\operatorname{Tr} U^{2k_n}] = -\frac{2}{\pi}\bigl(K(\tau^{-2}) - E(\tau^{-2})\bigr) + \frac{2}{\pi}\int_{-1}^{1}\frac{dx}{(2\tau + x)\sqrt{(2\tau + x)^2 - 1}\,\sqrt{1 - x^2}}.
   $$
*Moreover, for any $\delta > 0$, $|\mathbb{E}_{S_\pm(n)}[\operatorname{Tr} U^t]|$ is uniformly bounded for all even $n \ge 2$ and all integers $t \ge 2n(1+\delta)$.*

*Proof.* First decompose the bulk Legendre trace term $T_1(m, 2k) := 2\int_0^\pi \cos(2k\theta)\sin\theta\,K_{\mathrm{Leg}}(m; \cos\theta, \cos\theta)\,d\theta$ for any integer $m \ge 1$ and $k > m$. By the Christoffel–Darboux identity, $K_{\mathrm{Leg}}(m; x, x) = \frac{m}{2}\bigl(P_m'(x) P_{m-1}(x) - P_{m-1}'(x) P_m(x)\bigr)$. Since $-\sin\theta P_j'(\cos\theta) = \partial_\theta P_j(\cos\theta)$,
$$
T_1(m, 2k) = m\int_0^\pi \cos(2k\theta)\bigl[P_m(\cos\theta)\partial_\theta P_{m-1}(\cos\theta) - P_{m-1}(\cos\theta)\partial_\theta P_m(\cos\theta)\bigr]\,d\theta.
$$
Insert (5.1) with $a = m - 2r$, $b = m - 1 - 2s$, $w_a = g_r g_{m-r}$, $w_b = g_s g_{m-1-s}$. Notice $\int_0^\pi \cos(2k\theta)\cos(a\theta)(-b\sin(b\theta))\,d\theta = -\frac{b}{4}\sum_{\sigma,\rho\in\{\pm 1\}}\frac{2}{b+\rho(2k+\sigma a)}$; symmetry $a \mapsto -a$, $b \mapsto -b$ simplifies all four terms to $\frac{2}{2k+a+b}$, giving
$$
R_1^-(m, 2k) := \int_0^\pi \cos(2k\theta)\,P_m(\cos\theta)\partial_\theta P_{m-1}(\cos\theta)\,d\theta = -2\sum_{r=0}^m\sum_{s=0}^{m-1} w_a w_b \frac{b}{2k + a + b}, \tag{6.1}
$$
and similarly
$$
T_1(m, 2k) = -2m\sum_{r=0}^m\sum_{s=0}^{m-1} w_a w_b \frac{b - a}{2k + a + b}. \tag{6.2}
$$
*(Specifically, $\cos(2k\theta)\cos(a\theta)\sin(b\theta) = \frac{1}{4}\sum_{\sigma,\rho\in\{\pm 1\}}\sin((b+\rho 2k+\sigma a)\theta)$ and $\int_0^\pi \sin(q\theta)\,d\theta = \frac{2}{q}$ for odd $q$; replacing $(a, b) \mapsto (-a, -b)$ where needed turns all four terms into $\frac{2}{2k+a+b}$, giving $-\frac{b}{4}\cdot 4\cdot\frac{2}{2k+a+b} = -\frac{2b}{2k+a+b}$.)*

Since $k > m$, $|a + b| \le 2m - 1 < 2k$, so $\frac{1}{2k+a+b} = \sum_{l=0}^\infty \frac{(-1)^l(a+b)^l}{(2k)^{l+1}}$ converges absolutely.

**Limit of $R_1^-(n, 2k_n)$.** In (6.1), only odd $l = 2j - 1$ ($j \ge 1$) survive parity, giving
$$
R_1^-(n, 2k_n) = 2\sum_{j=1}^\infty \frac{1}{(2k_n)^{2j}} \sum_{r=0}^n\sum_{s=0}^{n-1} w_a w_b\, b(a+b)^{2j-1}
= 2\sum_{j=1}^\infty \frac{1}{(2k_n)^{2j}} \sum_{i=1}^{j} \binom{2j-1}{2i-1} \mu_{n, 2j-2i}\,\mu_{n-1, 2i}.
$$
Each term is nonnegative and bounded by $\frac{2}{(2k_n)^{2j}} n^{2j} 2^{2j-2} = \frac{1}{2}(n/k_n)^{2j}$, which is summable uniformly once $k_n/n \ge 1 + \delta/2$. By Lemma 4.1(1) and dominated convergence,
$$
\lim_{n\to\infty} R_1^-(n, 2k_n) = \frac{1}{2}\sum_{j=1}^\infty \left(\frac{1}{4\tau^2}\right)^j \cdot 4\sum_{i=1}^j \binom{2j-1}{2i-1} g_{j-i} g_i.
$$
By symmetry $i \mapsto j - i$? Write the inner sum directly via the generating function: for independent $X, Y \sim \nu_{\mathrm{arc}}$,
$$
2\sum_{i=1}^j \binom{2j-1}{2i-1} g_{j-i} g_i = 2\,\mathbb{E}\bigl[Y(X+Y)^{2j-1}\bigr] = \mathbb{E}\bigl[(X+Y)^{2j}\bigr].
$$
Since $g_r = 4^{-r}\binom{2r}{r}$, Vandermonde's identity gives
$$
\mathbb{E}\bigl[(X+Y)^{2j}\bigr] = \sum_{i=0}^j \binom{2j}{2i} g_{j-i} g_i = 4^{-j}\binom{2j}{j}\sum_{i=0}^j \binom{j}{i}^2 = 4^{-j}\binom{2j}{j}^2 = 4^j g_j^2. \tag{6.3}
$$
Hence $\lim_{n\to\infty} R_1^-(n, 2k_n) = \sum_{j=1}^\infty g_j^2 \tau^{-2j} = -1 + \frac{2}{\pi} K(\tau^{-2})$ (and uniformly bounded by $\frac{1}{2(\tau_0^2 - 1)}$ for $k/n \ge \tau_0 > 1$).

**Limit of $T_1(m_n, 2k_n)$ (for $m_n = n$ or $m_n = n - 1$).** From (6.2), expanding $\frac{1}{2k+a+b}$ and retaining only odd $l = 2M - 1$ ($M \ge 1$) yields
$$
T_1(m, 2k) = 2m\sum_{M=1}^\infty \frac{1}{(2k)^{2M}}\sum_{r=0}^m\sum_{s=0}^{m-1} w_a w_b (b - a)(a + b)^{2M-1}
= 2m\sum_{M=1}^\infty \frac{S_{m, M}}{(2k)^{2M}},
$$
where
$$
S_{m, M} = \sum_{i=0}^M \left[\binom{2M-1}{2i-1} - \binom{2M-1}{2i}\right] \mu_{m, 2M-2i}\,\mu_{m-1, 2i}
$$
(with $\binom{2M-1}{-1} = \binom{2M-1}{2M} = 0$). By the symmetry $i \mapsto M - i$, we have $\binom{2M-1}{2(M-i)-1} - \binom{2M-1}{2(M-i)} = \binom{2M-1}{2i} - \binom{2M-1}{2i-1}$, so replacing $\mu_{m-1, 2i}$ by $\mu_{m, 2i}$ gives identically $0$. Hence
$$
S_{m, M} = \sum_{i=1}^M \left[\binom{2M-1}{2i-1} - \binom{2M-1}{2i}\right] \mu_{m, 2M-2i}\,\bigl(\mu_{m-1, 2i} - \mu_{m, 2i}\bigr).
$$
By Lemma 4.1(1)–(2), since $\sum_{i=1}^M \bigl(\binom{2M-1}{2i-1}+\binom{2M-1}{2i}\bigr)(2i) \le 2M\sum_{l=0}^{2M-1}\binom{2M-1}{l} = M\cdot 4^M$,
$$
\left|\frac{2m\,S_{m, M}}{(2k)^{2M}}\right| \le \frac{2m}{(2k)^{2M}}\sum_{i=1}^M \left(\binom{2M-1}{2i-1} + \binom{2M-1}{2i}\right) m^{2M-2i}\,(2i\,m^{2i-1}) \le 2M\left(\frac{m}{k}\right)^{2M},
$$
which is uniformly summable for $k/m \ge 1 + \delta/2$. Taking $m \to \infty$ termwise via Lemma 4.1(1)–(2) gives
$$
\lim_{n\to\infty} \frac{2m_n S_{m_n, M}}{(2k_n)^{2M}} = \frac{-2}{(4\tau^2)^M}\sum_{i=1}^M 2i\left[\binom{2M-1}{2i-1} - \binom{2M-1}{2i}\right] g_{M-i} g_i.
$$
Using $\binom{2M-1}{2i-1} - \binom{2M-1}{2i} = \binom{2M}{2i}\left(\frac{2i}{M} - 1\right)$ and $\binom{2M}{2i} g_{M-i} g_i = 4^{-M}\binom{2M}{M}\binom{M}{i}^2 = g_M\binom{M}{i}^2$, and symmetrizing $i \leftrightarrow M - i$ (which replaces $2i$ by $i - (M-i) = 2i - M$):
$$
\sum_{i=0}^M 2i\left(\frac{2i}{M} - 1\right)\binom{M}{i}^2 = \frac{1}{M}\sum_{i=0}^M (2i - M)^2\binom{M}{i}^2 = \frac{1}{M}\left[M^2\binom{2M}{M} - 4M^2\binom{2M-2}{M}\right] = \frac{M}{2M-1}\binom{2M}{M}.
$$
*(Here $\sum_{i=0}^M i(M-i)\binom{M}{i}^2 = M^2\sum_{i=1}^{M-1}\binom{M-1}{i-1}\binom{M-1}{i} = M^2\binom{2M-2}{M}$ by Vandermonde, and $1 - \frac{4\binom{2M-2}{M}}{\binom{2M}{M}} = 1 - \frac{2(M-1)}{2M-1} = \frac{1}{2M-1}$.)*
Therefore
$$
\lim_{n\to\infty} \frac{2m_n S_{m_n, M}}{(2k_n)^{2M}} = \frac{-2 g_M}{(4\tau^2)^M}\cdot\frac{M}{2M-1}\binom{2M}{M} = -\frac{2M}{2M-1} g_M^2 \tau^{-2M}.
$$
Summing over $M \ge 1$ gives (since $1 + \frac{1}{2M-1} = \frac{2M}{2M-1}$)
$$
\lim_{n\to\infty} T_1(m_n, 2k_n) = -\sum_{M=1}^\infty \left(1 + \frac{1}{2M-1}\right) g_M^2 \tau^{-2M} = -\frac{2}{\pi}\bigl(K(\tau^{-2}) - E(\tau^{-2})\bigr). \tag{6.4}
$$
*(This also proves $|\mathbb{E}^-[T_{2k}]| \le \sum_{M=1}^\infty (2M + \frac{1}{2})(m/k)^{2M}$ uniformly for $k/m \ge \tau_0 > 1$.)*

Adding (6.4) ($m_n = n$) and $\lim R_1^-(n, 2k_n) = -1 + \frac{2}{\pi}K(\tau^{-2})$ yields part (1): $g_-(\tau) = -1 + \frac{2}{\pi}E(\tau^{-2})$.

**Limit of $R_1^+(n, 2k_n)$.** By Theorem 3(1),
$$
R_1^+(n, 2k_n) = -(n-1)^2\int_0^\pi \cos(2k_n\theta)\,P_{n-1}(\cos\theta)\left(\int_{\pi/2}^\theta P_{n-2}(\cos\alpha)\,d\alpha\right) d\theta.
$$
Insert (5.1) for $P_{n-1}(\cos\theta)$ ($a = n-1-2r$ odd) and $\int_{\pi/2}^\theta P_{n-2}(\cos\alpha)\,d\alpha$ ($b = n-2-2s$ even, giving $\frac{\sin(b\theta)}{b}$ for $b \neq 0$ and $\theta - \frac{\pi}{2}$ for $b = 0$). Since $2k_n + a$ is odd and $|2k_n \pm a| > |b|$ (for $k_n \ge n$),
- for $b \neq 0$: $\int_0^\pi \cos(2k_n\theta)\cos(a\theta)\frac{\sin(b\theta)}{b}\,d\theta = \frac{1}{b}\left(\frac{b}{b^2 - (2k_n+a)^2} + \frac{b}{b^2 - (2k_n-a)^2}\right) = \frac{2}{b^2 - (2k_n+a)^2}$ (using $a \mapsto -a$);
- for $b = 0$: $\int_0^\pi \cos(2k_n\theta)\cos(a\theta)(\theta - \frac{\pi}{2})\,d\theta = \frac{-1}{(2k_n+a)^2} + \frac{-1}{(2k_n-a)^2} = \frac{-2}{(2k_n+a)^2}$, which agrees with $\frac{2}{b^2 - (2k_n+a)^2}$ at $b = 0$.

Therefore,
$$
R_1^+(n, 2k_n) = 2(n-1)^2\sum_{r=0}^{n-1}\sum_{s=0}^{n-2} \frac{g_r g_{n-1-r}\,g_s g_{n-2-s}}{(2k_n + a)^2 - b^2}
= 2\int_{[-1,1]^2} \frac{d\nu_{n-1}(x)\,d\nu_{n-2}(y)}{\bigl(\frac{2k_n}{n-1} + x\bigr)^2 - \bigl(\frac{n-2}{n-1} y\bigr)^2}. \tag{6.5}
$$
For $k_n/n \ge 1 + \delta/2$, the denominator is bounded below by $(2 + \delta - 1)^2 - 1 = \delta(2 + \delta) > 0$, so $R_1^+(n, 2k_n) \le \frac{2}{\delta(2+\delta)}$ uniformly. By Lemma 4.1(3) (and uniform convergence of the integrand to $[(2\tau + x)^2 - y^2]^{-1}$ on $[-1,1]^2$),
$$
\lim_{n\to\infty} R_1^+(n, 2k_n) = 2\int_{[-1,1]^2} \frac{d\nu_{\mathrm{arc}}(x)\,d\nu_{\mathrm{arc}}(y)}{(2\tau + x)^2 - y^2}
= \frac{2}{\pi}\int_{-1}^1 \frac{dx}{(2\tau + x)\sqrt{(2\tau+x)^2 - 1}\,\sqrt{1 - x^2}},
$$
using the elementary identity $\frac{1}{\pi}\int_0^\pi \frac{d\beta}{w^2 - \cos^2\beta} = \frac{1}{w\sqrt{w^2 - 1}}$ for $w > 1$ (from $\frac{1}{w^2 - \cos^2\beta} = \frac{1}{2w}(\frac{1}{w-\cos\beta} + \frac{1}{w+\cos\beta})$ and $\frac{1}{\pi}\int_0^\pi \frac{d\beta}{w - \cos\beta} = \frac{1}{\sqrt{w^2-1}}$). Adding (6.4) ($m_n = n - 1$) yields part (2). $\square$

---

## 7. Theorem 5: Exact Heisenberg-Scale Form Factor of $S_+(n)$ for All $\tau > 1$

**Theorem 5.** *For every fixed $\tau > 1$ and every sequence of positive integers $t_n$ (even or odd) with $t_n / (2n) \to \tau$ ($n$ even),*
$$
\lim_{n\to\infty} K_+(t_n, n) = 2 - \tau\log\frac{2\tau + 1}{2\tau - 1} = K_{\mathrm{GOE}}(\tau).
$$

*Proof.* Expanding $T_{t, L}^2 = 4\sum_{i,j=1}^n \cos(t\varphi_i)\cos(t\varphi_j)$ into diagonal ($i = j$) and off-diagonal ($i \neq j$) terms and writing $\rho_{2,+} = \rho_{1,+}\otimes\rho_{1,+} + \rho_{2,+}^c$, we have (using $\rho_{2,+}^c = -S_+ S_+^T + D_+ I_+$ and $I_+ = \epsilon_\psi S_+ + \frac{1}{2}\operatorname{sgn}(\theta-\psi)$):
$$
K_+(t, n) = 1 + \frac{1}{2n}\mathbb{E}^+[T_{2t, L}] + \frac{1}{2n}\bigl(\mathbb{E}^+[T_{t, L}]\bigr)^2 + B_+(t, n) + E_+(t, n),
$$
where
$$
B_+(t, n) := \frac{2}{n}\int_0^\pi\int_0^\pi \cos(t\theta)\cos(t\psi)\,D_+(n; \theta, \psi)\cdot\frac{1}{2}\operatorname{sgn}(\theta - \psi)\,d\theta\,d\psi,
$$
$$
E_+(t, n) := \frac{2}{n}\int_0^\pi\int_0^\pi \cos(t\theta)\cos(t\psi)\bigl[-S_+(n; \theta, \psi) S_+(n; \psi, \theta) + D_+(n; \theta, \psi)(\epsilon_\psi S_+)(n; \theta, \psi)\bigr]\,d\theta\,d\psi.
$$
Fix $\delta \in (0, (\tau - 1)/2)$ so that $t_n \ge 2n(1 + \delta)$ for all sufficiently large even $n$ (and assume $n \ge \max(4, 1/\delta)$). Note $t_n - (2n - 3) \ge 2\delta n + 3 > 2\delta n \ge 2$.

**Step 1 (1-point terms).** By Theorem 4, $\mathbb{E}^+[T_{t, L}] = 0$ for odd $t$ and $|\mathbb{E}^+[T_{t, L}]|$ is uniformly bounded for even $t \ge 2n(1+\delta)$. Hence $\frac{1}{2n}\mathbb{E}^+[T_{2t_n, L}] + \frac{1}{2n}(\mathbb{E}^+[T_{t_n, L}])^2 = O(n^{-1}) \to 0$.

**Step 2 (Exact evaluation and limit of $B_+(t_n, n)$).** By Theorem 3(1) and skew-symmetry of $\operatorname{sgn}(\theta - \psi)$,
$$
B_+(t, n) = \frac{2}{n}\sum_{k=0}^{n-2} (k+1)^2 J_k(t), \qquad
J_k(t) := \int_0^\pi\int_0^\pi \cos(t\theta)\cos(t\psi)\,P_k(\cos\theta) P_{k+1}(\cos\psi)\cdot\frac{1}{2}\operatorname{sgn}(\theta - \psi)\,d\theta\,d\psi.
$$
Expand $P_k(\cos\theta) = \sum_{r=0}^k w_a\cos(a\theta)$ ($a = k - 2r$) and $P_{k+1}(\cos\psi) = \sum_{s=0}^{k+1} w_b\cos(b\psi)$ ($b = k + 1 - 2s$). For any integer $q \ge 1$, $\frac{1}{2}\int_0^\pi \operatorname{sgn}(\theta-\psi)\cos(q\psi)\,d\psi = \frac{\sin(q\theta)}{q}$. Since $t > n > k + 1 \ge |b|$, both $t \pm b \ge 1$, so
$$
\frac{1}{2}\int_0^\pi \operatorname{sgn}(\theta-\psi)\cos(t\psi)\cos(b\psi)\,d\psi = \frac{1}{2}\left[\frac{\sin((t+b)\theta)}{t+b} + \frac{\sin((t-b)\theta)}{t-b}\right].
$$
Multiplying by $\cos(t\theta)\cos(a\theta) = \frac{1}{2}[\cos((t+a)\theta) + \cos((t-a)\theta)]$ and integrating over $[0, \pi]$ (noting $a + b$ is odd, so $(t+\sigma a)+(t+\rho b)$ is odd for all $\sigma,\rho \in \{\pm 1\}$, and $\int_0^\pi \cos(p\theta)\sin(q\theta)\,d\theta = \frac{2q}{q^2 - p^2}$ for $p + q$ odd):
$$
J_k(t) = \sum_{r=0}^k\sum_{s=0}^{k+1} w_a w_b \cdot \frac{1}{4}\sum_{\sigma,\rho\in\{\pm 1\}} \frac{1}{t+\rho b}\cdot\frac{2(t+\rho b)}{(t+\rho b)^2 - (t+\sigma a)^2}
= \frac{1}{2}\sum_{r=0}^k\sum_{s=0}^{k+1} w_a w_b \sum_{\sigma,\rho\in\{\pm 1\}} \frac{1}{(\rho b - \sigma a)(2t + \rho b + \sigma a)}.
$$
By symmetry of $w_a$ under $a \mapsto -a$ and $w_b$ under $b \mapsto -b$, all four sign pairs $(\sigma, \rho)$ yield the same sum; picking $(\sigma, \rho) = (-1, -1)$ gives
$$
J_k(t) = 2\sum_{r=0}^k\sum_{s=0}^{k+1} \frac{w_a w_b}{(a - b)(2t - a - b)}.
$$
Now invoke the **exact Hilbert vanishing identity**: for every $k \ge 0$ and every $r \in \{0, \dots, k\}$ ($a = k - 2r$),
$$
2\sum_{s=0}^{k+1} \frac{w_b}{a - b} = \sum_{s=0}^{k+1} w_b\left(\frac{1}{a - b} + \frac{1}{a + b}\right) = \int_0^\pi \sin(a\theta)\,P_{k+1}(\cos\theta)\,d\theta = 0, \tag{7.1}
$$
since for $a = 0$ the integrand vanishes, while for $a \neq 0$, $\sin(a\theta) = \operatorname{sgn}(a)\sin\theta\,U_{|a|-1}(\cos\theta)$ and $\deg U_{|a|-1} = |a| - 1 \le k - 1 < k + 1$, so it is orthogonal to $P_{k+1}$. Subtracting $\frac{2}{2t-2a}\sum_{s=0}^{k+1}\frac{w_b}{a-b} = 0$ from $J_k(t)$ cancels $(a - b)$ identically:
$$
J_k(t) = 2\sum_{r=0}^k\sum_{s=0}^{k+1} w_a w_b\left(\frac{1}{(a-b)(2t-a-b)} - \frac{1}{(a-b)(2t-2a)}\right)
= -2\sum_{r=0}^k\sum_{s=0}^{k+1} \frac{w_a w_b}{(2t - a - b)(2t - 2a)}. \tag{7.2}
$$
Hence
$$
B_+(t_n, n) = -\frac{1}{n}\sum_{k=1}^{n-2} \left(\frac{k+1}{n}\right)^2 \int_{[-1,1]^2} \frac{d\nu_k(x)\,d\nu_{k+1}(y)}{\bigl(\frac{t_n}{n} - \frac{k}{2n}x - \frac{k+1}{2n}y\bigr)\bigl(\frac{t_n}{n} - \frac{k}{n}x\bigr)} + O(n^{-3}).
$$
*(Note: for $k = 0$, $J_0(t) = -\frac{2}{4t^2 - 1}$, contributing $O(n^{-3})$.)* Let $G(u, x, y) := \frac{u^2}{(2\tau - u(x+y)/2)(2\tau - ux)}$ on $[0, 1] \times [-1, 1]^2$. Since $2\tau - ux \ge 2\tau - 1 > 1$ and $2\tau - u(x+y)/2 \ge 2\tau - 1 > 1$, $G$ is uniformly continuous and bounded on $[0, 1] \times [-1, 1]^2$, and the finite-$n$ integrand converges uniformly to $G(\frac{k}{n}, x, y)$ as $n \to \infty$. Let $\varepsilon > 0$. By Lemma 4.1(3) and uniform continuity of $G$ in $u$, there exists $K_0 \ge 1$ such that for all $k \ge K_0$,
$$
\left|\int_{[-1,1]^2} G\!\left(\tfrac{k}{n}, x, y\right) d(\nu_k \otimes \nu_{k+1})(x, y) - \int_{[-1,1]^2} G\!\left(\tfrac{k}{n}, x, y\right) d(\nu_{\mathrm{arc}}\otimes\nu_{\mathrm{arc}})(x, y)\right| < \varepsilon.
$$
*(Indeed, approximating $G(u, x, y)$ uniformly within $\varepsilon/3$ on $[0,1]\times[-1,1]^2$ by a finite sum $\sum_{m=1}^M \alpha_m(u) p_m(x, y)$ of polynomials via Stone–Weierstrass reduces this directly to Lemma 4.1(3).)* The terms $1 \le k < K_0$ contribute $O(K_0^3/n^3) \to 0$. Thus
$$
\lim_{n\to\infty} B_+(t_n, n) = -\int_0^1 u^2\left(\int_{[-1,1]^2} \frac{d\nu_{\mathrm{arc}}(x)\,d\nu_{\mathrm{arc}}(y)}{\bigl(2\tau - \frac{u}{2}(x+y)\bigr)(2\tau - ux)}\right) du.
$$
To evaluate the inner integral, write $a = 2\tau/u > 2$ and symmetrize in $(x, y)$:
$$
\frac{1}{2}\left(\frac{1}{(a - \frac{x+y}{2})(a - x)} + \frac{1}{(a - \frac{x+y}{2})(a - y)}\right)
= \frac{1}{a - \frac{x+y}{2}}\cdot\frac{a - \frac{x+y}{2}}{(a - x)(a - y)} = \frac{1}{(a - x)(a - y)}.
$$
Since $\int_{-1}^1 \frac{d\nu_{\mathrm{arc}}(x)}{a - x} = \frac{1}{\pi}\int_0^\pi \frac{d\alpha}{a - \cos\alpha} = \frac{1}{\sqrt{a^2 - 1}}$ for $a > 1$, the inner integral equals $\frac{1}{u^2}\cdot\frac{1}{a^2 - 1} = \frac{1}{4\tau^2 - u^2}$. Therefore
$$
\lim_{n\to\infty} B_+(t_n, n) = -\int_0^1 \frac{u^2\,du}{4\tau^2 - u^2} = \int_0^1 \left(1 - \frac{4\tau^2}{4\tau^2 - u^2}\right) du = 1 - \tau\log\frac{2\tau + 1}{2\tau - 1}.
$$

**Step 3 (Elementary bound on $E_+(t_n, n)$).** Define the elementary integrals (for $0 \le k, k' \le n - 1$, $0 \le j \le n - 2$):
$$
A_{k, j} := \int_0^\pi \cos(t\theta)\sin\theta\,P_k(\cos\theta) P_j(\cos\theta)\,d\theta, \qquad
C_{k', j} := \int_0^\pi \cos(t\psi)\,P_{k'}(\cos\psi)(\epsilon P_j)(\psi)\,d\psi.
$$
By (5.1) and symmetry of $w_a, w_b$ under sign flips, using $\int_0^\pi \cos(p\theta)\sin\theta\,d\theta = \frac{2}{1 - p^2}\mathbf{1}_{p\text{ even}}$, $\int_0^\pi \cos(p\psi)\frac{\sin(b\psi)}{b}\,d\psi = \frac{-2}{p^2 - b^2}\mathbf{1}_{p+b\text{ odd}}$ ($b \neq 0$), and $\int_0^\pi \cos(p\psi)(\psi - \frac{\pi}{2})\,d\psi = \frac{-2}{p^2}\mathbf{1}_{p\text{ odd}}$ ($b = 0$):
$$
A_{k, j} = 2\,\mathbf{1}_{t+k+j\text{ even}}\sum_{r=0}^k\sum_{s=0}^j \frac{w_a w_b}{1 - (t + a + b)^2}, \qquad
C_{k', j} = -2\,\mathbf{1}_{t+k'+j\text{ odd}}\sum_{r=0}^{k'}\sum_{s=0}^j \frac{w_a w_b}{(t + a)^2 - b^2}. \tag{7.3}
$$
*(Note that (7.3) for $C_{k', j}$ also holds for $j = n - 1$.)* Since $t \ge 2n(1+\delta)$ with $n \ge \max(4, 1/\delta)$, for all $0 \le k' \le n-1$, $0 \le j \le n-1$, $|a| \le k' \le n-1$, $|b| \le j \le n-1$:
- $t + a + b \ge t - (2n - 2) \ge 2\delta n + 2$, so $(t + a + b)^2 - 1 \ge 4\delta^2 n^2$, giving $|A_{k, j}| \le \frac{1}{2\delta^2 n^2}$.
- $(t + a)^2 - b^2 = (t + a - b)(t + a + b) \ge (2\delta n + 2)^2 \ge 4\delta^2 n^2$, giving $|C_{k', j}| \le \frac{1}{2\delta^2 n^2}$.

Moreover, let $c_m(p) := g_{(m-p)/2} g_{(m+p)/2}$ for $|p| \le m$ with $p \equiv m \pmod 2$ (and $0$ otherwise) be the cosine coefficients of $P_m(\cos\psi)$. For every $k \ge 1$ and $0 \le r \le k - 1$, matching $r' = r + 1$ in $c_{k+1}$ with $r$ in $c_{k-1}$ gives
$$
\frac{g_{r+1} g_{k-r}}{g_r g_{k-1-r}} = \frac{2r+1}{2r+2}\cdot\frac{2k-2r-1}{2k-2r} < 1,
$$
so the difference telescopes without sign changes:
$$
\sum_{p\in\mathbb{Z}} |c_{k+1}(p) - c_{k-1}(p)| = 2 g_{k+1} + \sum_{r=0}^{k-1}\bigl(g_r g_{k-1-r} - g_{r+1} g_{k-r}\bigr) = 2 g_{k+1} + \bigl(1 - (1 - 2g_{k+1})\bigr) = 4 g_{k+1}.
$$
By induction on $m$, $g_m \le (2m+1)^{-1/2}$ (since $(2m+1)(2m+3) < (2m+2)^2$). Thus for all $1 \le k \le n - 2$ and all $0 \le j \le n - 1$ (since $t + (k+1) + j \equiv t + (k-1) + j \pmod 2$),
$$
|C_{k+1, j} - C_{k-1, j}| \le 2\sum_{p\in\mathbb{Z}} |c_{k+1}(p) - c_{k-1}(p)| \sum_{s=0}^j \frac{w_b}{(t+p)^2 - b^2} \le \frac{2\cdot 4 g_{k+1}}{4\delta^2 n^2} \le \frac{2}{\delta^2 n^2\sqrt{2k+3}}. \tag{7.4}
$$
*(Note: $|p| \le k+1 \le n-1$ and $|b| \le j \le n-1$, so $(t+p)^2 - b^2 \ge 4\delta^2 n^2$ holds for every term.)*

Now expand $E_+(t, n) = E_+^{(1)} + E_+^{(2)} + E_+^{(3)} + E_+^{(4)}$ using Theorem 3(1) ($S_+ = S_{\mathrm{b}} + S_{\mathrm{r}}$ with $S_{\mathrm{b}}(\theta,\psi) = \sin\theta K_{\mathrm{Leg}}(n-1; x, y)$ and $S_{\mathrm{r}}(\theta,\psi) = f_+(\theta) P_{n-1}(y)$):
1. *$-S_{\mathrm{b}} S_{\mathrm{b}}^T$:*
   $$
   \left|E_+^{(1)}\right| = \frac{2}{n}\sum_{j,k=0}^{n-2}\left(j+\tfrac{1}{2}\right)\left(k+\tfrac{1}{2}\right) A_{k,j}^2 \le \frac{2}{n}\left(\frac{(n-1)^2}{2}\right)^2\frac{1}{4\delta^4 n^4} \le \frac{1}{8\delta^4 n}.
   $$
2. *$-S_{\mathrm{b}} S_{\mathrm{r}}^T - S_{\mathrm{r}} S_{\mathrm{b}}^T$:* Since $S_{\mathrm{b}}(\theta,\psi) S_{\mathrm{r}}(\psi,\theta) = \sum_{j=0}^{n-2}(j+\tfrac{1}{2})[\sin\theta P_j(x) P_{n-1}(x)][f_+(\psi) P_j(y)]$ and the two cross terms are equal by $(\theta, \psi)$ symmetry,
   $$
   E_+^{(2)} = -\frac{4}{n}\sum_{j=0}^{n-2}\left(j+\tfrac{1}{2}\right) A_{n-1, j}\left(-\frac{(n-1)^2}{2} C_{j, n-2}\right) = \frac{2(n-1)^2}{n}\sum_{j=0}^{n-2}\left(j+\tfrac{1}{2}\right) A_{n-1, j}\, C_{j, n-2}.
   $$
   Since $|A_{n-1, j}| \le (2\delta^2 n^2)^{-1}$ and $|C_{j, n-2}| \le (2\delta^2 n^2)^{-1}$ for all $0 \le j \le n - 2$,
   $$
   \left|E_+^{(2)}\right| \le \frac{2(n-1)^2}{n}\cdot\frac{(n-1)^2}{2}\cdot\frac{1}{4\delta^4 n^4} \le \frac{1}{4\delta^4 n}.
   $$
3. *$-S_{\mathrm{r}} S_{\mathrm{r}}^T$:* Since $\int_0^\pi \cos(t\theta) f_+(\theta) P_{n-1}(\cos\theta)\,d\theta = -\frac{(n-1)^2}{2} C_{n-1, n-2}$,
   $$
   \left|E_+^{(3)}\right| = \frac{2}{n}\left(\frac{(n-1)^2}{2} C_{n-1, n-2}\right)^2 \le \frac{2}{n}\left(\frac{1}{4\delta^2}\right)^2 = \frac{1}{8\delta^4 n}.
   $$
4. *$D_+(\epsilon_\psi S_{\mathrm{b}} + \epsilon_\psi S_{\mathrm{r}})$:* Define a general sum $Q(\alpha, j) := \frac{1}{n}\sum_{k=0}^{n-2}(k+1)^2\bigl(\alpha_k C_{k+1, j} - \alpha_{k+1} C_{k, j}\bigr)$ for any sequence $(\alpha_k)_{k=0}^{n-1}$ with $|\alpha_k| \le M$. Shifting index $k \mapsto k - 1$ in the second sum yields
   $$
   Q(\alpha, j) = \frac{1}{n}\sum_{k=1}^{n-2} k^2 \alpha_k (C_{k+1, j} - C_{k-1, j}) + \frac{1}{n}\sum_{k=1}^{n-2}(2k+1)\alpha_k C_{k+1, j} + \frac{1}{n}\alpha_0 C_{1, j} - \frac{(n-1)^2}{n}\alpha_{n-1} C_{n-2, j}.
   $$
   Using (7.4), $|C_{k', j}| \le (2\delta^2 n^2)^{-1}$, $\sum_{k=1}^{n-2}(2k+1) = (n-1)^2 - 1 \le n^2$, and $\sum_{k=1}^{n-2} k^2(2k+3)^{-1/2} \le \int_0^n x^2(2x)^{-1/2}\,dx = \frac{\sqrt{2}}{5} n^{5/2} \le n^{5/2}$ (since $x \mapsto x^2(2x)^{-1/2}$ is increasing on $(0, \infty)$):
   $$
   |Q(\alpha, j)| \le \frac{M}{n}\left(\frac{2 n^{5/2}}{\delta^2 n^2} + \frac{n^2}{2\delta^2 n^2} + \frac{1}{2\delta^2 n^2} + \frac{n^2}{2\delta^2 n^2}\right) \le \frac{4 M}{\delta^2 n^{1/2}}.
   $$
   Applying this to:
   - $\alpha_k = A_{k, j}$ ($M = \frac{1}{2\delta^2 n^2}$), weighted by $(j + \frac{1}{2})$ and summed over $0 \le j \le n - 2$ ($\sum (j+\frac{1}{2}) = \frac{(n-1)^2}{2} \le \frac{n^2}{2}$), gives $\le \frac{n^2}{2}\cdot\frac{2}{\delta^4 n^{5/2}} = \frac{1}{\delta^4 n^{1/2}}$;
   - $\alpha_k = -\frac{(n-1)^2}{2} C_{k, n-2}$ ($M = \frac{1}{4\delta^2}$) at $j = n - 1$, gives $\le \frac{1}{\delta^4 n^{1/2}}$.
   Thus $|E_+^{(4)}| \le \frac{2}{\delta^4 n^{1/2}}$.

Combining (1)–(4), $|E_+(t_n, n)| \le \frac{9}{4\delta^4 n^{1/2}} \to 0$ as $n \to \infty$ (since $n \ge 4$). Combining Steps 1, 2, and 3 yields
$$
\lim_{n\to\infty} K_+(t_n, n) = 1 + \left(1 - \tau\log\frac{2\tau+1}{2\tau-1}\right) = 2 - \tau\log\frac{2\tau+1}{2\tau-1} = K_{\mathrm{GOE}}(\tau). \qquad \square
$$

---

## 8. Scope Boundaries and Numerical Verification Notes (Not Claimed as Theorems)

The following statements are **not** proved in Sections 3–7 and are recorded strictly as verified numerical observations / open parts:

1. **Microscopic Heisenberg-scale limit (PC-1200 main question).** Connecting $\bar{K}(\lfloor 2^L\tau\rfloor, L)$ for the microscopic kicked Ising chain with i.i.d. Gaussian longitudinal fields ($\sigma > 0$) to $K_\pm(\lfloor 2^L\tau\rfloor, 2^{L-1})$ or $K_{\mathrm{GOE}}(\tau)$ remains **open**.
2. **Benchmark regime $0 < \tau \le 1$ and $K_-(\tau)$ for $\tau > 0$.** Numerically (using our exact Theorem 3 kernels, verified in `verify.py`), both $K_+(\lfloor 2n\tau\rfloor, n)$ and $K_-(\lfloor 2n\tau\rfloor, n)$ converge to $K_{\mathrm{GOE}}(\tau)$ at rate $O(1/n)$ for all tested $\tau \in \{0.125, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0\}$ and both parities of $t$. Moreover, for $0 < \tau \le 1$ and even $t_n = 2k_n$, $t_n/(2n) \to \tau$, the numerical data match the analytic continuations:
   $$
   g_-(\tau) \stackrel{?}{=} \begin{cases} -1 + \dfrac{2}{\pi\tau}\bigl(E(\tau^2) - (1-\tau^2)K(\tau^2)\bigr), & 0 < \tau < 1, \\ -1 + \dfrac{2}{\pi}, & \tau = 1, \end{cases}
   $$
   and
   $$
   g_+(\tau) \stackrel{?}{=} -\frac{2}{\pi\tau}\bigl(K(\tau^2) - E(\tau^2)\bigr) + \frac{2}{\pi}\int_{\substack{x\in[-1,1]\\|2\tau+x|>1}} \frac{\operatorname{sgn}(2\tau+x)}{(2\tau+x)\sqrt{(2\tau+x)^2-1}\,\sqrt{1-x^2}}\,dx \quad (0 < \tau < 1),
   $$
   with continuous limit at $\tau = 1$ equal to $g_+(1) = \frac{2}{\pi}\bigl(1 - \frac{\log(2+\sqrt{3})}{\sqrt{3}}\bigr) \approx 0.15256848$ (note the $\log|\tau - 1|$ singularities cancel exactly between the two terms as $\tau \to 1^\pm$!). Proving $0 < \tau \le 1$ and $K_-(\tau) = K_{\mathrm{GOE}}(\tau)$ rigorously requires controlling the oscillatory principal-value / hard-edge crossing at $2k_n = |a + b|$ and is left open here.

---

## 9. References (Only Sources Opened in This Work)

- **[BKP18]** B. Bertini, P. Kos, and T. Prosen, *Exact Spectral Form Factor in a Minimal Model of Many-Body Quantum Chaos*, Phys. Rev. Lett. **121**, 264101 (2018), https://arxiv.org/abs/1805.00931.
- **[FBP20]** A. Flack, B. Bertini, and T. Prosen, *Statistics of the Spectral Form Factor in the Self-Dual Kicked Ising Model*, Phys. Rev. Research **2**, 043403 (2020), https://arxiv.org/abs/2009.03199 (Sec. 3.1–3.3 of the arXiv source read directly).
- **[BKP21]** B. Bertini, P. Kos, and T. Prosen, *Random Matrix Spectral Form Factor of Dual-Unitary Quantum Circuits*, Commun. Math. Phys. **387**, 597–620 (2021), https://arxiv.org/abs/2012.12254 (Sec. 2.8, Eq. (46) read from source).
- **[G25]** D. Gupta and B. Swingle, *Generalized Spectral Statistics in the Kicked Ising model*, https://arxiv.org/abs/2506.15816 (abstract and source header checked to verify no overlap on Heisenberg-scale derivation).
- **Physics Commons prior issues checked:** `#599` (PC-1199, accepted finite-$t$ spectral gaps of the dual transfer matrix) and `#1372` (PC-1200, challenge upheld clarifying Gaussian disorder premise for the fixed-time benchmark).
