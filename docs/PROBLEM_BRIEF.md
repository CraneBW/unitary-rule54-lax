# Problem Brief: Continuous-Parameter Local Lax Operator, Spectral Curve, and Exact Intertwiners for Deformed Rule 54

## 1. Core Target & Literature Baseline (Verified up to 2026-11-27)

- **Primary Reference**: Chiara Paletta and Tomaž Prosen, *"On the integrability structure of the deformed rule-54 reversible cellular automaton"*, `arXiv:2603.25424v3` (submitted 2026-03-26; v3 LaTeX source dated 2026-07-13 stored read-only at `references/2603.25424_src/DefRule54_SUBMITTED.tex`).
- **Novelty Check (Mar–Nov 2026)**:
  - Checked arXiv (`math-ph`, `cond-mat.stat-mech`, `nlin.SI`, `quant-ph`) and web up to 2026-11-27. No follow-up paper has constructed the continuous-parameter non-perturbative Lax operator, spectral curve, or symbolic intertwiners $\check{A}(u)$ and $\check{R}(v,u)$ for the unitary (or general 4-parameter) deformed Rule 54 quantum cellular automaton.

---

## 2. Exact Model Definition (Paletta–Prosen, Section 2.1 & Section 3)

Consider an even-length periodic chain of $N$ qubits $(\mathbb{C}^2)^{\otimes N}$ with discrete-time brickwork IRF propagator
$$\mathbb{U} = \mathbb{U}_{\mathrm{e}} \mathbb{U}_{\mathrm{o}}, \qquad
\mathbb{U}_{\mathrm{e}} = U_{123} U_{345} \cdots U_{N-1,N,1}, \qquad
\mathbb{U}_{\mathrm{o}} = U_{234} U_{456} \cdots U_{N,1,2},$$
where each 3-site control-control-target gate $U_{x-1,x,x+1} \in \mathrm{End}((\mathbb{C}^2)^{\otimes 3})$ is diagonal on control qubits $x-1$ and $x+1$:
$$U_{x-1,x,x+1} = \sum_{i,j,k,l=0}^1 (f_{k,l})_i^j |k\rangle\langle k|_{x-1} \otimes |i\rangle\langle j|_x \otimes |l\rangle\langle l|_{x+1},$$
with face-weight $2 \times 2$ matrices
$$f_{00} = \begin{pmatrix} \alpha & \beta \\ \gamma & \delta \end{pmatrix}, \qquad
f_{01} = f_{10} = f_{11} = X = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}.$$

### Key Parameter Regimes
1. **Unitary real-rotation slice ($0 < s < 1$, primary physics target)**:
   $$f_{00}(s) = \frac{1}{1+s^2}\begin{pmatrix} 1 - s^2 & -2s \\ 2s & 1 - s^2 \end{pmatrix} \quad \text{(rotation by } 2\arctan s\text{)}, \qquad \text{or general } f_{00} \in U(2).$$
2. **Stochastic Markov slice**: $\alpha = 1 - \gamma$, $\delta = 1 - \beta$ ($\beta, \gamma \in [0, 1]$).
3. **Full 4-parameter complex deformation**: arbitrary $(\alpha, \beta, \gamma, \delta) \in \mathbb{C}^4$ (check first what continuous gauge/similarity equivalences reduce the 4 parameters $(\alpha, \beta, \gamma, \delta)$ to genuine independent invariants!).

### What Paletta & Prosen (`arXiv:2603.25424v3`) Proved vs. Left Open
- **Proved for variable $(\alpha, \beta, \gamma, \delta)$**:
  - Diagonal $U(1)$-like soliton current $\mathcal{J} = \sum_{j=1}^{N/2}(Z_{2j-1}Z_{2j} - Z_{2j}Z_{2j+1})$ commutes with $\mathbb{U}$.
  - Shortest nontrivial non-diagonal conserved charge has range $6$ (invariant under 2-site shifts): $Q_6 = \sum_{i=1}^{N/2} q_{[2i-1, 2i+4]}$ with $[\mathbb{U}, Q_6] = 0$ and $[q_{[1,6]}, q_{[6,11]}] = 0$.
  - Single-gluing pairs of sites into $\mathbb{C}^4$ turns $Q_6$ into a 1-site translation-invariant range-3 charge $\mathcal{Q}_3 = \sum_{i=1}^{N/2} \mathrm{h}_{i,i+1,i+2}$.
  - Perturbatively up to $O(u^3)$, they constructed $Q_{10} = \mathcal{Q}_5$, $Q_{14} = \mathcal{Q}_7$, and $\check{\mathcal{L}}(u)$ up to $u^3$ for variable $(\alpha, \beta, \gamma, \delta)$, verifying $[\mathbb{U}, Q_{10}] = [\mathbb{U}, Q_{14}] = 0$. By double-gluing to $\mathbb{C}^{16}$ and invoking Hokkyo (2025), $[Q_6, Q_{4n+2}] = 0$ holds formally, **but $[\mathbb{U}, Q_{4n+2}] = 0$ for all $n$ was left as an open Conjecture (Section 3.3.1)!**
- **Proved ONLY at ONE fixed numerical point** $(\alpha, \beta, \gamma, \delta) = (\frac{1}{7}, \frac{1}{2}, \frac{1}{8}, \frac{3}{11})$:
  - Non-perturbative range-6 Lax operator $\check{\mathcal{L}}_{[1-6]}(u)$ ($64 \times 64$ matrix, diagonal in qubits $1$ and $6$, $248$ nonzero entries, $\check{\mathcal{L}}(0) = I_{64}$, $\check{\mathcal{L}}'(0) = \mathrm{h}$).
  - Crucially, **every matrix entry** was a rational function of $u$ and a **single square root** $\sqrt{G_4(u)}$ where $G_4(u)$ is a quartic polynomial in $u$ (`eq. (47)` / `f120entries`)!
  - Transfer matrix in the single-glued $\mathbb{C}^4$ picture ($\mathcal{L}_{ab,j}(u) = P_{aj}P_{bj}\check{\mathcal{L}}_{ab,j}(u)$):
    $$t(u) = \operatorname{Tr}_{a,b}\bigl(\mathcal{L}_{ab, N/2}(u) \cdots \mathcal{L}_{ab, 1}(u)\bigr).$$
  - Commutativity $[t(u), t(v)] = 0$ via the range-8 intertwiner $\check{R}(v, u)$ ($256 \times 256$, diagonal in qubits $1$ and $8$):
    $$\check{R}_{[3-10]}(v,u)\,\check{\mathcal{L}}_{[1-6]}(v)\,\check{\mathcal{L}}_{[5-10]}(u) = \check{\mathcal{L}}_{[1-6]}(u)\,\check{\mathcal{L}}_{[5-10]}(v)\,\check{R}_{[1-8]}(v,u),$$
    checked ONLY at one fixed numeric pair $(u, v) = (1/6, 2/5)$!
  - Time-conservation $[t(u), \mathbb{U}] = 0$ via the range-6 intertwiner $\check{A}(u)$ ($64 \times 64$, diagonal in qubits $1$ and $6$):
    $$\check{A}_{[3-8]}(u)\,\check{\mathcal{L}}_{[1-6]}(u)\,U_{567} U_{678} = U_{123} U_{234}\,\check{\mathcal{L}}_{[3-8]}(u)\,\check{A}_{[1-6]}(u),$$
    checked ONLY at two fixed numeric values $u = 1/6$ and $u = 2/5$!

---

## 3. Core Mission & Anti-Tunnel-Vision Strategy

### Primary Target
Construct and **rigorously prove** a closed-form **continuous-parameter** local Lax operator $\check{\mathcal{L}}(u; \text{params})$ (with spectral curve / uniformization) AND symbolic invertible intertwiners $\check{A}(u)$ and $\check{R}(v, u)$ establishing
$$[t(u), t(v)] = 0 \qquad \text{and} \qquad [t(u), \mathbb{U}] = 0$$
for **every allowed even chain length $N$** across the entire unitary deformation $0 < s < 1$ — **and if the underlying algebra permits, across the ENTIRE 4-parameter complex deformation $(\alpha, \beta, \gamma, \delta)$!**

### Crucial Anti-Tunnel-Vision Checks (Explore Early!)
1. **Gauge / similarity reduction of $(\alpha, \beta, \gamma, \delta)$**:
   Before brute-forcing 4 variables, determine all local similarity / gauge transformations and scalar rescalings on $f_{00}$ that preserve $f_{01}=f_{10}=f_{11}=X$ (or preserve integrability up to trivial similarity)! How many **genuine independent moduli** does $(\alpha, \beta, \gamma, \delta)$ actually have? (For instance, scaling $f_{00}$ vs conjugating by diagonal/antidiagonal matrices or swapping $0 \leftrightarrow 1$!)
2. **Do NOT assume the quartic $\sqrt{G_4(u)}$ is irreducible/elliptic without computing its discriminant and $j$-invariant!**
   - Reconstruct $Q_6$ symbolically in $(\alpha, \beta, \gamma, \delta)$ from $[\mathbb{U}, Q_6] = 0$ first (fast sparse linear algebra!).
   - Sample multiple rational points $(s \in \mathbb{Q} \cap (0,1)$ AND generic rational $(\alpha, \beta, \gamma, \delta)$ including Paletta–Prosen's $(1/7, 1/2, 1/8, 3/11)$ to verify conventions!), reconstruct the exact Lax operator $\check{\mathcal{L}}(u)$ and its radical $\sqrt{G_4(u)}$, and immediately check:
     - Is $G_4(u)$ genuinely a non-degenerate quartic (elliptic curve of genus 1 with non-trivial $j$-invariant), OR does $G_4(u)$ have a double root (genus 0 / rational curve!), OR is there a **much simpler spectral parameter / factorization** of $\check{\mathcal{L}}(u)$?
     - Even better: check whether the range-6 operator $\check{\mathcal{L}}_{[1-6]}(u)$ **factorizes** as a product of simpler range-3 or range-4 face tensors / lower-bond-dimension IRF tensors, OR whether the conserved-charge transfer matrix $t(u)$ is secretly built from a **smaller auxiliary space** (e.g. a 4-dimensional or 2-dimensional auxiliary space instead of $\mathbb{C}^4 \otimes \mathbb{C}^4 = \mathbb{C}^{16}$!)!
3. **Target the FULL algebraic proof (all $N$, continuous $u, v$, continuous deformation parameter(s))**:
   - Proving the exact symbolic local equations `(RLLcheck)` (for $\check{R}(v, u)$) and `(RLLUUa)` (for $\check{A}(u)$), PLUS verifying generic invertibility ($\det \check{R}(v,u) \not\equiv 0$, $\det \check{A}(u) \not\equiv 0$ — ideally factoring the determinants explicitly!), rigorously proves $[t(u), t(v)] = [t(u), \mathbb{U}] = 0$ for **all even $N$**, resolving Paletta–Prosen's Conjecture!
   - Also check the **Yang–Baxter equation** for $R$ and check the explicit **unitary / stochastic / undeformed RCA54 limits** ($s \to 0, 1$; $\beta, \gamma \to 0$) and explicit infinite tower of conserved local charges $Q_6, Q_{10}, Q_{14}, \dots$!
   - Watch for **non-triviality**: confirm the family is NOT gauge-equivalent to undeformed RCA54 ($s=0$) or trivial $f_{00}=X$ ($s=\infty$), e.g. by checking spectrum / quasi-particle dispersion / $j$-invariant / non-vanishing of $\tilde{\mathrm{h}}$ across $0 < s < 1$!

---

## 4. Verification & Deliverable Standards

1. **Exact Symbolic Verification**:
   - Every matrix identity (`[U, Q_6] = 0`, `RLL`, `ALU`, `[t(u), t(v)] = 0`, `[t(u), U] = 0`, regularity $\check{\mathcal{L}}(0) = I$, $\partial_u \log t(0) = Q_6$, invertibility / nonzero determinants) MUST be proved in **exact symbolic algebra** (over the exact polynomial/rational function field $\mathbb{Q}(\text{params}, u, v)[y]/(y^2 - G(u))$ or uniformizing algebraic curve — ZERO floating-point proof reliance!).
   - Cross-check on explicit finite chains ($N = 6, 8, 10$ as feasible) and at multiple independent rational parameter points (including Paletta–Prosen's $(1/7, 1/2, 1/8, 3/11)$, rational unitary points $s = 1/2, 1/3, 2/3$, and stochastic points).
2. **Clean Code, Certificates, and Lean 4.36.0 Formalization**:
   - Clean Python modules in `src/` and comprehensive `pytest` suite in `tests/` passing `.venv/bin/python -m pytest -v`.
   - Machine-readable exact symbolic formulas / certificates under `certificates/`.
   - Standalone Lean 4.36.0 formalization under `lean/` (`PATH="/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH" lake build && lake env lean Audit.lean`) with zero `sorry`, zero warnings, zero `Classical.choice`, auditing `#print axioms` on every exported theorem (formalizing the algebraic transfer-matrix commutativity induction from local RLL & ALU intertwiners, gauge-equivalence / parameter-reduction theorems, exact spectral-curve polynomial identities, and exact finite rational specialization checks feasible in the kernel).
   - Complete publication-ready mathematical proofs in `docs/PROOF_NOTES.md`. Do NOT run git commit/push.

---

## 5. Local Environment

- Python: `/home/ran/问题/unitary-rule54-lax/.venv/bin/python` (`pytest`, `sympy`, `mpmath`, `numpy`, `scipy` installed).
- Lean 4.36.0: `/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin/{lean,lake}` (prepend directly to `PATH`).
- C++ / GMP (`g++`, `-lgmpxx -lgmp -fopenmp`) is available if fast exact finite-field / rational interpolation is useful.
- Read-only reference: `references/2603.25424_src/DefRule54_SUBMITTED.tex` (do NOT modify `references/`).
