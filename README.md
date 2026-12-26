**Zenodo Archival DOI:** [`10.5281/zenodo.25658745`](https://doi.org)

# `jvmai.hodge` — Exact Rational Cohomology & Lean 4 Verification Engine for Generic $\mathrm{GU}(2,2)$ Weil Fourfolds

**This problem was solved using JVMAI.**

## Overview
`jvmai.hodge` is a zero-floating-point, exact-rational Java 21 verification engine and formal **Lean 4** certificate exporter built with **JVMAI** (OpenTron JVMAI + Anthropic Fable 5.2). It analyzes codimension-2 Hodge classes, 4D Hodge–Riemann primitive positivity, divisor-span independence, and Clifford / Kuga–Satake Brauer descent obstructions on generic non-split Weil-type abelian fourfolds $X$ over imaginary quadratic fields $K = \mathbb{Q}(\sqrt{-d})$ with non-norm Hermitian determinants $\delta \notin N_{K/\mathbb{Q}}(K^\times)$ and Mumford–Tate group $\mathrm{GU}(2,2)$.

## Scope Disclaimer
These computational and Lean 4 artifacts establish exact algebraic, Hodge–Riemann, and arithmetic Brauer invariants on explicit finite cohomology models ($\bigwedge^4 \mathbb{Q}^8$, $b_4 = 70$) as solved using **JVMAI**. They **neither prove nor disprove** the Rational Hodge Conjecture in general.

## Quick Start

### 1. Run the JUnit 5 Regression & Concurrency Suite
```bash
mvn test
```

### 2. Run the 16-Thread Moduli Census (`1 <= d, delta <= 50`)
Classifies all **982** square-free, non-norm $(d, \delta)$ models (511 ramified Clifford Brauer models, 471 trivial Brauer models) and writes `gu22_moduli_census_50.json`:
```bash
mvn test-compile exec:java -Dexec.mainClass="jvmai.hodge.ModuliCensusRunner" -Dexec.args="50"
```

### 3. Export a Standalone Lean 4 Certificate
Generates a zero-dependency `.lean` theorem file (`WeilFourfoldD1Delta7.lean`) verified by Lean 4 (`v4.37+`):
```bash
mvn test-compile exec:java -Dexec.mainClass="jvmai.hodge.Lean4CertificateExporter" -Dexec.args="1 7"
```

## Included Certificates (`jvmai-hodge-gu22-certificates.zip`)
* `gu22_moduli_census_50.json`: Exhaustive classification of all 982 square-free, non-norm $(d, \delta)$ models for $1 \le d, \delta \le 50$.
* `WeilFourfoldD1Delta7.lean`: Standalone Lean 4 formal certificate for $(d=1, \delta=7)$ verifying 8 theorems (`J1_squared_eq_neg_d_id`, `E1_skew_symmetric`, `J1_symplectic_compatibility`, `weil_orthogonal_to_divisor_square`, `weil_hodge_riemann_positive`, `hodge_basis_linearly_independent`, `hodge_rank_exceeds_divisor_span`, and `brauer_obstruction_non_trivial`).
* `SHA256SUMS.txt`: Cryptographic integrity manifest for all included files.