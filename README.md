# An Unconditional Bound for Full Coverage

**Prime Sign Patterns, the Last Missing Words, and a Shorter Comparison**

**Author:** Tuomas Peronvuo (Independent Researcher)
**Date:** 27 December 2026

This repository contains the publication-ready LaTeX manuscript, compiled 24-page PDF, Hexagon submission source bundle, and deterministic Python/C++ verification archive (including the exhaustive 233,899,556-panel census for h = 4, 5, 6, 7).

---

## Main Results

* **Theorems A & B (Unconditional Full-Coverage & Translate Bounds):** Removes Dirichlet GRH from the prime-panel full-coverage upper bound, proving $\Pr(T_* \le n\,2^{\lceil C h/\log_2 h\rceil}) \to 1$ for every $C > 2/b$ (hence $C > 1$ at $Y = h^3$) and simultaneous lower bounds across all translates of prescribed distributions.
* **Theorem C (Unconditional B14 Reduction):** Removes GRH from the signed row-comparison test (B14) via localized compressed matrix Bernstein inequalities on Walsh bands.
* **Theorem D & Flip Corollary:** Isolates any remaining excess into rare underpopulated cells $\log_2\log h + O(1)$ rows closer to completion and proves missing words cannot cluster at any nontrivial Hamming radius $1 \le r < h$.
* **Exhaustive Census (h = 4..7):** Evaluates all 233,899,556 prime panels at $Y = h^3$ and $T = \lfloor n\log n\rfloor$, verified by two independent C++ implementations at $h = 7$ (231,917,400 panels) and exact Python cross-checks through $h = 6$.

---

## Reproducible Verification

```bash
cd replay
sha256sum -c SHA256SUMS
python3 check_full.py > replay.txt && diff -u checks.txt replay.txt
python3 panel_census.py census > results.txt && diff -u census_crosscheck.txt results.txt
```

---

## AI-Assistance Disclosure

Proof exploration, manuscript drafting, multi-role internal mathematical auditing, verification scripting, and LaTeX typesetting were conducted with AI assistance (OpenAI Astra 6.3). All theorems and proofs in this paper are unconditional and do not rely on numerical or symbolic computation; the accompanying verification archive is provided solely as an independent sanity check on finite identities and instances. Independent human peer review and formal historical priority remain unestablished.

---

## Release SHA-256 Digests

* `paper/An_Unconditional_Bound_for_Full_Coverage.pdf`: `ec14af6f97e12613f69ab3090954e6d36c42a90c12cb18f5c4c0e3e22948b653`
* `paper/An_Unconditional_Bound_for_Full_Coverage.tex`: `1932762c29cd35f6dfe261296e67588ea50cb64c14dcbf693cebdb02a3338092`
* `hexagon/Hexagon_Full_Coverage_Source.zip`: `e72f95831ca487afda2ad983370d5449bf8004ea007021b7c8f6284b34f3ec6b`
* `archive/Full_Coverage_Replay.zip`: `465298cf0a821dc5c9d6ed196714acd8949d3fd97bd93b85582a9aae241af706`
