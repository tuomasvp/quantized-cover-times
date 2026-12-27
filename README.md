# Quantized Cover Times in Finite Markov Chains

**A Directed Cycle Limit Theorem at Twice Kemeny's Constant**

**Author:** Tuomas Peronvuo (Independent Researcher)
**Date:** 26 December 2026

This repository contains the publication-ready LaTeX manuscript, compiled 22-page PDF, Hexagon submission source bundle, and deterministic verification archive.

---

## Main Results

* **Theorems 1–4 (Quantization & Cycle Geometry):** Proves that under $\mathbb{E}_\pi C/(2K) \to 1$, the limiting law of $C^{\mathrm{ct}}/(2K)$ belongs to the discrete family $\{\mathrm{Erlang}(r)/r : r \ge 1\} \cup \{1\}$, identifies the limiting directed $q$-cycle or circle hitting kernel and spectrum, and proves an exact converse.
* **Theorems 5–8 & Corollary 9:** Establishes uniform starting-state convergence, $J_1$/rotation path limits, $1$-Wasserstein discovery-measure limits, and $K\mathfrak{e}(P) \to \infty$ for $q \ge 3$.
* **Theorem 10 & Corollary 11 (Additive Reversible Bounds):** Proves $\mathbb{E}_\pi C \ge K + n\log n - O(n\log\log n)$ and its multiscale return-trace strengthening for every finite irreducible reversible chain.

---

## Reproducible Verification

```bash
bash replay/replay.sh   # Standard Python 3.10+ (574,948 candidate geometries, 1,782 chains, 24,213 resistance checks)
```

---

## AI-Assistance Disclosure

Proof exploration, manuscript drafting, multi-role internal mathematical auditing, verification scripting, and LaTeX typesetting were conducted with AI assistance (OpenAI Astra 6.3). All theorems and proofs in this paper are unconditional and do not rely on numerical or symbolic computation; the accompanying verification archive is provided solely as an independent sanity check on finite identities and instances. Independent human peer review and formal historical priority remain unestablished.

---

## Release SHA-256 Digests

* `paper/Quantized_Cover_Times_in_Finite_Markov_Chains.pdf`: `c29ceb79fd3c37ecbec489d53d03ddd716d37f9ee30d4ee8e4046124f34c50f7`
* `paper/Quantized_Cover_Times_in_Finite_Markov_Chains.tex`: `fd8ee4b5f693f7229b512ebd5ff485f758223a08e3a8cebe5717a35208a2005b`
* `hexagon/Hexagon_Quantized_Cover_Times_Source.zip`: `18619711048a260a018e3de8f009ea5623a4dd0425fa6a141489f2c1ab731049`
* `archive/Quantized_Cover_Times_Replay.zip`: `8683e007790a800da45ad50d387f7de00f08bd312b59158a244e3c6a40b67c40`
