# chi-exterminism-replication

Replication package for the working paper:

> Caio Gomes (August 2026). **The Closing Circuit: A Sraffian Model of Self-Reproducing Capital and Monopoly Rent.** Subtitle: *Class Struggle on the Technological Vector in the Exterminist Phase.* Independent Researcher. Working Paper, Version 1.0.

This archive collects the computational evidence and empirical material referenced in the paper. It accompanies the manuscript and is intended for readers who wish to verify the numerical claims or extend the apparatus. Every certified number cited in the paper resolves to a specific JSON or CSV under the paths below; Appendix C of the paper indexes the correspondence.

## Layout

```
chi-exterminism-replication/
├── B_i_module.py                 # Closed-form B_i verification: symmetric matrix B_i^sym(c), spectral solver, finite-difference harness, conjecture quick-check (Part I)
├── adversarial-search/           # Corrected F1 solver, CMA-ES and uniform-sampling harness, canonical counterexample file, census runs (rounds 4-5)
├── conjecture-G-attack/          # Round-4 certification fronts (25-29) and the round-5 attack archive: battery, census, GAP(kappa) sweeps, adversarial ledger
├── conjecture-G-attack-archive/  # Rounds 1-3 attack fronts (01-24), including the round-3 Obstacle frontes and the per-economy c1 recalibration of Frente 24
├── beta-tau/                     # Cross-section identification of beta and tau (April 2026)
├── firm-data/                    # Firm-level chi components 2015-2025 (Appendix empirical chi)
└── macro-data/                   # NIPA / FRED / BEA series for the chi construction
```

## Four-component replication package (Part II of the paper)

1. Closed-form $B_i$ verification: `B_i_module.py`, plus the economy-level verification sweep of the Part-I rows of the paper Table (consolidated evidence): `B_i_verification_sweep.py` (seed 12345, 2,500 admissible economies per stratum n in {2,3}, zero violations across all three checks; results in `B_i_verification_sweep_results.json`).
2. $\eta$-perturbation sweep, with the solver bug correction documented in the paper: `adversarial-search/`.
3. $\varepsilon$-perturbation and joint $(\eta, \varepsilon)$ sweeps: `adversarial-search/`.
4. Adversarial CMA-ES over $K_{\text{composite}}$ plus uniform sampling and linear-basket validation: `adversarial-search/` and `conjecture-G-attack/` (the round-5 battery records zero violations inside $K_{\text{composite}}$ across $374$ candidates, census $374/374$, plus a directed in-$K$ scan of $200/200$ with minimum margin $+0.18$).

Deterministic blocks pin seed `12345`.

## Status of the artefacts

The artefacts are released as-is, in the state in which the working paper was submitted. The round-5 ledger under `conjecture-G-attack/round5-attack/coord/` records the falsification history: the unrestricted vector form of Q8 is falsified outside $K_{\text{composite}}$ by sixteen in-domain violators, while the earlier $-2.31$ counterexample, traced to an inconsistent $(1+r_{\mathcal{V}})$ factor, does not reproduce under the corrected solver and is preserved only as artefact history (`near_miss_C_2x2.json` remains archived for reference).

`quick_stress_summary.json`, present in the April 2026 snapshot of this repository, was removed: it is superseded by the round-5 census artefacts.

## License

Code is released under the MIT License; see `LICENSE`. Data files are released under the same terms unless their primary source imposes a more restrictive licence (in which case the original licence governs and is documented in the corresponding `INDEX.md` or `README.md`).

## Citation

If you use this material, please cite the paper:

```bibtex
@unpublished{gomes2026closingcircuit,
  author = {Gomes, Caio},
  title  = {The Closing Circuit: A Sraffian Model of Self-Reproducing Capital and Monopoly Rent. Class Struggle on the Technological Vector in the Exterminist Phase},
  year   = {2026},
  note   = {Working paper, Version 1.0, Independent Researcher},
  url    = {https://github.com/caiocgomes/chi-exterminism-replication}
}
```

## Contact

caio@caiogomes.com.br
