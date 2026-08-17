# conjecture-G-attack/

Diretório dos rounds de ataque à Conjectura G (slice operacional). Cada round mobilizou múltiplos subagentes paralelos + critic + integradora.

## Convenção de naming

`NN-frente-{nome}.md` para notes; `NN-frente-{nome}.py` para script; `.csv` / `.json` para dados primários.

| Range | Round |
|---|---|
| 01-08 | Round 1 (Frentes α/β/γ/δ + Frente 08 sobre $G_2$) |
| 09-11 | Round 2 a/b/c — primeira passagem |
| 12 | Critic 1 |
| 13-15 | Round 2 a/b/c — refinamento com feedback |
| 16 | Critic 2 |
| 17-22 | Round 3 — 6 obstáculos paralelos |
| 23 | Critic 3 |

Tags em `git tag -l` marcam o estado consolidado depois de cada round.

## Artefatos load-bearing

- `near_miss_C_2x2.json` — Canal A counterex (Frente δ round 1, paper §sec:chi-vector-general)
- `11-counterex-C2.0.json` + `_verify_counterex_C2.py` — Canal B counterex (Frente c round 1)
- `15-randomwalk-results.json` + `19-obs3-walks-with-rV.csv` — walks Canal B com $r_V$ medido por step (resolveu o gap de Critic 2 §4)
- `21-obs5-frontier-AI-data.json` — primitivos calibrados da economia frontier-AI abril 2026

## Tese final consolidada (Critic 3 + Integradora round-3)

Três buckets, alinhados com `23-critic3.md` §"Síntese final":

- **FATOS** — decomposição Schur-complement, $\mathcal{S}_V \approx$ spectral, composto $\geq 0.887$ em walks, frontier-AI em $K^{\dagger\dagger}$ margem 0.79, looseness $\sim 70\times$ NÃO está nos 3 produtos da cadeia
- **CONJECTURA CERTIFICADA com escopo restrito** — $K^{\dagger\dagger}$ (align $\geq 0.45$ AND primitivity_gap $\geq 0.045$) FPR=0/173 walks; $G_{\text{refined}}^{(2),\text{new}} = +0.34$ em frontier-AI 2026
- **PROGRAMA ABERTO** — 5 obstáculos (Canal C/D não-testado; HC1 vs HC2 não discriminado; recalibração $c_1$; generalização Brasil/China/EU; calibração per-regime)

Linguagem-chave para o paper: *"candidate operational form, certified empirically on documented falsifiers (vizinhança de C2) and on frontier-AI 2026 calibration; universal certification beyond C2-vicinity is open programme"*.

## Common mistakes
- NÃO sobrepor arquivo `NN-*` existente — sempre usar próximo número livre
- Ler `.md` / `.json` / `.csv` (durables) ao analisar resultado de subagente — NUNCA ler a transcript JSONL bruta no `output_file` (overflow garantido)
- Disparar Critic com agent_type `critic` (existe), não `general-purpose`
