# F01 — Repro­du­ti­bi­li­da­de do censo (27-F2) e da sonda (28-F2b): CONFIRMADO

**Claim auditado:** "Censo (3.000 economias, n em {2,3}, banda completa): 1.264
equilíbrios, zero violações de Lemma A, Lemma B, Q8 — dentro E fora de K"
(27-round4-F2-census.md) e "30.000 amostras adversariais ... 2.535 equilíbrios
viáveis: zero violações" (28-round4-F2b-sharpness.md).

**Método:** re-execução byte-por-byte dos scripts originais (cópias
verificadas por sha256, `amostral/repro/`) com os seeds documentados
(censo: `--seed 2026 --n-econ 3000`; sonda: `--seed 31415 --n-samples 30000`).
Solvers executados com `.venv/bin/python` do repo.

**Resultado — CENSO: CONFIRMADO.** Counts idênticos (K: 495, nonK: 769, total
1264, 0 violações em cada bucket), margens em K idênticas a $10^{-15}$
relativo, GATE PASS reproduzido. Únicas diferenças: últimos ulps em min/p05/
median (ruído de ponto flutuante entre execuções, não estrutural).

**Resultado — SONDA 28: CONFIRMADO** (detalhe em F04, aguardando auditoria do
refinamento). JSON de saída sustenta 30.000/2.535/0 e o plateau
+1.1e-6 (`refined_min_chidot: 1.1230013674692796e-06`).

**Tamanho do efeito:** nenhum — números headline reproduzem exatamente.

## Nota de interpretação (não é divergência de reprodução)

O cabeçalho "3.000 economias amostradas $\rightarrow$ 1.264 equilíbrios" esconde dois
números que o JSON não reporta e que mudam a leitura:

1. **1.264 é o número de pares (economia, eps) viáveis**, não de economias
   distintas: só **509 de 3.000 economias (17%)** contribuem algum
   equilíbrio; 329 economias viáveis nos 3 eps, 97 em 2, 83 em 1 (todos os
   de 1 eps são viáveis só em eps=0.10).
2. A viabilidade cai com eps: 509 pares em eps=0.10, 426 em 0.15, 329 em
   0.20 — o censo é dominado pela banda baixa.

Ambos os pontos são quantificados com o solver instrumentado
(`lib_instrument.py`, verificado idêntico ao de referência por teste
diferencial: 2000 economias, 0 mismatches) em `01-census-coverage-results.json`.

**Arquivos:** `repro/27-round4-F2-census.py`, `repro/28-round4-F2b-sharpness.py`
(cópias sha256-idênticas), `01-census-coverage.py`, `lib_instrument.py`,
`01-census-coverage-results.json`.
