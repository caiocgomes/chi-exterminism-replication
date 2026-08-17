# F11 — T2/T13: bandas parciais de eps e o gate do dicionário F0

**Claim auditado (coord T2/T13):** "o sampler uniforme limita matrizes para
baixo ($\geq$ 0.05) e o gate do F0 exige que a economia resolva nos 3 eps
simultaneamente — viés de seleção que exclui bandas parciais". Qual fração
de economias resolve em 1, 2 ou 3 eps? Há assimetria por região?

**Resultado: o viés é real e quantificado; o censo conta pares
(economia, eps), não economias.**

## No prior do censo (08, seeds 2026/2027/2028, 9.000 economias)

| # eps resolvidos | 2026 | 2027 | 2028 | Média |
|---|---|---|---|---|
| 0 | 2.491 (83.0%) | 2.507 (83.6%) | 2.516 (83.9%) | **83.5%** |
| 1 | 83 | 78 | 80 | 2.7% |
| 2 | 97 | 93 | 94 | 3.2% |
| 3 | 329 | 322 | 310 | **10.7%** |

- Só **~10.7% das economias resolvem nos 3 eps simultaneamente** — o gate
  do dicionário F0 (25, validação das identidades D1-D7) seleciona esse
  slice. A validação do dicionário vale para economias banda-completa, não
  para as banda-parcial (17% da amostra).
- O censo 27 conta por (economia, eps): 1.264 equilíbrios vêm de 509
  economias (17.0% das 3.000) — o "1.264" é pares, não economias (F01 já
  registrava; aqui fica a taxonomia completa).
- **Assimetria em eps: a viabilidade DECRESCE com eps** (por 3.000
  economias): eps 0.10 $\rightarrow$ 509, 0.15 $\rightarrow$ 426, 0.20 $\rightarrow$ 329 (2026; mesmo padrão
  em 2027: 493/415/322; 2028: 484/404/310). O custo de existência do
  equilíbrio sobe com o tamanho do wedge — a banda não é simétrica, e o
  eps = 0.2 (onde a violação do round 4 "-4.5e-5" vivia) é o mais pobre.

## Na região C2 (09, 2.000 economias $\times$ 3 eps)

| Estrutura A_VV | 0 eps | $\geq$ 1 | $\geq$ 2 | 3 eps |
|---|---|---|---|---|
| dominante-diagonal | 97.5% | 2.5% | 0.7% | 0.1% |
| quase-cíclica n=2 | 96.5% | 3.5% | 1.5% | 0.6% |
| cíclica n=3 | 95.8% | 4.2% | 1.2% | 0.7% |
| **Total** | **96.6%** | **3.4%** | **1.2%** | **0.5%** |

Mortes: D_VB_LO 5.462/6.000 (91%) — na região do Canal B, o equilíbrio não
existe em nenhum eps na grande maioria (rho perto de 1 + wedge grande =
p_V(0) > 1). A assimetria da região C2 não é eps-dependente: é a
inviabilidade estrutural que domina; os 3.4% que resolvem em $\geq$ 1 eps
resolvem majoritariamente em 1 só (2.3% em 1 eps, 0.5% em 3).

## Implicações

1. O claim "3.000 economias $\rightarrow$ 1.264 equilíbrios" deve ser lido como "509
   economias do prior (17%), 1.264 pares (economia, eps)". A unidade
   efetiva de amostragem para a Conjectura G é a economia (F08), e a
   cobertura per-economia é 17%, não 42% (1.264/3.000).
2. O gate do dicionário F0 (3 eps) é um viés de seleção documentado:
   afeta a validação das identidades (D1-D7 valem na fatia banda-completa),
   mas NÃO o censo 27 (que não usa o gate de 3 eps).
3. A banda alta (eps 0.2) é a menos amostrada e a do artefato histórico —
   prioridade para busca dirigida futura, junto com as regiões F07/F09.

**Arquivos:** `08-repro-seeds.py` + `08-repro-seeds-results.json`,
`09-c2-eps-bands.py` + `09-c2-eps-bands-results.json`,
`01-census-coverage-results.json` (sol_per_econ_dist).
