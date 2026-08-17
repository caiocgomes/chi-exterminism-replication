# F15 — Relatório consolidado da frente amostral (round 5)

Fechamento formal da frente atk-amostral: viés de sampler, filtros de
viabilidade, plateau, reprodutibilidade do censo e famílias dirigidas.
Todos os itens da missão (5 alvos) e os pontos de tensão do coord (T1-T17,
dirigidas, repro) com veredito, evidência e artefatos. Última atualização:
2026-08-16, após adjudicação do coord (F07 CONFIRMADO).

## 1. Tabela de vereditos

| # | Claim auditado | Veredito | Finding |
|---|---|---|---|
| 1 | "3.000 economias $\rightarrow$ 1.264 equilíbrios, 0 violações" reproduzível | **CONFIRMADO** (com qualificação de unidade) | F01, F13 |
| 2 | "30.000 amostras adversariais, 2.535 viáveis, 0 violações" sustenta os números | **CONFIRMADO** nos números; **CONTESTADO** como exaustivo | F01, F02, F05 |
| 3 | Prior do censo cobre a geometria dos falsificadores históricos | **CONTESTADO** — C2-flavored e tripla fora de todos os suportes | F02, F04, F07, F09, F14 |
| 4 | Filtros de viabilidade separam a região de violação | **CONTESTADO** — filtros são existência, não truncadores | F03, F10 |
| 5 | Plateau em +1.1e-6 é o mínimo alcançável | **CONTESTADO** — 3.5e-8 com seeds novos; 1.8e-9 via minimização direta | F04 |
| 6 | "0 violações" (dentro e fora de K) | **FALSIFICADO** — 3 violações verificadas fora de K | F07, F09, F14 |
| 7 | Gate do dicionário F0 (3 eps) sem viés de seleção | **CONTESTADO** — só 10.7% resolvem nos 3 eps | F11 |
| 8 | Multiplicador operacional rank-um verificado em 40 checks | **CONFIRMADO** — 426 checks, 0 falhas, ponte vale no violador | F12 |
| 9 | Multi-h exige validação para $\lvert chidot\rvert < 1e-4$ | **CONFIRMADO e institucionalizado** — ambos recordes certificados | F13, F14 |
| 10 | Censo com 1 seed é estável | **CONFIRMADO** — 3 seeds, variação ~5% amostral, 0 violações em todos | F13 |

## 2. As três violações verificadas (fora de K, todas viáveis e interiores)

| | F07 (região C2) | F09 (tripla, 1º cruzamento) | F14 (tripla, mínimos) |
|---|---|---|---|
| chidot | -7.692e-7 | -4.630e-7 | **-3.708e-3 / -4.152e-3** |
| Sdot_V | -3.953e-6 | -5.731e-7 | -3.671e-3 / -3.876e-3 |
| Sdot_H | -1.264e-4 (Lemma B vale) | -6.495e-5 (Lemma B vale) | **+3.277e-3 / +3.511e-3 (Lemma B violado)** |
| residual | 6.7e-16 | 1.3e-15 | 4.2e-15 / 4.6e-14 |
| FD multi-h | estável (7 h) | estável (5 h) | estável em todos os h computáveis (relerr $\leq$ 1.8e-7) |
| perfil | pi_H 0.079, alpha_H 0.011, cesta 0.920, A_VH 0.70 | pi_H 0.044, alpha_H 0.012, cesta 0.966, A_VH 1.26 | pi_H 0.048-0.076, alpha_H 0.021-0.023, cesta 0.974-0.990, A_VH 2.28 |

F14 é o maior falsificador da cadeia Q8 até hoje: violação TRIPLA
(Lemma A + Lemma B + Q8) a -4e-3, 4 ordens de grandeza acima de F07/F09,
em equilíbrio genuíno, primeira quebra verificada de Lemma B no sistema
canônico WA.

## 3. Veredito adjudicado do coord (entrada F07 do ledger) + atualização F14

O coord confirmou F07 pela régua completa e registrou: C1/C2 quebrados
como afirmações exaustivas; C6 falsificada como universal; K-condicional
intacto (violador longe de K); **"Lemma B vale no violador"** (verdadeiro
para F07).

**Atualização necessária ao ledger (F14, posterior à entrada F07):** Lemma
B NÃO vale nos mínimos da família dirigida — os dois recordes profundos
têm Sdot_H = +3.3e-3/+3.5e-3 verificado por FD. O claim "Lemma B vale no
violador" deve ser qualificado para "vale em F07 (C2-flavored raso), não
vale nos recordes profundos da tripla (F14)". O K-condicional permanece
intacto: os 4 violadores estão fora de K nos 3 componentes
(max_share, chi0, composite).

## 4. Arbitragem do coord (2026-08-16) — resolvida

1. **T3 nos recordes profundos (F14): CERTIFICADO PLENO.** O coord
   re-verificou independentemente (coord/verify-F14.py): fechada idêntica
   ao último dígito, residuais 4.2e-15/4.6e-14, gates passam. A ressalva
   inicial foi RESOLVIDA por mecanismo (adendo 16/08): o D_OUTER era
   artefato do gate default tol=1e-13 do solver F0 — com tol=1e-10 (gate
   do round-5) e max_outer=2000, o FD computa nos 3 h canônicos
   {1e-3, 1e-4, 1e-5} nos dois recordes crus (chidot e Sdot_H, relerr
   $\leq$ 9.2e-9/8.6e-8) — cláusula literal do T3 satisfeita
   integralmente; a diagnose 12b (iterador) foi superseded pelo gate de
   tolerância. Lição: relaxar o par (tol, max_outer) JUNTO na régua.
   **Novo dado: na cesta OPERACIONAL do paper a tripla se preserva**
   (chidot -3.426e-3/-3.165e-3) — a falsificação atinge a Q8 do paper na
   formulação integral, e a ponte linear $\rightarrow$ operacional (F12)
   vale também na região de violação.
2. **Qualificação de Lemma B registrada no ledger:** "vale em F07
   (C2-flavored raso); NÃO vale nos recordes profundos (F14)" — primeira
   quebra verificada de Lemma B no canônico WA, agora com 2 seeds
   (F14 5050 + entry 21 seed 202).
3. **Unidade de amostragem (F11):** o "1.264 equilíbrios" são pares
   (economia, eps) de 509 economias (17% das 3.000). A cobertura
   per-economia é 17%, não 42%. Sugestão: reportar sempre pares e
   economias.

## 5. Lições de protocolo que viraram metodologia

1. **"Zeros não carregam informação fora do suporte"** (F02/F08) — virou
   registro oficial do veredito (coord).
2. **Famílias dirigidas como cobertura padrão** (coord T-DIR): o censo C1
   não dirigiu nenhuma economia das famílias que contêm as violações. A
   tripla do atk-prova deveria entrar nos priors de todo censo futuro
   (A_VH até 2.3+, cesta $\geq$ 0.97, pi_H/alpha_H 0.02-0.08, rho_HH até
   0.82).
3. **Estatística reportada deve rastrear o que afirma** (F14): o bug de
   bookkeeping do 07 (update do min_final fora do loop de candidatos)
   reportava o mínimo 4 ordens acima do real. Qualquer mínimo reportado
   deve ser reproduzido por re-execução antes de virar claim.
4. **Protocolo T3** para todo candidato com $\lvert chidot\rvert < 1e-4$:
   multi-h com re-solve end-to-end; D_OUTER classificado como
   não-computável, não como divergência.

## 6. Arquivos da frente

- Findings: `F01` a `F15` em `round5-attack/amostral/` (F15 = este).
- Scripts (seeds): `01` (2026), `02` (3030), `03` (4040), `04` (6060),
  `05` (4242 + walk 1577), `07` (5050), `08` (2026-2028), `09` (6060),
  `10b` (7171), `11`, `12`, `12b`, `06` (verificação F07).
- JSONs de evidência: `01-census-coverage-results.json`,
  `02-priors-results.json`, `03-relaxed-filters-results.json`,
  `04-c2-region-probe-results.json`, `06-negative-verification.json`,
  `07-tripla-negativo.json`, `07-tripla-deep-records.json`,
  `08-repro-seeds-results.json`, `09-c2-eps-bands-results.json`,
  `10b-multiplier-full-results.json`, `11-multih-records-results.json`,
  `12-verify-deep-records-results.json`,
  `12b-diagnose-pi-neighborhood-results.json`.
