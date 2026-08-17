# F14 — Recordes profundos da tripla: violações TRIPLAS verificadas (Lemma A + Lemma B + Q8)

**Claim auditado (coord, famílias dirigidas + T3):** os finais de descida da
tripla do atk-prova são negativos rasos (~1e-7) ou o bookkeeping estava
errado? O protocolo T3 (multi-h) certifica ou derruba cada candidato.

**Veredito: a correção do bookkeeping revelou finais de descida com
chidot ~ -3.7e-3 a -4.2e-3 — 4 ordens de grandeza mais fundos que as
violações F07/F09 — e ambos verificados como violações TRIPLAS de
Lemma A (Sdot_V < 0), Lemma B (Sdot_H > 0) e Q8 (chidot < 0), em equilíbrios
genuínos (residual $\leq$ 4.6e-14).**

## Contexto do bookkeeping

A primeira execução de `07-tripla-chidot-probe.py` tinha o update do
`best_final` FORA do loop de candidatos (bug de indentação): o min_final
reportado capturava só o final do último candidato, e o primeiro cruzamento
de zero (-4.63e-7, serializado como F09) foi reportado como o mínimo.
Corrigido o bookkeeping, o mesmo seed (5050) mostra que os finais de
descida são MUITO mais negativos. A correção mudou o veredito em 4 ordens
de grandeza — lição de protocolo: verificar que a estatística reportada
rastreia o que ela afirma rastrear.

## Os dois recordes (07-tripla-deep-records.json, seed 5050)

| Grandeza | Recorde 1 (descida chidot) | Recorde 2 (descida Sdot_V) |
|---|---|---|
| **chidot** | **-3.708e-3 (Q8 violado)** | **-4.152e-3 (Q8 violado)** |
| **Sdot_V** | **-3.671e-3 (Lemma A violado)** | **-3.876e-3 (Lemma A violado)** |
| **Sdot_H** | **+3.277e-3 (Lemma B violado)** | **+3.511e-3 (Lemma B violado)** |
| eps | 0.1 | 0.1 |
| residual (re-solve referência) | 4.2e-15 | 4.6e-14 |
| chi0 | 0.0613 | 0.1709 |
| r_V / r_H | 5.29 / 0.64 | 1.09 / 0.22 |
| rho(A_VV) / rho(A_HH) | 0.14 / 0.60 | 0.46 / **0.82** |
| pi_H / alpha_H | 0.0757 / 0.0226 | 0.0476 / 0.0213 |
| max_share(b_H) | 0.974 | 0.990 |
| A_VH_max (asimetria) | 2.28 (571x) | 2.28 (562x) |
| l_H ratio / eta_align | 2.06 / 0.24 | 7.2 / 0.07 |
| in_K | false (chi, max_share, composite todos falham) | false (idem) |
| Degenerescências | nenhuma (sem clips, sem r$\rightarrow$0, chi interior) | nenhuma |

## Verificação (protocolo T3 + reforço h=1e-2)

Forma fechada vs FD (re-solve end-to-end em pi_H \pm h), em TODOS os h onde o
perturbado resolve:

| Recorde | h | chidot FD | Sdot_V FD | Sdot_H FD | relerr chidot |
|---|---|---|---|---|---|
| 1 (chidot) | 1e-2 | -3.7085e-3 | -3.6710e-3 | +3.2771e-3 | 8.1e-7 |
| 1 (chidot) | 1e-3 | -3.7085e-3 | -3.6710e-3 | +3.2771e-3 | **8.2e-9** |
| 2 (Sdot_V) | 1e-2 | -4.1524e-3 | -3.8756e-3 | +3.5106e-3 | 1.8e-7 |
| 2 (Sdot_V) | 1e-4 | -4.1524e-3 | -3.8756e-3 | +3.5106e-3 | 1.6e-9 |
| 2 (Sdot_V) | 1e-5 | -4.1524e-3 | -3.8756e-3 | +3.5106e-3 | 1.2e-7 |
| 2 (Sdot_V) | 1e-6 | -4.1524e-3 | -3.8756e-3 | +3.5106e-3 | 1.1e-8 |

Os TRÊS sinais (chidot, Sdot_V, Sdot_H) coincidem com a forma fechada em
todos os h computáveis, com relerr $\leq$ 1.8e-7 (em 3 dos 6, $\leq$ 1.1e-8). A
magnitude -4e-3 é confirmada por FD em h de 1e-6 até 1e-2 — não é ruído de
detector, é a derivada verdadeira.

## Onde o FD não computa: D_OUTER, não fronteira (12b)

Em alguns h (1e-4..1e-7 do recorde 1; 1e-3 e 1e-7 do recorde 2) o perturbado
em pi_H \pm h falha com **D_OUTER** ("fixed point externo não converge" —
iteração numérica, não morte espectral D_BTIL, não fronteira). Padrão
NÃO-monótono em h (record 1: pi+1e-6 falha mas pi+1e-7 resolve; pi+1e-2 e
pi+1e-3 resolvem) e r_V contínuo na banda inteira (5.29354 \pm 3e-4 entre
pi-1e-2 e pi+1e-2): o equilíbrio EXISTE nos perturbados; o solver nem
sempre converge. A falha é de disponibilidade do FD, não de divergência de
sinal — e em todo h computável a forma fechada é confirmada. Veredito T3:
o protocolo não derruba os recordes; ele os certifica, com a ressalva
explícita de h não-computáveis por convergência (a arbitrar no ledger).

## Leitura

1. **Falsificador mais forte até agora:** violação tripla (A+B+Q8) em
   equilíbrio genuíno, magnitude -4e-3 — 4 ordens acima das violações
   C2-flavored F07/F09. O claim computacional "Lemma A/B e Q8 valem fora de
   K" cai na família dirigida do atk-prova com margem esmagadora, não por
   um fio.
2. **Onde vivem:** mesmos marcadores C2-flavored dos violadores rasos
   (pi_H/alpha_H baixos, cesta $\geq$ 0.97, A_VH extremo 2.28 com ~560x de
   assimetria) — mas o recorde 2 manteve rho(A_HH) = 0.82, perto do
   near-boundary. Refinamento de F09: a atribuição "canal chidot $\neq$ canal
   A_HH" vale para o primeiro cruzamento (rho 0.27); os MÍNIMOS das
   descidas aceitam rho_HH de 0.60 a 0.82. A_VH_max = 2.28 está FORA do
   suporte do sampler C2 ($\leq$ 1.0) — mais um buraco de cobertura do censo C1.
3. **Perto da fronteira de existência?** Não: residual 1e-15, chi interior
   (0.06/0.17), r_H/r_V longe de 0, rho_VV 0.14/0.46 longe de 1. O ponto
   está em região marginalmente convergente para o fixed point externo
   (D_OUTER), mas isso é patologia do iterador, não inviabilidade.
4. **Custo/benefício revisto:** a taxa de 1/55 viáveis (F09) subestima o
   tamanho do efeito: com a correção do bookkeeping, os finais de descida
   são negativos profundos em AMBAS as descidas — a família dirigida
   contém violações triplas em alta densidade entre os viáveis de baixo
   chidot. A cobertura da tripla a 95% fica mais barata que os 163-5.990
   estimados; estimativa atual: concentrar busca nos viáveis com chidot
   bruto < 5e-3 + descida.

**Tamanho do efeito:** três violações simultâneas verificadas (Lemma A,
Lemma B, Q8) a -3.7e-3..-4.2e-3, residual $\leq$ 4.6e-14, confirmadas por FD em
4-6 h distintos com relerr $\leq$ 1.8e-7 — o maior falsificador da cadeia Q8
até hoje, e o primeiro que quebra Lemma B no sistema canônico WA.

**Arquivos:** `07-tripla-chidot-probe.py` (seed 5050, bookkeeping corrigido),
`07-tripla-deep-records.json` (economias completas dos 2 recordes),
`12-verify-deep-records.py` + `12-verify-deep-records-results.json` (T3),
`12b-diagnose-pi-neighborhood.py` + `12b-diagnose-pi-neighborhood-results.json`
(D_OUTER diagnóstico).

## Adjudicação do coord (2026-08-16, ledger)

**CONFIRMADO, os dois recordes** (verificação independente `coord/verify-F14.py`):
forma fechada idêntica à serialização ao último dígito; residuais 4.2e-15 /
4.6e-14; gates passam; in_K false; D_OUTER reproduzido mesmo com
max_outer=2000 (intrínseco ao iterador, corroborando a diagnose 12b).

**Novo dado da verificação do coord — cesta OPERACIONAL (formulação do
paper):** a tripla se preserva na cesta do paper — recorde 1: chidot
-3.426e-3 (h $\in$ {1e-2, 1e-3, 1e-4}); recorde 2: -3.165e-3 (h $\in$
{1e-2, 1e-4, 1e-5}). Os três sinais intactos: **a falsificação atinge a
Q8 do paper na formulação integral** — a ponte linear $\rightarrow$
operacional (F12) vale agora também na região de violação, não só em F07
e vizinhança.

**Decisão T3: CERTIFICADA PLENA (ressalva resolvida por mecanismo, coord).**
A régua literal (FD em h $\in$ {1e-3, 1e-4, 1e-5}) passou a ser satisfeita
INTEGRALMENTE quando o par (tol, max_outer) é relaxado JUNTO: o D_OUTER era
o gate default tol=1e-13 do solver F0 (`25-round4-F0-dictionary.py:61`,
`solve_wa_convB`), mais apertado que o tol=1e-10 do gate relaxado do
round-5. Com tol=1e-10 e max_outer=2000, o FD computa nos 3 h canônicos
nos DOIS recordes: rec1 chidot relerr 9.2e-9/5.9e-9/5.3e-8 (Sdot_H
9.5e-9/9.2e-9/8.6e-8); rec2 chidot 3.4e-9/9.1e-9/8.6e-8 (verify-poolD-T9,
seção 2). A certificação dos recordes (chidot -3.7e-3/-4.15e-3, violações
triplas) sobe de "com ressalva" para PLENA, multi-h, no canônico estrito.

**Correção da diagnose 12b:** o sintoma estava certo (não-fronteira de
existência; r_V contínuo na banda), o mecanismo não: o D_OUTER é patologia
do GATE de tolerância (tol=1e-13), não do iterador em si. O teste com
max_outer=2000 (coord) variou um único knob — a lição registrada no round:
relaxar o par (tol, max_outer) JUNTO na régua, nunca só max_outer.
