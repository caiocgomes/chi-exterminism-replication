# F03 — Filtros de viabilidade: não escondem fronteira de violação (com ressalva de cobertura)

**Claim auditado:** a suspeita de que os critérios de viabilidade do solver
(r > 1e-6, razões de quantidade, etc.) excluíssem a fronteira onde violações
viveriam.

**Método:** solver de referência instrumentado com causa de morte
(`lib_instrument.py`, idêntico ao original — teste diferencial: 2000
economias, 0 mismatches). Censo re-rodado (seed 2026, 3000 economias $\times$ 3 eps
= 9000 tentativas) com registro da causa de rejeição; depois, experimento de
filtros relaxados (`03-relaxed-filters.py`).

**Resultado — a distribuição de mortes é concentrada em DUAS causas, ambas
condições de existência de equilíbrio, não truncamentos de fronteira:**

| Causa | n (de 9000) | % | Significado |
|---|---|---|---|
| D_HB_LO (f(r_H=1e-9) > 0) | 6750 | 75% | p_H·b_H > 1 já em r_H \approx 0 \Rightarrow r_H* < 0: sem equilíbrio com taxa de lucro não-negativa em H |
| D_VB_LO (f(r_V=0) > 0) | 986 | 11% | p_V(0) soma > 1 \Rightarrow r_V* < 0: idem em V |
| D_CHI, D_BTIL, D_SIGMA, D_RESID, D_RHO, D_QH_NEG, D_PV_NEG, D_PH_NEG, D_OUTER | 0 | 0% | nunca disparam no prior do censo |

**Experiment de relaxamento (parte A de 03):** baixar o piso do r_H de
1e-9 para 1e-12 / 1e-14 / 1e-16 admite **0 novos equilíbrios** (6750 mortes
continuam mortas em todos os pisos). Ou seja: D_HB_LO não é uma fronteira
r_H $\rightarrow$ 0 escondendo equilíbrios degenerados; é o complemento do conjunto de
equilíbrio (r_H* < 0 não é equilíbrio). O filtro não esconde violação alguma.

**Fronteira r_V $\rightarrow$ 0^{+}:** sob o prior do censo, economias com r_V* pequeno
positivo têm densidade zero — sonda direcionada (f_V(0) \in (-0.05, 0], 100k
tentativas) não retém NENHUMA economia. A região r_V pequeno = rho(A_VV) perto
de 1 = Canal B, exatamente a região que o prior exclui (ver F02). Quem cobre
essa região é a sonda C2 (`04-c2-region-probe.py`): lá a taxa de mortalidade
por D_VB_LO é 92% — o equilíbrio deixa de existir na maior parte do Canal B —
e nos 347 viáveis restantes (rho até 0.954, pi_H $\leq$ 0.20, max_share até
0.994) **0 violações** com margens min chidot = 0.0058, min Sdot_V = 0.0036.

**Tamanho do efeito:** 87% das tentativas do censo morrem em filtros de
existência; relaxar o único piso modificável (r_H) não muda o conjunto aceito
em nada. A fronteira de violação (Sdot_V = 0) é aproximável por descida local
até ~1e-6 sem cruzar (ver F04), e por amostragem uniforme na região C2 até
~3.6e-3 sem cruzar.

**Ressalva honesta:** os filtros não escondem violações DENTRO do suporte dos
priors; mas o suporte em si exclui as regiões de falsificador histórico — a
certificação de "0 violações" vale onde o equilíbrio existe e é amostrado, não
para o espaço todo (ver F02/F06).

**Arquivos:** `lib_instrument.py`, `01-census-coverage-results.json` (death
causes), `03-relaxed-filters.py`, `03-relaxed-filters-results.json`,
`04-c2-region-probe.py`, `04-c2-region-probe-results.json`.
