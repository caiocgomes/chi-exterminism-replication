# F06 — Sonda direcionada da região do falsificador C2: 0 violações, margens ~10x mais finas

**Claim auditado:** a conjunção das afirmações do round 4 ("0 violações" no
censo + "0 violações" na sonda de corners) cobre o espaço onde o falsificador
histórico C2 vive. Cobertura conjunta do round 4: **ninguém amostrou
rho(A_VV) $\geq$ 0.79 com pi_H $\leq$ 0.2 e alpha_H $\leq$ 0.2 e A_VH $\geq$ 0.6** (ver F02).

**Método:** `04-c2-region-probe.py` — 20.000 amostras direcionadas da
vizinhança do C2 no sistema canônico WA (seed 4242, eps na banda):
- A_VV: dominante-diagonal (C2-like: d1 ~ U(0.79, 0.99)), quase-cíclica n=2
  ([[0.02, a], [b, 0.02]] com rho ~ U(0.57, 1.0)) e quase-cíclica n=3
  (t·P, P permutação cíclica de período 3) — as geometrias imprimitivas
  reais, nunca antes amostradas;
- pi_H ~ U(0.01, 0.2), alpha_H ~ U(0.01, 0.25), A_VH/Ã_HV ~ U(0.01, 1.0),
  l_H ~ U(0.05, 0.5), b_min regular OU concentrada (share até 0.999),
  eta_compose alinhado/anti/uniforme.

**Resultado:**

| Métrica | Valor |
|---|---|
| Amostras | 20.000 |
| Viáveis | 347 (1.7%) |
| **Violações Lemma A / Lemma B / Q8** | **0 / 0 / 0** |
| chidot min (viável) | 0.00577 |
| Sdot_V min (viável) | 0.00365 |
| rho(A_VV) dos viáveis | mediana 0.809, máx 0.954 |
| pi_H dos viáveis | máx 0.198 |
| max_share(b_H) dos viáveis | máx 0.994 |
| Mortes | D_VB_LO 18.160 (92%), D_HB_LO 1.075, D_BTIL 418 |

**Leitura:**
1. **A região do falsificador histórico sobrevive em 347 equilíbrios no
   sistema canônico e nenhum viola** — reforço à tese do round 4 de que a
   violação era artefato de convenção, agora na região certa.
2. **Mas as margens colapsam ~1 ordem de magnitude em relação ao censo**
   (chidot min 0.0058 vs 0.078; Sdot_V min 0.0036 vs 0.046). O "0 violações"
   do round 4 no regular não implicava margens robustas na região do C2 —
   a sonda mostra que a fronteira Sdot_V = 0 é muito mais próxima lá.
3. **92% da região Canal B é inviável por existência** (D_VB_LO: r_V* < 0 —
   o equilíbrio nem existe quando rho $\rightarrow$ 1 sob o wedge grande). O Canal B
   "puro" (rho 0.99) raramente tem equilíbrio no sistema WA; os viáveis se
   concentram em rho ~ 0.8-0.9.
4. n=3 cíclico: apenas 4 viáveis em ~5.000 tentativas — a imprimitividade
   de período 3 é quase toda inviável; os 4 viáveis não violam.

**Tamanho do efeito:** 347 equilíbrios na região histórica, 0 violações;
margens 14x (chidot) e 13x (Sdot_V) mais finas que no censo. Descida local
a partir dos mínimos desta região: ver `05-refine-c2.py` (F07, pendente).

**Arquivos:** `04-c2-region-probe.py`, `04-c2-region-probe-results.json`,
`05-refine-c2.py`.
