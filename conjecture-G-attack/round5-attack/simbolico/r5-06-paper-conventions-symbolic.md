# r5-06 — Gate de símbolos do paper: D1-D7 com F1-F6 exatos (T12)

Data: 2026-08-16 (frente atk-simbolico, round 5). Script: `r5-06-paper-conventions-symbolic.py`; JSON: `r5-06-paper-conventions-results.json`.

## Claim verificado

As sete identidades do dicionário D1-D7 são **teoremas das convenções F1-F6 do paper** (exatamente como em `25-round4-F0-conventions.md` §1), com os **mesmos símbolos do paper**, não versões simplificadas. Em $n = 2$, coeficientes literais, identidades exatas via `sp.cancel` (sem tolerância).

**GATE: PASS** — 7/7 identidades + 5/5 fingerprints, 0 FAIL.

## Metodologia

$p_V$, $q_V$ e $q_H$ são **símbolos livres**. Cada $D_k$ é verificado pela cadeia de derivação explícita — $D_k$ expresso em termos dos $F$-resíduos (F1, F2, F5, F6), que se anulam em equilíbrio:

| Identidade | Cadeia de derivação (resíduos) | F-resíduos usados |
|---|---|---|
| D1: $p_V = \varepsilon p_H \tilde A_{HV} R_V$ | $D_1 = F_1 \cdot R_V$ | F1 |
| D2: $p_H(I-(1+r_H)\hat B) = (1+r_H) w l_H$ | $D_2 = F_2 + (1+r_H)\, D_1\, A_{VH}$ | F1+F2 |
| D3: $(I-\tilde B) q_H = b_H L_H$ | $D_3 = F_5 + \varepsilon \tilde A_{HV} W_V F_6$ | F5+F6 |
| D4: $W = \varepsilon r_V \tilde A_{HV} R_V A_{VV} W_V A_{VH}$ | $D_4 = 0$ (identidade de resolventes $R_V - W_V = r_V R_V A_{VV} W_V$, sem equilíbrio) | — |
| D5: $p_V A_{VH} q_H = p_H(\hat B - A_{HH}) q_H$ | $D_5 = D_1 \cdot A_{VH} q_H$ | D1 |
| D6: $\Sigma_V = p_H W q_H$ | $D_6 = D_1 A_{VH} q_H - \varepsilon p_H \tilde A_{HV} W_V F_6$ | D1+F6+D4 |
| D7: $p_H(I-A_{HH})q_H - p_V A_{VH} q_H - w l_H q_H = \frac{r_H}{1+r_H} p_H q_H$ | $(1+r_H) D_7 = F_2 \cdot q_H$ | F2 |

Em cada linha, a expressão $D_k - (\text{forma em resíduos})$ cancela a zero como **álgebra livre** — não foi imposto equilíbrio nenhum; "equilíbrio" é exatamente $F_1 = F_2 = F_5 = F_6 = 0$.

## Fingerprints de convenção errada (reprodução dos 3 artefatos)

| Convenção | Resíduo exato (fechado) | Efeito no dicionário |
|---|---|---|
| wrong_F1: $(1+r_V)$ no RHS de F1 (artefato $-2.31$) | $D_1 = r_V \varepsilon p_H \tilde A_{HV} R_V$; $D_2 = (1+r_H) r_V \varepsilon p_H \tilde A_{HV} R_V A_{VH}$ | D1, D2 (e por cadeia D5, D6) quebram; D3, D4, D7 intactos |
| wrong_F2: F2 sem $(1+r_H)$ (não-wage-advanced) | $D_7 = F_2' q_H + r_H[p_H A_{HH} q_H - p_H q_H/(1+r_H)]$ | D7 quebra (resíduo $r_H[p_H A_{HH} q_H - \frac{p_H q_H}{1+r_H}]$ no equilíbrio); demais intactos |
| wrong_F5: $q_H = (I-\tilde B)^{-1} b_H$ sem $L_H$ (artefato $+2.67$) | $D_3 = (1 - L_H) b_H$ | D3 quebra; D1, D2, D4, D5, D6 (η=0), D7 intactos |
| wrong_qH geral (qualquer $q_H$) | $D_6 = D_1 A_{VH} q_H - \varepsilon p_H \tilde A_{HV} W_V F_6(q_H)$ | D6 **sobrevive** (precisa só de F1+F6) |

Os fingerprints têm **suportes disjuntos** — cada artefato histórico deixa uma assinatura única no dicionário, consistente com `r5-04-credibility-gate.md` (onde os valores $-2.31$ e $+2.67$ foram reproduzidos e eliminados no sistema canônico).

## Notas

- F3 ($w = p_H b_H = 1$) e F4 ($e^T p_V = 1$) entram na verificação apenas como normalizações numéricas; as identidades valem para $w$ e escala de $p_V$ arbitrários (as cadeias acima não os usam).
- O resíduo de D7 sob F2' é a forma exata que a certificação numérica do round 4 registrava como "achado de mistura de convenções" (F0 §2) — aqui com símbolos literais.
- Consistência com `r5-01-dictionary-exactness.md`: a versão em $\eta$ generalizada (D1/D2/D5/D6 lineares em $\eta$, sem $O(\eta^2)$) já estava certificada em 144/144 + 252/252 + 300/300. Este gate fixa a versão η=0 com os símbolos do paper.

## Conclusão

O dicionário é **exato** e **derivável** das convenções canônicas: nenhuma identidade D1-D7 é hipótese nova. Os três artefatos históricos são reproduzidos como resíduos fechados de convenções erradas — suporte da tese C5 (dicionário exato) do veredito do round 5.
