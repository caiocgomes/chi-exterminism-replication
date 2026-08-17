# Round 4, F0 — Pinagem de convenções e dicionário efetivo

Data: 2026-06-10. Fase F0 (bloqueante) do plano de ataque à prova de Q8 vetorial operacional em $\varepsilon \in [0.1, 0.2]$.

## 1. Decisão: o sistema canônico do teorema

O round 4 ataca o sistema **wage-advanced, Convention B**, com cesta operacional:

- **F1**: $p_V(I - (1+r_V)A_{VV}) = \eta\,\tilde l_V + \varepsilon\, p_H \tilde A_{HV}$ — sem fator $(1+r_V)$ no RHS (a forma com o fator é o artefato histórico $-2.31$, reproduzido pelo gate de regressão).
- **F2 (WAGE-ADVANCED)**: $p_H = (1+r_H)(p_H A_{HH} + p_V A_{VH} + w\, l_H)$, isto é, $p_H(I-(1+r_H)A_{HH}) = (1+r_H)(p_V A_{VH} + w\,l_H)$.
- **F3**: $w = p_H b_H = 1$ (numéraire), com cesta operacional $b_H = b^{\min} + \pi_H \alpha_H (\Sigma_H/L_H)\,\eta_{\text{compose}}$.
- **F4**: $e^\top p_V = 1$.
- **F5 (Convention B, $L_H$ exógeno)**: $q_H = (I-A_{HH})^{-1}[\varepsilon \tilde A_{HV} q_V + b_H L_H]$.
- **F6**: $q_V = (I-A_{VV})^{-1} A_{VH} q_H$.
- Contabilidade: $\Sigma_V = p_V A_{VH} q_H - \eta\,\tilde l_V q_V - \varepsilon\, p_H \tilde A_{HV} q_V$ (líquido); $\Sigma_H = \frac{r_H}{1+r_H} p_H q_H$.

**Justificativa** (adjudicada já em `symbolic-validation/report.md`, seção "F2 wage-advanced split", e confirmada aqui): (i) def:hybrid-equilibrium do part1 — a definição load-bearing do paper — é wage-advanced; (ii) thm:decomposition (Teorema 1) usa a identidade dual $\Sigma_H = \frac{r_H}{1+r_H}p_H q_H$, que vale **somente** sob wage-advanced; (iii) o fechamento $\varepsilon = 0$ (thm:lambdaH-eps0, identidades C/D e $\delta\sigma$) — a maquinaria que o round 4 transfere — foi provado sob wage-advanced; (iv) Convention B é declarada primária em §sec:eps-framing do part2 (o canal $(S_H)$ só opera nela).

## 2. Achado F0: mistura de convenções nos solvers da certificação

Ambos os solvers da certificação adversarial implementam **F2 não-wage-advanced** com contabilidade $\Sigma_H$ **wage-advanced**:

- `adversarial-search/adversarial_search.py` (Convention A, base das ~18.000 avaliações CMA-ES): `solve_H_prices` resolve $p_H(I-(1+r_H)A_{HH}) = p_V A_{VH} + l_H$ (sem $(1+r_H)$ no RHS), mas `solve_full` computa $\Sigma_H = \frac{r_H}{1+r_H}p_H q_H$ (linhas 286, 315).
- `adversarial-search/adversarial_search_canonical.py` (Convention B): residual F2 idem (linha 146), $\Sigma_H$ dual idem (linha 136).

Sob F2 não-wage-advanced, o surplus direto de H é $\Sigma_H^{\text{direto}} = r_H\, p_H A_{HH} q_H \neq \frac{r_H}{1+r_H}p_H q_H$; a discrepância é $\frac{r_H}{1+r_H}(p_V A_{VH} + w l_H)q_H$, ordem da folha salarial — **não desprezível**. A certificação CMA-ES certificou portanto um objeto híbrido de convenção. Consequências:

1. **Para o round 4**: o teorema alvo é o sistema WA; a validação numérica usa o solver de referência WA deste F0 (`25-round4-F0-dictionary.py`).
2. **Para o paper (a tratar em F6)**: (a) eq:F2-eps/eq:F2-eta do part2 estão renderizadas não-WA, divergindo do part1 — erratum editorial já flagrado pelo report; (b) a evidência consolidada (tab:consolidated-evidence) precisa de nota sobre a convenção do solver, e idealmente re-execução WA-consistente (programada no censo F2 do round 4); (c) a forma fechada de $\dot p_H$ em prop:lemma-b-prelim vale só na convenção não-WA (achado prévio do report, ainda não corrigido no .tex).

## 3. O dicionário efetivo (a validar numericamente)

Em $\eta = 0$, $\varepsilon > 0$ fixo, no equilíbrio WA Convention B, com $R_V = (I-(1+r_V)A_{VV})^{-1}$, $W_V = (I-A_{VV})^{-1}$:

$$\hat B = A_{HH} + \varepsilon \tilde A_{HV} R_V A_{VH}, \qquad \tilde B = A_{HH} + \varepsilon \tilde A_{HV} W_V A_{VH}, \qquad W = \hat B - \tilde B$$

- **D1** (preço V em forma fechada): $p_V = \varepsilon\, p_H \tilde A_{HV} R_V$.
- **D2** (Sraffa efetivo de preços): $p_H(I - (1+r_H)\hat B) = (1+r_H)\, w\, l_H$.
- **D3** (Leontief efetivo de quantidades): $(I - \tilde B)\, q_H = b_H L_H$.
- **D4** (wedge): $W = \varepsilon\, r_V\, \tilde A_{HV} R_V A_{VV} W_V A_{VH} \geq 0$ entrywise.
- **D5** (receita bruta de V): $p_V A_{VH} q_H = p_H(\hat B - A_{HH})\,q_H$.
- **D6** (surplus líquido de V = forma bilinear do wedge): $\Sigma_V = p_H\, W\, q_H$.
- **D7** (identidade dual WA): $\Sigma_H^{\text{direto}} := p_H(I-A_{HH})q_H - p_V A_{VH}q_H - w\,l_H q_H = \frac{r_H}{1+r_H}p_H q_H$.

D6 é mais forte do que o plano original previa: o surplus **líquido** de V é exatamente a forma bilinear do wedge de monopólio. Em $\varepsilon \to 0$ o dicionário degenera ($R_V \to$ singular compensando $\varepsilon \to 0$, com $p_V \to$ autovetor de Perron) — a reorganização exata da geometria singular conhecida. Na banda $\varepsilon \in [0.1, 0.2]$ tudo é regular.

## 4. Resultado da validação

Ver `25-round4-F0-dictionary-results.json` (gerado por `25-round4-F0-dictionary.py`). Critério do gate: resíduos máximos de D1-D7 $\leq 10^{-10}$ sobre $\geq 500$ economias viáveis em $\varepsilon \in \{0.10, 0.15, 0.20\}$, $n \in \{2, 3\}$, e gate de regressão da suíte simbólica passando.
