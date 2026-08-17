# Round 4, F2 — Censo numérico decisivo: resultados e implicações

Data: 2026-06-11. Gates F0, F1, F2 todos PASS. Scripts: `25-round4-F0-dictionary.py`, `26-round4-F1-identities.py`, `27-round4-F2-census.py`, `28-round4-F2b-sharpness.py`.

## Resultados consolidados

### F0 — dicionário efetivo (gate PASS)
As 7 identidades do dicionário ($\hat B$, $\tilde B$, $W$, $\Sigma_V = p_H W q_H$, dual WA) verificam a $\leq 5.5\times10^{-13}$ sobre 1.500 equilíbrios. **Achado**: ambos os solvers da certificação anterior (Convention A e B) misturam F2 não-wage-advanced com contabilidade $\Sigma_H$ wage-advanced (ver `25-round4-F0-conventions.md`).

### F1 — identidades L1-L4 (gate PASS)
- Identidade-mestre $S_B - \tilde M = r_H S_B \hat B \tilde M + S_B W \tilde M$: simbólica (sympy) + numérica a $4.9\times10^{-15}$.
- Formas fechadas de $(\dot r_H, \dot r_V, \dot p_H, \dot p_V)$ sob cesta linear: derivadas sob a convenção canônica WA, validadas contra diferenças finitas a $\sim10^{-9}$. Forma WA-correta: $\dot p_H = \frac{\dot r_H}{1+r_H} p_H S_B + (1+r_H)\dot r_V\, (g A_{VH}) S_B$, $g = p_V A_{VV} R_V$.
- **$D_2 > 0$ em 600/600**, implicando $\dot r_V > 0$ (markup do monopólio expande sob pressão salarial) e $\dot r_H < 0$.

### F2 — censo (gate PASS)
- **Gate A0**: solução escalar ($n=1$) em forma fechada do sistema canônico completo (sympy), batendo com o solver a $4.4\times10^{-9}$; $\partial\chi/\partial\pi_H > 0$ em 60/60.
- Formas fechadas dos alvos:
  $\dot q_H = \alpha_H L_H \tilde M \nu > 0$ exato ($\tilde B$ não depende de $\pi_H$);
  $\dot\Sigma_V = \dot p_H W q_H + \varepsilon \dot r_V\, p_H \tilde A_{HV} R_V A_{VV} R_V A_{VH} q_H + \alpha_H L_H\, p_H W \tilde M \nu$ (deflação + alargamento do wedge + volume);
  $\dot\Sigma_H = \frac{\dot r_H}{(1+r_H)^2} p_H q_H + \frac{r_H}{1+r_H}(\dot p_H q_H + p_H \dot q_H)$.
  Validadas a $\sim2\times10^{-9}$.
- Multiplicador operacional rank-um exato (a $3.4\times10^{-9}$): $\left.\frac{d\chi}{d\pi}\right|^{op} = \frac{\alpha_H \Sigma_H/L_H}{1-\lambda^{(b)}} D_c\chi$ — **mesmo sinal que a cesta linear**; L7 reduz ao sinal de Lemma B.
- Censo (3.000 economias, $n \in \{2,3\}$, banda completa): 1.264 equilíbrios, **zero violações de Lemma A, Lemma B, Q8 — dentro E fora de K**.
- Margem em K: $|\text{deflação}|/(\text{alargamento}+\text{volume}) \in [0.12, 0.49]$ — o termo negativo nunca chega à metade dos positivos.

### F2b — sonda de sharpness (conclusiva)
30.000 amostras adversariais nos corners (cesta concentrada até max_share 0.9989; $\chi_0$ até 0.006; $\rho(A_{VV})$ até 0.99 = corner Canal B; $\pi_H$ até 0.95; 3 regimes de alinhamento de $\nu$), 2.535 equilíbrios viáveis: **zero violações de Lemma A, Lemma B e Q8**. Refinamento local descendo sobre $\dot\chi$ estaciona em $+1.1\times10^{-6} > 0$.

## Dois achados estruturais maiores

**1. A violação conhecida é artefato de convenção (o terceiro).** A violação degenerada $\partial\chi/\partial\pi_H = -4.5\times10^{-5}$ (max_share 0.99, $\chi_0$ 0.01, $\varepsilon$ 0.193) reportada pela busca CMA-ES e citada no paper como "degenerate violation outside K" **não se reproduz no sistema canônico wage-advanced**: o corner inteiro foi varrido com 30k amostras direcionadas + refinamento e não existe violação. Mecanismo: o solver da certificação usa F2 não-WA com $\Sigma_H$ WA (objeto híbrido); junto com Convention A ($q_H$ livre no encoder, permitindo desalinhamento arbitrário $q_H$ vs $b_H$), produz a violação. No sistema canônico (WA + Convention B), $q_H = \tilde M b_H L_H$ é derivado da cesta: o desalinhamento bilinear que era a obstrução documentada (rem:lemma-b-linear, "bilinear forms weighted by $q_H$ versus $b_H$") é estruturalmente limitado pela positividade de $\tilde M$. Série de artefatos de convenção do projeto: $-2.31$ (F1), $+2.67$ ($q = Mb$ sem $L_H$), $-4.5\times10^{-5}$ (F2 não-WA + Convention A).

**2. Q8 parece valer SEM as cláusulas de K no sistema canônico (na banda).** Nem o censo amplo nem a sonda adversarial encontraram violação alguma — dentro ou fora de K. Hipótese de trabalho para F3/F4: no sistema canônico, Lemma A e Lemma B valem sob hipóteses muito mais fracas que $K_{\text{composite}}$ (possivelmente apenas viabilidade + $D_2 > 0$, com $D_2 > 0$ derivável de estrutura). As cláusulas de K seriam herança do objeto de convenção mista, não necessidade do sistema canônico. Se F3/F4 confirmarem isso analiticamente, o teorema final é mais forte e mais simples do que o planejado.

## Implicações para o paper (a tratar em F6)
1. eq:F2-eps/eq:F2-eta do part2: renderização não-WA divergente do part1 — erratum.
2. A "degenerate violation outside K" (§sec:adversarial-corrected, tab:consolidated-evidence) precisa ser re-rotulada como artefato de convenção, com a série dos três artefatos documentada.
3. A certificação CMA-ES de 18k avaliações certificou o objeto híbrido; re-execução WA-consistente recomendada (os sinais devem sobreviver — o sistema canônico é mais limpo — mas o registro precisa ser refeito).
4. prop:lemma-b-prelim: forma fechada de $\dot p_H$ incorreta sob WA (achado prévio do report, confirmado e corrigido aqui: fator $\frac{\dot r_H}{1+r_H}p_H$, não $\dot r_H p_H A_{HH}$).
