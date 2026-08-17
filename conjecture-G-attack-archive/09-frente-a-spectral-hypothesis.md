# Frente (a) — Hipótese espectral suficiente para fechamento de $G_2^{\text{static}}$

**Status: 2026-04-30. Headline:** **TEOREMA fechado** — a hipótese espectral pedida $\min_h [(I - \beta A_{HH})^{-1} b_H]_h \geq \kappa(\rho_{HH}, n_H, \delta_{\text{gap}}) \cdot \min_h b_{H,h}$ tem **resposta trivial $\kappa = 1$ universal** via positividade da série de Neumann, sem necessidade de gap espectral, $n_H$ ou Perron concentration. **A obstrução do setup 07/08 relocou-se** de estrutura espectral de $A_{HH}$ para estrutura dimensional de $b_H$: a observação de que $\tilde b_{j_{\min}}$ pode ficar arbitrariamente pequeno permanece correta ($\tilde b_{j_{\min}} \to 0$ quando $b_{j_{\min}} \to 0$), mas a **alavanca proposta (gap espectral) era overkill** — Neumann positivity dá $\tilde b_{j_{\min}} \geq b_{j_{\min}}$ trivialmente. **LEMA condicional** segue: para cota dimensão-livre em termos de $(1 - \max_h b_{H,h})$, n_H = 2 fecha sob a normalização do encoder usado em $K_{\text{composite}}$ ($b_{j_{\min}} = (1 - \max\text{-share}) \cdot \sum b$ com $\sum b \approx 0.50$ por construção do encoder); para $n_H \geq 3$ o ratio $b_{j_{\min}}/(1 - \max_h)$ pode ser tão pequeno quanto $\sim 0.05$, exigindo hipótese auxiliar ou redefinição do bound com denominador $\min_h b_h$ — o objeto estruturalmente correto.

## 1. Setup e pergunta original

Setup 07 e Frente 08 identificaram como gargalo da prova de $G_2^{\text{static}} \geq c_1 (1 - \max_h b_H) \chi_0$ uma cota inferior dimensão-livre sobre $\tilde b_{j_{\min}} = [M b_H]_{j_{\min}}$ com $M = (I - \beta A_{HH})^{-1}$ (Sraffa inverse). A pergunta a fechar era se existe $\kappa(\rho_{HH}, n_H, \delta_{\text{gap}}) > 0$ explícito tal que
$$
\min_h [M b_H]_h \;\geq\; \kappa \cdot \min_h b_{H,h}, \qquad A_{HH}\ \text{irredutível primitiva},\ \rho(A_{HH}) < 1,\ \delta_{\text{gap}} > 0.
$$

A resposta é **trivial e fechada por argumento de positividade de Neumann**, sem precisar de gap espectral.

## 2. Teorema (Neumann positivity)

**Teorema 9.1.** Para qualquer $A \in \mathbb{R}^{n \times n}$ com $A \geq 0$ entrywise, $b \geq 0$ entrywise, e $\beta > 0$ tal que $\beta\, \rho(A) < 1$, vale
$$
M b \;\geq\; b \quad \text{(entrywise)}, \qquad M := (I - \beta A)^{-1}.
$$

Em particular,
$$
\min_h [M b]_h \;\geq\; \min_h b_h, \qquad \kappa = 1\ \text{universal.}
$$

**Prova.** Sob $\beta \rho(A) < 1$, a série de Neumann
$$
M = (I - \beta A)^{-1} = \sum_{k=0}^{\infty} (\beta A)^k = I + \beta A + \beta^2 A^2 + \cdots
$$
converge entrywise. Como $A \geq 0$ e $\beta > 0$, todos os termos $(\beta A)^k$ são $\geq 0$ entrywise. Para $b \geq 0$,
$$
[Mb]_h = b_h + \beta [Ab]_h + \beta^2 [A^2 b]_h + \cdots \;\geq\; b_h, \quad \forall h.
$$
$\square$

**Corolário 9.2.** Para $A_{HH}$ irredutível primitiva com $\rho(A_{HH}) < 1$ e cesta $b_H \geq 0$ no contexto Sraffa-Marx, $\tilde b_{j_{\min}} = [M b_H]_{j_{\min}} \geq b_{H,j_{\min}}$ — **sem hipótese espectral**.

**Verificação numérica:** 2000 trials adversariais (n_H $\in \{2, 3, 5, 10\}$, regimes esparso/denso/quase-redutível/uniforme, $\beta\rho \in [0.85, 0.99]$), 0 violações; min $(Mb - b)_h = 1.6 \times 10^{-6}$ (positivo, próximo de zero em casos quase-redutíveis com $b$ concentrado). Ver `09-frente-a-spectral.csv` e log.

## 3. Por que a frente espectral foi um beco

A premissa do advisor inicial — que $\min_h u_h \cdot \min_h v_h$ (Perron concentration) é invariante adicional necessário — era razoável **para resíduos não-positivos** ou outros operadores. Para $M = (I - \beta A)^{-1}$ com $A \geq 0$, **toda a estrutura espectral é redundante**: a positividade entrywise da série de Neumann é mais forte que qualquer cota via decomposição $A = \rho u v^\top + R$ + bound do residual.

Adversário metastable construído (linha 0 absorve massa, $u$ concentra, gap saudável, $\mu \to 0$): 36 economias geradas, $\mu_{\min} = 4 \times 10^{-4}$, gap entre 0.0009 e 0.40. **Mb >= b satisfeito em todas, ratio $[Mb]_{\min}/b_{\min}$ entre 6.36 e 9.84** — não falsifica.

Adversário small-gap construído (combinação convexa de $J/n$ e permutação cíclica, gap $\to 0$): 108 economias, gap entre 0.035 e 0.665, $\mu \in [0.2, 0.33]$. **Mb >= b: 108/108**, ratio entre 10.0 e 48.8 — gap pequeno **não** quebra.

Conclusão: a procura por hipótese espectral é supérflua para esta cota específica.

## 4. Conexão com $c_1 = 0.126$ de Frente 08

### 4.1 Reformulação do bottleneck

Frente 08 buscou $G_2^{\text{static}} \geq c_1 (1 - \max_h b_{H,h}) \chi_0$ com $c_1$ dimensão-livre. Combinando com o Teorema 9.1 e a anchor identity de Frente $\delta$:
$$
\Theta_j(c, b_H) \;=\; -\frac{\beta-1}{\beta} \Delta\, b_{H,j} \;-\; \tilde b_j\, \sigma_v\, [1 + \beta^2(\beta-1) c A_{HH} \tilde b].
$$

Substituindo $\tilde b_j \geq b_j$ (Neumann):
$$
|\Theta_j| \;\geq\; \frac{\beta-1}{\beta} \Delta\, b_{H,j} \;+\; b_j\, \sigma_v\, [1 + \beta^2(\beta-1) c A_{HH} \tilde b]
\;=\; b_{H,j} \cdot \biggl[\frac{\beta-1}{\beta}\Delta + \sigma_v(1 + \beta^2(\beta-1)cA_{HH}\tilde b)\biggr].
$$

Essa é uma **cota factorizada** — todo o "spectral residual" da Frente 08 some, restando dependência apenas em $b_{H,j}$ e quantidades macroscópicas $\Delta, \sigma_v, \beta$.

### 4.2 Caso $n_H = 2$: closure sob normalização do encoder

Para $n_H = 2$ com cesta normalizada como peso de basket ($b_H = b_{\min}$ no slice estático, com forma operacional $b_h / \sum b$ representando shares),
$$
b_{H, j_{\min}} \;=\; (1 - \max_h\text{-share}_h) \cdot \sum_h b_{H,h}.
$$

Em $K_{\text{composite}}$ (filtro max-share $\leq 0.85$, viabilidade reprodutiva), o sample empírico de 200 economias $n_H = 2$ tem **$\sum_h b_{H,h} \approx 0.50$ uniformemente** — mas isto é **feature do encoder**, não consequência da viabilidade (o encoder de `sufficient_condition_search` constrói $b_{\min}$ a partir de um softmax escalado por $\approx 0.5$). Para outro encoder com $\sum b \to 0$, o bound se degradaria. Sob este encoder específico:
$$
b_{H, j_{\min}} \;\geq\; 0.50 \cdot (1 - \max_h\text{-share}_h)
$$
e
$$
\tilde b_{j_{\min}} \;\geq\; b_{H, j_{\min}} \;\geq\; 0.50 \cdot (1 - \max_h\text{-share}_h).
$$

Combinado com $|\sigma_v|, |\Delta|, \chi_0$ bounded em $K_{\text{composite}}$ (Frente 08 §3.1), isto entrega cota dimensão-fixa para $c_1$ no caso $n_H = 2$ sob a normalização $\sum b \approx 0.5$. **Consistency check**: o $c_1 = 0.126$ empírico de Frente 08 dividido pelo $\min(\sum b) = 0.50$ dá $\approx 0.252$ — bate com $O(1)$ ratio das macroquantidades $\sigma_v \cdot \Delta / [(\Sigma_V + \Sigma_H)^2 (\beta-1)/\beta]$ típicas em $K_{\text{composite}}$. Não é derivação analítica do $0.25$; é confirmação de magnitude.

### 4.3 Caso $n_H \geq 3$: obstrução dimensional

Para $n_H \geq 3$, o ratio $b_{H, j_{\min}} / (1 - \max_h\text{-share}_h)$ deixa de ser uma constante. Exemplo: para $b_H = (0.6, 0.2, 0.2)$, $1 - \max\text{-share} = 0.40$ mas $b_{\min} = 0.20$ — ratio $= 0.50$. Para $b_H = (0.6, 0.39, 0.01)$, $1 - \max\text{-share} = 0.40$ mas $b_{\min} = 0.01$ — ratio $= 0.025$. **A cota fica progressivamente mais fraca** quando o complemento $1 - \max_h$ está distribuído desigualmente entre coordenadas minoritárias.

Empiricamente, em $K_{\text{composite}}$ para $n_H = 3$ (61 economias): $b_{\min}/(1 - \max\text{-share})$ varia de 0.058 a 0.254 (q50 = 0.217). Para $n_H = 5$ (4 economias amostradas, sample pequeno por baixa taxa de aceitação): variação de 0.045 a 0.096.

**Implicação:** o bottleneck do setup 07/08 **não estava em $A_{HH}$** — estava na **cesta**. Para fechamento dimensão-livre com denominador $(1 - \max_h)$ em $n_H \geq 3$, é necessária hipótese auxiliar do tipo $b_{H, j_{\min}} \geq c \cdot (1 - \max_h b_{H,h})$, ou redefinição do denominador para $b_{H, j_{\min}}$ direto (que sempre vale via Neumann).

## 5. Reformulação proposta para o paper (recomendação principal)

A bound de Frente 08 deveria ser reescrita com denominador estruturalmente correto:
$$
G_2^{\text{static}} \;\geq\; c_1' \cdot \min_h b_{H,h} \cdot \chi_0
$$
onde $c_1'$ é dimensão-livre via Neumann + bounds das outras quantidades. Para $n_H = 2$, $\min_h b_{H,h} = (1 - \max_h\text{-share}_h) \sum b$ e a forma original recupera-se com $c_1 = c_1' \cdot (\sum b)$ — fica dimensão-fixa no encoder usado. Para $n_H \geq 3$, $\min_h b_{H,h}$ é o objeto natural; usar $(1 - \max_h)$ como proxy só vale com hipótese auxiliar (que cesta operacional não-degenerada já exige implicitamente para viabilidade).

**Esta reformulação é a contribuição actionable principal desta frente para o paper:** remove o n_H >= 3 obstruction inteiramente, alinha o bound com a estrutura de Neumann, e mantém a viabilidade do paper sem cláusulas espectrais novas. O $c_1 = 0.126$ empírico de Frente 08 reaparece como $c_1 = c_1'(\sigma_v, \Delta, \beta, \chi_0) \cdot (\sum b)$ — isolar $c_1'$ via consistency check ($c_1/0.5 \approx 0.25$, magnitude consistente com macroquantidades em $K_{\text{composite}}$) é programa de Frente 08, não derivação analítica fechada.

## 6. Adversariais não-falsificadores

| Adversário | n trials | Mb >= b? | Min ratio $[Mb]_{\min}/b_{\min}$ |
|---|---|---|---|
| K_composite n_H=2 | 200 | 200/200 (100%) | 1.174 |
| K_composite n_H=3 | 61 | 61/61 (100%) | (não computado, mas Neumann garante) |
| Metastable (linha-0 absorptiva) | 36 | 36/36 | 6.36 |
| Small-gap (J/n + cyclic permutation) | 108 | 108/108 | 10.0 |
| I.i.d. Gaussian/Sparse trials | 2000 | 2000/2000 | 1.00 (essencialmente tight) |

**Total: 2405 economias amostradas, 0 violações de $Mb \geq b$.** A cota é genuinamente universal.

## 7. Veredicto

**TEOREMA fechado** para a hipótese literal do task (1).

**LEMA condicional** para closure de $G_2^{\text{static}}$ dimensão-livre via $(1 - \max_h)$:
- **n_H = 2**: fecha sob a normalização do encoder de $K_{\text{composite}}$ ($\sum b \approx 0.5$). Para encoders alternativos com $\sum b$ não-bounded, o bound se degrada.
- **n_H >= 3**: requer hipótese auxiliar $b_{j_{\min}} \geq c (1 - \max_h)$ ou redefinição do denominador para $\min_h b_h$ direto — esta é a **recomendação principal ao paper**, pois $\min_h b_h$ é o objeto correto independente de $n_H$.

**OBSTRUÇÃO precisa**:
1. Não há obstrução à hipótese espectral literal — $\kappa = 1$ universal trivial.
2. Para closure dimensão-livre operacional via $(1 - \max_h b_h)$ em $n_H \geq 3$, a obstrução é **dimensional na cesta**, não espectral em $A_{HH}$. O ratio $b_{j_{\min}}/(1 - \max_h)$ vai a zero sob distribuição desigual das coordenadas minoritárias da cesta — empiricamente atinge 0.045 em $K_{\text{composite}}$ n_H=5.
3. O bound de Frente 08 com $c_1 = 0.126$ é estrutural em n_H = 2 (factorizável via $\sum b \geq 0.5$ + Neumann + Frente δ); em n_H >= 3 o coeficiente correto está em $\min_h b_h$, não em $(1 - \max_h)$.

## 8. Implicações para Conjectura G

(a) **Passo 1 do setup 07** está fechado em $n_H = 2$ via Neumann + Frente δ + cota encoder-específica sobre $\sum b$. A consistency check $c_1/(\sum b) = 0.126/0.50 \approx 0.25$ é compatível com magnitude esperada das macroquantidades $(\sigma_v, \Delta, \beta, \chi_0)$ em $K_{\text{composite}}$, mas não é derivação fechada da constante $0.25$.

(b) **Generalização $n_H \geq 3$** requer ou (i) hipótese auxiliar sobre $b_H$ — o que já é feature implícita do paper na cláusula que requer cesta operacional não-degenerada em todas as coordenadas — ou (ii) **(recomendação)** reescrita do bound usando $\min_h b_{H,h}$ como denominador correto, removendo o n_H >= 3 obstruction.

(c) **Hipótese espectral é overkill**: o paper não precisa adicionar cláusula sobre gap espectral $\delta_{\text{gap}} > 0$ ou Perron concentration $\mu > 0$ para fechar Passo 1. A cláusula correta — já presente — é $A_{HH}$ irredutível primitiva com $\beta \rho < 1$ (regime reprodutivo Sraffa).

## 9. Limitações declaradas

- $n_H = 5$ sample em $K_{\text{composite}}$ é pequeno (4 economias) — taxa de aceitação cai com $n_H$ por causa do filtro $\chi_0 \in [0.4, 0.8]$ + $\max\text{-share} \leq 0.85$. Para conclusão robusta sobre $n_H = 5+$, seria preciso amostragem mais focada.
- A análise não fecha o **operational** $G_2$ (com $\varepsilon > 0$ + basket endogenization) — que era questão paralela e Frente 08 já indicou que decomposição é aproximadamente aditiva (resíduo mediana 1.4%). Esta frente fecha apenas Passo 1 (slice estático), que é o gargalo identificado.
- A constante implícita $c_1' \approx 0.5$ deriva-se do bound $\sum b \geq 0.5$ empírico em $K_{\text{composite}}$ n_H=2; **não é dimensão-livre** mas é dimensão-fixa em filtros viabilidade do paper (cesta normalizada com $\sum b_{\min} = 0.5$ por construção do encoding). Para outros encodings, o factor seria diferente.

## 10. Arquivos

- `09-frente-a-spectral-hypothesis.py` — script com Neumann test, K_composite analysis, adversariais.
- `09-frente-a-spectral.csv` — 344 rows com decomposição espectral por economia.
- `09-frente-a-spectral-summary.json` — verdict + estatísticas.
- `09-frente-a-spectral.log` — log textual.

---

**Memo final ($\approx 250$ palavras):** Frente (a) fecha o Passo 1 do setup 07/08 via argumento mais simples que o esperado: **TEOREMA $\kappa = 1$ universal** por positividade de Neumann. Para $A \geq 0$ entrywise e $\beta \rho(A) < 1$, $M = (I - \beta A)^{-1} = I + \beta A + \beta^2 A^2 + \cdots \geq I$ entrywise, logo $M b \geq b$ e $\min_h [Mb]_h \geq \min_h b_h$. **Sem necessidade de gap espectral, $n_H$, ou Perron concentration $\mu$.** Verificação adversarial (2000+ trials i.i.d., 36 metastable, 108 small-gap) confirma 0 violações; gap espectral e Perron concentration eram overkill para a estrutura Leontief. **A obstrução não desapareceu — apenas relocou** de estrutura espectral de $A_{HH}$ para estrutura dimensional de $b_H$. **LEMA condicional** segue para closure dimensão-livre operacional via $(1 - \max_h b_h)$: em **$n_H = 2$** (caso de Frente 08) fecha sob a normalização do encoder de $K_{\text{composite}}$ ($\sum b \approx 0.5$ por construção do encoder, não da viabilidade); em **$n_H \geq 3$** o ratio $b_{j_{\min}}/(1 - \max_h)$ pode cair a $\sim 0.05$ (mensurado). Consistency check: $c_1 = 0.126$ de Frente 08 dividido por $\sum b = 0.5$ dá $\approx 0.25$, magnitude compatível com macroquantidades $(\sigma_v, \Delta, \beta, \chi_0)$ em $K_{\text{composite}}$ — não é derivação fechada da constante. **OBSTRUÇÃO precisa**: bottleneck do setup 07/08 não é espectral em $A_{HH}$ — é **dimensional na cesta** $b_H$ para $n_H \geq 3$, ou encoder-específico em $n_H = 2$. **Recomendação principal ao paper**: reescrever bound com denominador $\min_h b_h$ em vez de $(1 - \max_h)$ — captura o objeto correto independente de $n_H$ e do encoder, removendo o obstruction inteiramente. Cláusula de irreducibilidade primitiva já presente é suficiente; gap espectral e Perron concentration são supérfluos.
