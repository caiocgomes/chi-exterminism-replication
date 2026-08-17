# Frente Obstaculo 6 — Análise direcional dos 3 produtos restantes na cadeia operator-norm

**Status: 2026-04-30. Veredicto: a looseness $\sim 85\times$ entre $C_{\text{theo}}$ e $C_{\text{emp}}$ NÃO mora nos 3 produtos remanescentes da cadeia. Refinamento direcional reduz o gap mediano em apenas $\sim 5\%$ (de $70.4\times$ para $64.7\times$ em $K_{\text{composite}}$, e de $653\times$ para $497\times$ no counterex C2.0). A obstrução real é estrutural: ou o uso de $\mathcal{S}_V = \|(I-(1+r_V)A_{VV})^{-1}\|_2$ como cota agregada para o canal $\varepsilon$, ou a constante $c_1$ de Frente 08 herdada com folga material. Confirma HA1/HA4 da Critic 2.**

## 1. Setup

Round-2 da Frente (b) testou apenas um produto direcional: $\partial b_H/\partial c \cdot \nabla_b \chi$ (cos mediana $\sim 0.96$, tight). Restavam 3 produtos não testados na cadeia $C_{\text{theo}}$ (basket + canal $\varepsilon$):

$$
C_{\text{theo}} \;\propto\; \frac{\alpha_H \cdot \mathcal{S}_H \cdot \|A_{VH}\| \cdot \|\nabla_b\chi\| \cdot \|\eta\| \cdot \max_h \cdot (\text{eps\_amp}\;\text{or}\;\text{basket\_amp})}{[\text{denom}]}
$$
com
$$
\text{eps\_amp} = \varepsilon \cdot \|\tilde A_{HV}\| \cdot \mathcal{S}_V, \qquad \text{basket\_amp} = (\pi_H \alpha_H/L_H) \cdot \|\eta\| \cdot 1/(1-\rho(K_b)).
$$

Os 3 produtos não testados:

- **P1 — canal $\varepsilon$:** $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$
- **P2 — basket-mid:** $\|A_{VH}\| \cdot \|\nabla_b \chi\|$
- **P3 — basket-end:** $\|\eta\| \cdot \max_h$

Para cada produto computamos um quociente de "alinhamento efetivo":
$$
\text{ratio}_{P1} \;=\; \frac{\|\mathcal{S}_V \tilde A_{HV}\|_2}{\|\mathcal{S}_V\|_2 \cdot \|\tilde A_{HV}\|_2}, \qquad
\text{ratio}_{P2} \;=\; \frac{\|A_{VH}^{\top} \nabla_b \chi\|_2}{\|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2}, \qquad
\text{ratio}_{P3} \;\equiv\; 1.
$$

P3 é trivialmente $1$ (escalar $\times$ escalar; não há geometria a recuperar). Ele aparece no relatório apenas para completude.

## 2. Cosenos efetivos em 200 economias $K_{\text{composite}}$

Sample: 200 economias $K_{\text{composite}}$ amostradas via `sample_robust_economies`, `n_V = n_H = 2`, scenario C, base seed 20260430. 200 aceitas (0% reject solver / Hessian / empirical FD).

| Produto | $\cos$ mediana | q05 | q95 | % com $\cos \geq 0.9$ |
|---|---|---|---|---|
| **P1 matriz-matriz** $\mathcal{S}_V \cdot \tilde A_{HV}$ | **0.946** | 0.638 | 0.999 | **64.5%** |
| P1 direcional (sobre $p_H$) | 0.870 | 0.534 | 0.989 | $\sim$45% |
| **P2 matriz-vetor** $A_{VH}^{\top} \nabla_b\chi$ | **0.974** | 0.743 | 1.000 | **80.5%** |
| **P3 (trivial)** $\eta \cdot \max_h$ | 1 | 1 | 1 | 100% |

**Observações geométricas:**

1. **P1 matmat (cos 0.946)** é tight em cerca de dois terços das economias mas desce até $0.64$ no q05. A cauda inferior corresponde a economias onde a estrutura espectral de $A_{VV}$ e a estrutura de $\tilde A_{HV}$ apontam para subespaços parcialmente ortogonais. O contraste com a versão "direcional sobre $p_H$" ($\cos$ mediana 0.87, q05 0.53) confirma que projetar mais (i.e., conjugar mais slacks) só piora a tightness. A composição matriz-matriz é a primitiva relevante para o bound LEMA.

2. **P2 matvec (cos 0.974)** é o mais tight dos três produtos não-triviais. Faz sentido geometricamente: $\nabla_b \chi$ é a derivada da função-objetivo via canal estrutural-Sraffa, e $A_{VH}$ é o operador adjacente. Em equilíbrio, esses dois apontam essencialmente na mesma direção — slack desprezível.

3. **No counterex C2.0**, os cosenos são consistentes mas mais baixos: P1 matmat $= 0.761$, P2 matvec $= 0.913$. P1 está abaixo do limiar 0.9 (refinamento conservador não aplica). Isto é coerente com a hipótese de que counterex está fora-de-$K_{\text{composite}}$ por violação de H2 ($(1+r_V)\rho(A_{VV}) = 0.97$): nesse regime a estrutura espectral de $\mathcal{S}_V$ se descola de $\tilde A_{HV}$.

## 3. Refinamento do bound

Construímos duas versões refinadas além do `C_theo_orig` (round-1):

- **`C_theo_refined_consv`** (conservador): substitui $\|A\| \cdot \|B\|$ por $\|AB\|$ apenas quando o coseno mediano observado naquela economia está $\geq 0.9$. Caso contrário mantém o produto de normas. Este é o bound rigoroso compatível com LEMA.
- **`C_theo_refined_observed`** (informativo): sempre aplica o coseno empírico, mesmo quando $< 0.9$. Não é um bound matemático válido — é um diagnóstico do "teto" de quanta tightness o refinamento direcional poderia entregar se observássemos universalmente o que vimos no sample.

| Estatística | $C_{\text{theo, orig}}$ | $C_{\text{theo, consv}}$ | $C_{\text{theo, observed}}$ | $C_{\text{emp}}$ |
|---|---|---|---|---|
| mediana | 24.0 | 23.4 | 22.4 | 0.42 |
| q05 | 8.84 | 8.74 | 8.29 | 0.065 |
| q95 | 186.8 | 186.8 | 130.5 | 1.72 |

| Gap factor $C_{\text{theo}}/C_{\text{emp}}$ | mediana | q95 |
|---|---|---|
| original | **70.4$\times$** | 524$\times$ |
| consv refined | 68.3$\times$ | 512$\times$ |
| observed refined | **64.7$\times$** | 487$\times$ |
| **redução de gap (mediana, consv)** | **$1.004\times$** | $1.09\times$ |
| **redução de gap (mediana, observed)** | **$1.055\times$** | $1.54\times$ |

**Achado central:** o refinamento direcional reduz o gap mediano em **menos de 6%** mesmo na versão otimista (`observed`); na versão rigorosa (`consv`), virtualmente $0\%$ (1.004$\times$). A looseness $\sim 85\times$ não está nesses 3 produtos.

## 4. Onde mora a looseness — diagnóstico

Análise por canal das 200 economias:
- **Canal $\varepsilon$ domina $C_{\text{theo}}$ em 91% das economias amostradas.** Apenas em $\sim 6\%$ das economias o canal basket é maior que o canal $\varepsilon$.
- $C_{\text{theo}}^{\varepsilon}$ é proporcional a $\varepsilon \cdot \|\tilde A_{HV}\| \cdot \mathcal{S}_V \cdot \mathcal{S}_H \cdot \|A_{VH}\|$, dividido pelo denominador $c_1 (1-\max_h)\chi_0 \max_h \mathrm{align}$.

Como P1 (matmat) é tight com mediana 0.95 e P2 (matvec) com mediana 0.97, o produto $\|\tilde A_{HV}\| \cdot \mathcal{S}_V \cdot \|A_{VH}\| \cdot \|\nabla_b \chi\|$ está perto de $\|\mathcal{S}_V \tilde A_{HV}\| \cdot \|A_{VH}^{\top} \nabla_b \chi\| \cdot \|\nabla_b \chi\|^{-1} \cdot \|\nabla_b \chi\|$. A looseness não está nessa cadeia.

**Hipóteses sobre onde está:**

1. **Constante $c_1$ herdada de Frente 08 com folga material.** Round-1 fixa $c_1 = 0.126$ (cota inferior empírica do gap copositivity). Mas a inegualdade copositivity é matricial-pontual (vale para todo $q$ no simplex), enquanto $C_{\text{emp}}$ é avaliado no equilíbrio específico onde $\nabla_b \chi$ aponta numa direção particular. Razão: $c_1$ entra como denominador, então um $c_1$ subestimado infla $C_{\text{theo}}$ por fator $\sim 1/c_1 \approx 8\times$. Plausível.

2. **$\mathcal{S}_V$ é cota agregada que excede o que efetivamente entra no canal $\varepsilon$.** O bound usa $\|\mathcal{S}_V\|_2$, mas $\mathcal{S}_V$ atua sobre uma direção específica (rhs perturbativo $p_H \tilde A_{HV}$). A pairing direcional $p_H \tilde A_{HV}$ tem coseno mediana 0.87 com a direção máxima de $\mathcal{S}_V$ — não tight ($\sim 13\%$ de slack na norma). Isso entrega outro fator $\sim 1/0.87 \approx 1.15\times$. Pequeno.

3. **`align_baseline` em denominador é dependente de $b_{\min}$ não-estacionária.** O denominador usa $\mathrm{align}(b_{\min}, A_{VH}) \approx 0.4$-$0.5$ típico. Se o equilíbrio efetivo desloca $b_H$ para uma direção mais alinhada com $A_{VH}$, o denominador real seria maior, derrubando $C_{\text{emp}}$. Não testado nessa rodada.

4. **Cancelamentos do tipo soma-de-canais.** $C_{\text{emp}}$ é avaliado por uma derivada total (todos os canais ativos), enquanto $C_{\text{theo}}$ é a soma de máximos por canal. Quando os canais $\varepsilon$ e basket têm sinais opostos, há cancelamento numérico que o bound não captura.

A combinação de (1) + (4) explica plausivelmente a maior parte do gap $\sim 70\times$. Refinamento direcional dos 3 produtos não tem como mover essa agulha.

## 5. Counterex C2.0 — diagnóstico fino

| Quantidade | Valor |
|---|---|
| $C_{\text{target}}$ | 2.0 |
| $\cos$ P1 matmat | 0.761 |
| $\cos$ P1 direcional ($p_H$) | 0.725 |
| $\cos$ P2 matvec | 0.913 |
| $C_{\text{theo, orig}}$ | 1307 |
| $C_{\text{theo, refined consv}}$ | 1307 (P1 abaixo de 0.9, não aplica) |
| $C_{\text{theo, refined observed}}$ | 994.7 |
| **gap original** | $653\times$ |
| **gap consv** | $653\times$ (sem mudança) |
| **gap observed** | $497\times$ ($1.31\times$ de redução) |

No counterex, o refinamento conservador não aplica a P1 (cos abaixo de 0.9), então o bound permanece 1307. Mesmo o refinamento "observed" só recupera 24% do gap. A obstrução é **estrutural**: $\mathcal{S}_V = 30.75$ porque $(1+r_V)\rho(A_{VV}) = 0.97$ está perto da fronteira de viabilidade Sraffa-V; nenhum coseno direcional resolve isso. Confirma o framing de Frente (b) round-2: counterex viola H2 e o bound LEMA é meta-condicional em H2.

## 6. Implicações para HA1-HA4 (Critic 2)

A Critic 2 identificou quatro hipóteses para a obstrução:
- **HA1**: bound estrutural-loose (operator-norm é teto inerente)
- HA2: canal viaja por região distinta de $K_{\text{composite}}$
- HA3: $r_V$ ao longo de walks tem comportamento patológico
- **HA4**: $c_1$ da Frente 08 é frouxa

Esta análise discrimina parcialmente:

- **Refuta HA2 sobre os 3 produtos restantes**: dentro de $K_{\text{composite}}$, P1 e P2 são tight em mediana. Não há slack direcional substancial nesses produtos. A obstrução não viaja por geometria desfavorável desses produtos.
- **Suporta HA1 sobre o produto $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$ no regime de fronteira**: no counterex (fora-K), cos P1 cai para 0.76 — operator-norm é estruturalmente loose perto de $(1+r_V)\rho(A_{VV}) \to 1$.
- **Suporta indiretamente HA4**: como nenhum dos 5 produtos da cadeia explica o gap $\sim 70\times$ em mediana, a folga material tem que estar fora da cadeia. $c_1$ é a candidata principal por entrar como inverso e por ser a única constante não-direcional do bound.

**Recomendação:** descartar tentativas de apertar o bound via refinamento direcional. O programa correto é (a) calibrar $c_1$ no equilíbrio efetivo (não no worst-case copositivity); (b) registrar P3 como trivialmente tight; (c) reportar $\cos$ medianas de P1 e P2 como evidência empírica de que esses produtos contribuem $< 10\%$ para a folga.

## 7. Limitações declaradas

- **Sample fixo $n_V = n_H = 2$.** Direcionalidade em dimensão maior pode revelar produtos com cosenos mais loose (mais subespaços para se descolar). Não testado.
- **`grad_b_chi` numérica via FD em $b_{\min}$ com $\pi_H = 0$.** Isola o efeito geométrico-Sraffa do efeito basket-feedback. A razão para essa escolha é capturar exatamente o que o bound LEMA trata como "geometria".
- **Refinamento de P2 entra como fator multiplicativo no canal basket.** Ele afeta $C_{\text{theo}}$ pouco em $K_{\text{composite}}$ porque o canal $\varepsilon$ domina (91% das economias). Em economias basket-dominated, o ganho seria $\sim 3\%$. Continua imaterial.
- **A versão "observed" não é um bound rigoroso** — é um upper estimate da tightness máxima recuperável por direcionalidade. Reduz o gap mediano em apenas $1.06\times$. Esse é o teto.

## 8. Arquivos

- `22-obs6-directional-norms.py` — script principal (helper functions + driver).
- `22-obs6-directional-norms.csv` — 200 linhas, todas as quantidades por economia.
- `22-obs6-directional-norms-summary.json` — agregação JSON.
- `22-obs6-directional-norms.log` — log textual do run completo.

---

## Memo final ($\sim 250$ palavras)

**Veredicto: refinamento direcional dos 3 produtos restantes da cadeia operator-norm reduz o gap mediano $C_{\text{theo}}/C_{\text{emp}}$ de $70.4\times$ para apenas $64.7\times$ — $1.06\times$ na versão otimista; virtualmente nada ($1.004\times$) na versão rigorosa LEMA.**

P1 (matriz-matriz $\mathcal{S}_V \cdot \tilde A_{HV}$) tem coseno mediana 0.946 com q05 0.64; tight em 64.5% das economias $K_{\text{composite}}$. P2 (matriz-vetor $A_{VH}^{\top} \nabla_b \chi$) tem coseno mediana 0.974, tight em 80.5%. P3 ($\eta \cdot \max_h$) é escalar-escalar, trivialmente $1$. **Os 3 produtos juntos contribuem menos de $10\%$ da looseness $\sim 85\times$ herdada de Frente 08.**

No counterex C2.0 (fora-K, viola H2), P1 cai para 0.76 — abaixo do limiar conservador 0.9. Refinamento conservador deixa o bound em 1307 (gap $653\times$); refinamento observed o reduz para 995 (gap $497\times$). Mesmo na versão otimista, $24\%$ de redução é insuficiente para fechar o gap estrutural. Counterex permanece governado por $\mathcal{S}_V = 30.75$, fenômeno fora da geometria direcional.

**Implicação para HA1-HA4 da Critic 2:** refuta HA2 nos 3 produtos não-testados (não há slack geométrico nesses produtos em $K_{\text{composite}}$); suporta HA1 no regime de fronteira ($\cos$ P1 cai para 0.76 quando H2 viola); suporta HA4 indiretamente — como nenhum produto da cadeia explica o gap mediano, a folga reside fora da cadeia: candidata principal é a constante $c_1 \approx 0.126$ herdada da Frente 08, que entra como inverso no denominador e foi calibrada em worst-case copositivity, não no equilíbrio efetivo.

**Recomendação ao paper:** descartar a estratégia de apertar o bound via direcionalidade dos 5 produtos da cadeia. Reportar Obs 6 como prova negativa: operator-norm é estruturalmente loose por motivo distinto do alinhamento direcional. Investir o esforço em (a) recalibrar $c_1$ no equilíbrio, ou (b) aceitar o framework refatorado de Critic H4 ($G_{\text{refined}}^{(2),\text{new}}$ com termo $\varepsilon \mathcal{S}_V$ separado) como direção definitiva.
