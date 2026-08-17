# Round 5, atk-prova — TEOREMA: Lemma A em $n_V = 1$ (fecha T16; a "rotação $\equiv 0$" vira cancelamento exato)

Data: 2026-08-16. Alvo T16 do ledger (Lemma A sem prova; "rotação $\equiv 0$"
afirmado, não demonstrado). Verificação: `45-round5-lemmaA-identities-verify.py`
(1.142 equilíbrios). Derivada durante o ataque à rota de dominância — e o
resultado conecta Lemma A diretamente ao objeto $\Delta$ de Lemma B.

## 1. Enunciado

**Teorema (Lemma A, $n_V = 1$).** No sistema canônico (WA, Convention B, cesta
linear, $\eta = 0$, $\varepsilon \in [0.1, 0.2]$), em qualquer equilíbrio não
degenerado ($A_{VV} > 0$, acoplamento $A_{VH}, \tilde A_{HV} \neq 0$,
$\nu := \eta_c > 0$) com $D_2 > 0$:

$$Sdot_V := \frac{d\Sigma_V}{dc} \;=\; \underbrace{p_H Wdot\, q_H}_{\text{term\_wide}} + \underbrace{p_H W\, qdot_H}_{\text{term\_vol}} - \underbrace{\frac{R_V - W_V}{R_V}\,\text{term\_wide}}_{= \text{term\_defl}} \;>\; 0,$$

isto é, a deflação $\dot p_H W q_H$ é **negativa mas dominada em proporção
exata** pelo alargamento:

$$Sdot_V = \text{term\_vol} + \frac{W_V}{R_V}\,\text{term\_wide} > 0,
\qquad 0 < \frac{W_V}{R_V} = \frac{1 - (1+r_V)A_{VV}}{1 - A_{VV}} < 1,$$

com term\_wide $> 0$ (pois $\dot r_V = \alpha_H v\, \varepsilon\, \text{phm}/D_2 > 0$)
e term\_vol $> 0$ (estrito, $W \geq 0$ com apoio no acoplamento).

**Nenhuma cláusula de K.** Módulo apenas $D_2 > 0$ — o mesmo módulo de Lemma B.

## 2. Identidade geral (conexão Lemma A $\leftrightarrow \Delta$)

Durante a derivação surgiu a identidade que liga as duas frentes de F5:

$$\text{term\_defl} = \frac{\alpha_H L_H v}{D_2}\Big[\Delta - \varepsilon\,\text{phm}\,(g A_{VH} \tilde M b)\Big]
\qquad \text{(qualquer } n_V),$$

onde $\Delta$ é EXATAMENTE o objeto da redução de Lemma B (memo F3 sec. 2).
A ponte é $q_H = L_H \tilde M b$ (D3) + a decomposição de $\dot p_H$ (F1):

$$\dot p_H = \frac{\alpha_H v}{D_2}\Big[-\kappa\, p_H S_B + (1+r_H)\varepsilon\,\text{phm}\,(g A_{VH}) S_B\Big],
\qquad \kappa = \varepsilon(1+r_H)\,g A_{VH} S_B m + g\cdot e,$$

que dá, com o bracket de Gram de $\Delta$:
$$\dot p_H W q_H = \frac{\alpha_H L_H v}{D_2}\Big[\varepsilon(1+r_H)\big(\text{phm}(g A_{VH} S_B W \tilde M b) - (g A_{VH} S_B m)\,\Omega_b\big) - (g\cdot e)\,\Omega_b\Big],$$
e o bracket interno é o "exch + term\_neg" de $\Delta$. ∎

**Consequência estrutural**: Lemma A e Lemma B compartilham o objeto de perigo.
O F07 ($n_V=2$, Lemma A violado fora de K) e o $\Delta < 0$ do memo 38 são
dois sintomas do MESMO mecanismo ($\Omega_b$ inflado por $S_B$ near-boundary);
a diferença é que em $n_V=1$ a estrutura escalar cancela o termo $-(g\cdot e)\Omega_b$
do term\_defl contra o alargamento (sec. 3), e em $n_V \geq 2$ a razão
$\text{term\_defl}/\text{term\_wide}$ deixa de ser $- (R_V - W_V)/R_V$ e o
$\Delta < 0$ consegue morder.

## 3. Prova (5 passos, $n_V = 1$)

**Passo 1 — objetos escalares.** Em $n_V=1$: $A_{VV} = a \in (0,1)$,
$R_V = (1-(1+r_V)a)^{-1}$, $W_V = (1-a)^{-1}$, $W = \varepsilon(R_V - W_V)\,\tilde a\, a_H$
(rank-1: $\tilde a := \tilde A_{HV} \in \mathbb{R}^{n_H}$, $a_H := A_{VH}$ linha),
$g = p_V a R_V = \varepsilon a R_V^2 (p_H \tilde a) > 0$, $m = R_V \tilde a$,
$\text{phm} = p_H S_B m = R_V (p_H S_B \tilde a)$.

**Passo 2 — alargamento.** $Wdot = \varepsilon \dot r_V a R_V^2 \tilde a\, a_H$;
com $\dot r_V = \alpha_H v\, \varepsilon\, \text{phm}/D_2 > 0$ (F1, sob $D_2 > 0$):

$$\text{term\_wide} = p_H Wdot\, q_H = \frac{\alpha_H v}{D_2}\,
\varepsilon^2 a R_V^3 (p_H S_B \tilde a)(p_H \tilde a)(a_H q_H) > 0.$$

**Passo 3 — deflação.** $\dot p_H \tilde a = \dot r_H^{\text{ov}} (p_H S_B \tilde a) + (1+r_H)\dot r_V\, g\,(a_H S_B \tilde a)$,
$\dot r_H^{\text{ov}} = -\alpha_H v\,\kappa/D_2$. Com $\kappa = \varepsilon(1+r_H) g (a_H S_B m) + g$:

$$\text{term\_defl} = \varepsilon(R_V - W_V)(a_H q_H)(\dot p_H \tilde a)
= \frac{\alpha_H v}{D_2}\,\varepsilon(R_V - W_V)(a_H q_H)
\Big[-\kappa(p_H S_B \tilde a) + (1+r_H)\varepsilon\,\text{phm}\,g\,(a_H S_B \tilde a)\Big].$$

**Passo 4 — cancelamento exato.** $\text{phm} = R_V(p_H S_B \tilde a)$ e
$(1+r_H)\varepsilon\,\text{phm}\,g\,(a_H S_B \tilde a) = (1+r_H)\varepsilon\,g R_V(p_H S_B \tilde a)(a_H S_B \tilde a)$
cancela o termo $-\kappa(p_H S_B \tilde a)$ em sua parte $+\varepsilon(1+r_H) g R_V(a_H S_B \tilde a)(p_H S_B \tilde a)$
**exatamente** (escalares comutam — a "rotação $\equiv 0$" de F4 é este colapso).
Sobra:

$$\text{term\_defl} = -\frac{\alpha_H v\, g}{D_2}\,\varepsilon(R_V - W_V)(p_H S_B \tilde a)(a_H q_H)
= -\frac{R_V - W_V}{R_V}\cdot\text{term\_wide}.$$

**Passo 5 — cota.** $R_V > W_V > 0$ e $r_V < r_V^{\min} = 1/a - 1$ (existência
do resolvente) $\Rightarrow 0 < (R_V - W_V)/R_V = r_V a/(1-a) < 1$. Logo
$\text{term\_defl} + \text{term\_wide} = (W_V/R_V)\,\text{term\_wide} > 0$, e
com term\_vol $= \alpha_H L_H p_H W \tilde M \nu = \varepsilon\alpha_H L_H (R_V - W_V)(p_H \tilde a)(a_H \tilde M \nu) > 0$
($\nu > 0$, $a_H \tilde M \nu > 0$ por não-degeneração):

$$Sdot_V = \text{term\_vol} + \frac{W_V}{R_V}\,\text{term\_wide} > 0. \qquad\blacksquare$$

## 4. Verificação numérica (script 45)

| Check | Resultado |
|---|---|
| Identidade geral term\_defl vs $\frac{\alpha_H L_H v}{D_2}[\Delta - \varepsilon\,\text{phm}(gA_{VH}\tilde M b)]$ | acordo máx. **$4.3\times10^{-15}$** (1.142 eq: 800 $n_V=1$ + 342 $n_V=2$ dirigidos, inclui a economia $\Delta=-10.35$) |
| Identidade $n_V=1$: term\_defl $= -\frac{R_V - W_V}{R_V}\,\text{term\_wide}$ | **$2.6\times10^{-15}$** (800 eq) |
| Identidade $n_V=1$: $Sdot_V = \text{term\_vol} + \frac{W_V}{R_V}\,\text{term\_wide}$ | **$1.7\times10^{-15}$** (800 eq) |
| Lemma A ($Sdot_V > 0$) em $n_V=1$ | **0 violações** em 800 (0 também em $D_2 \leq 0$) |
| FD spot-check vs solver ($\pi_H \pm 10^{-4}$) | pior $1.76\times10^{-8}$ (342 eq) |
| Amostra | 2.905 tentativas, famílias dirigidas (A\_HH $\rho \in [0.5, 0.95]$, assimetria de acoplamento, cesta concentrada) |

## 5. Consequências

- **T16 FECHADO**: Lemma A em $n_V=1$ é teorema (modulo $D_2 > 0$ — já teorema
  para $n_H \in \{1,2\}$ e $A_{HH}=0$, memo 43/30). O "rotação $\equiv 0$"
  afirmado em F3/F4 é na verdade um cancelamento exato de dois termos de
  $\dot p_H \tilde a$ — e só existe em $n_V=1$ (escalares comutam).
- **Q8 $n_V=1$: teorema** — cadeia completa: Lemma B (memo 43: $D_2 > 0$ +
  $\Delta \geq 0$ $\Leftrightarrow (1+r_V)\rho(A_{VV}) \leq 1$) $\wedge$ Lemma A
  (este memo) $\Rightarrow \dot\chi = (Sdot_V\Sigma_H - \Sigma_V Sdot_H)/\Sigma^2 > 0$,
  com $Sdot_H < 0$ e $Sdot_V > 0$; cesta operacional via multiplicador rank-um
  de F2 (mesmo sinal, 40 checks). Módulo $D_2 > 0$ apenas em $n_H \geq 3$.
- **Rota de dominância (Target A)**: a identidade da sec. 2 reorganiza a
  margem de Lemma B em $n_V \geq 2$ de forma exata:
  $$\frac{v\Delta}{D_2} = \frac{\text{term\_defl}}{\alpha_H L_H}\cdot
  \frac{\Delta}{\Delta - \varepsilon\,\text{phm}\,(gA_{VH}\tilde M b)}
  \qquad\Longrightarrow\qquad
  \text{margem} = \tilde T + \Omega_\eta + \frac{\text{term\_defl}}{\alpha_H L_H}\cdot
  \frac{\Delta}{\Delta - \varepsilon\,\text{phm}\,(gA_{VH}\tilde M b)}.$$
  O termo de perigo de Lemma B é um múltiplo exato da deflação de Lemma A
  (fator $\Delta/(\Delta - \varepsilon\,\text{phm}(gA_{VH}\tilde M b))$; em
  $n_V=1$ o fator $\to \Delta/\Delta = 1$ quando o Gram morre — coerente com a
  sec. 3). A análise do limite de Perron fica no memo 46. O ponto novo: a
  dominância de Lemma B e a dominância de Lemma A são o mesmo problema de
  escala de $S_B$.

## 6. Arquivos

- Verificação: `45-round5-lemmaA-identities-verify.py` + `45-round5-lemmaA-identities-results.json`.
- Base: F3 memo (29) sec. 2 (redução e $\Delta$), F1 (26) closed forms, memo 38 (economia $\Delta<0$).
