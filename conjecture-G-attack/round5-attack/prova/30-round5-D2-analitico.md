# Round 5, atk-prova — $D_2 > 0$: estrutura analítica em $n_V = 1$

Data: 2026-08-16 (preparado durante a busca dirigida `31-round5-D2-search.py`;
verificação numérica da família $A_{HH}=0$: `36-round5-AHH0-family-check.py`).
Alvo 1 da missão: viabilidade de $D_2 \leq 0$ em $n_V = 1$, $n_H \in \{1,2\}$.
Convenção F0 canônica (WA, Convention B, cesta linear, $\eta = 0$).

## 0. Redução a $D_2 = g \cdot \tilde D_2$

Em $n_V = 1$: $g = p_V a R_V > 0$ escalar (com $a = A_{VV}$), $m = R_V \tilde A_{HV}$,
e a definição do round 4 ($D_2 = u_1 \kappa - (1+r_H) u_2 \varepsilon\, \mathrm{phm}$)
fatora:

$$D_2 = g\Big[\,u_1 + \varepsilon(1+r_H)\det\!\big(\begin{smallmatrix} p_H S_B \\ A_{VH} S_B \end{smallmatrix}\big)\,(b, m)\,\Big] =: g\,\tilde D_2,$$

onde $(b, m) := b_1 m_2 - b_2 m_1$ é a 2-forma. O sinal de $D_2$ é o sinal de $\tilde D_2$.
Dois vetores numéraire-normalizados (F4 e $w=1$):
$p_H b = 1$ e $\varepsilon p_H m = 1$ (pois $p_V = \varepsilon p_H \tilde A_{HV} R_V$ e
$p_V e = 1$). Usando as normalizações, $b_1 m_2 - b_2 m_1 = (b_1 - \varepsilon m_1)/(\varepsilon p_{H2})$,
e em $n_H = 2$:

$$\tilde D_2 = u_1 + (1+r_H)\,\det(Z)\,\det(S_B)\,\frac{x - y}{p_{H1} p_{H2}},
\qquad Z := \begin{pmatrix} p_H \\ A_{VH} \end{pmatrix},\;
x := p_{H1} b_1 \in [0,1],\quad y := \varepsilon p_{H1} m_1 \in [0,1].$$

$x, y \in [0,1]$: são parcelas de valor (trabalhadores / setor $V$) do bem 1.
Regime negativo em potencial: $\det(Z) > 0$ (preços concentrados no bem 1, conteúdo
$V$ no bem 2) cruzado com $x < y$ (trabalhadores consomem bem 2, $V$ consome bem 1)
e $S_B$ grande (near-boundary $A_{HH}$) — exatamente as famílias A/B da busca.

## 1. $n_H = 1$: PROVADO $D_2 > 0$ (trivial)

Com $n_H = 1$ a 2-forma não existe: $p_H S_B b \cdot S_B m - S_B b \cdot p_H S_B m = 0$
termo a termo, logo $D_2 = g\,u_1 = g\,p_H S_B b > 0$ (todos os fatores $> 0$).
**Status: CONFIRMADO (álgebra exata, dimensão-livre).**

## 2. Família $A_{HH} = 0$ (acoplamento rank-1), qualquer $n_H$: PROVADO $D_2 > 0$

$A_{HH} = 0 \Rightarrow \hat B = \varepsilon R_V \tilde A_{HV} A_{VH} = t\,u v^{\top}$
com $t = \varepsilon R_V > 0$, $u = \tilde A_{HV}$, $v = A_{VH}^{\top}$. Sherman-Morrison:

$$S_B = I + \lambda\, u v^{\top}, \qquad \lambda := \frac{(1+r_H)t}{1-T},\quad
T := (1+r_H)t\,(v{\cdot}u) = \rho((1+r_H)\hat B) \in (0,1)$$
($T < 1$ é exatamente a condição de existência do resolvente — sem hipótese extra).

Cálculo dos objetos (usando $m = R_V u$, $p_H b = 1$, $\varepsilon p_H m = 1$):

$$u_1 = 1 + \lambda(p_H u)(v b), \quad \mathrm{phm} = \frac{R_V (p_H u)}{1-T},
\quad u_2 = \frac{g\,(v b)}{1-T}, \quad \kappa = \frac{g}{1-T}.$$

A chave é o cancelamento exato ao montar $D_2 = u_1\kappa - (1+r_H)u_2\varepsilon\,\mathrm{phm}$:

$$\lambda - \frac{(1+r_H)\varepsilon R_V}{1-T} = \frac{(1+r_H)t}{1-T} - \frac{(1+r_H)t}{1-T} = 0
\;\Longrightarrow\; \boxed{\;\tilde D_2 = \frac{1}{1-T} > 0\;}$$

**Status: CONFIRMADO** — numérico (script 36): $D_2/g = 1.095893$ vs
$1/(1-T) = 1.094084$ com $A_{HH} = 10^{-3} I$ (diff $1.8\times10^{-3}$, linear em
$\varepsilon_0$; em $A_{HH} = 10^{-4} I$: $1.8\times10^{-4}$; limite exato).
Nota: o solver F0 exige $\rho(A_{HH}) > 0$, por isso o check usa $A_{HH} = \varepsilon_0 I$
com $\varepsilon_0 \to 0$ — o resíduo $O(\varepsilon_0)$ é o esperado.

## 3. $n_H = 2$ geral: decomposição exata; bound insuficiente; busca como probe

A fórmula de §0 é exata. A 2-forma satisfaz $|(b, m)| \leq \det(S_B)\cdot|\det(Z)|\cdot|x-y|/(p_{H1}p_{H2})$,
com $|x-y| \leq 1$; mas $u_1 = p_H S_B b \geq 1$ (pois $S_B \geq I$ entrywise e
$p_H b = 1$) só dá $\tilde D_2 \geq 1 - |(1+r_H)\det(Z)\det(S_B)/(p_{H1}p_{H2})|$ —
**insuficiente** (o termo de cruzamento pode exceder 1 em magnitude quando $S_B$ explode).
Pontos estruturais:
- A cota via $S_B \geq I$ dá também $\beta/p_{H2} \leq 1/(1+r_H)$ e $\alpha/p_{H1} \leq 1/(1+r_H)$
  (das colunas de $S_B \geq I$ e $p_H \hat B \geq 0$), o que limita $\det(Z)$
  *condicionalmente* a concentração de preços — não basta sozinho.
- Família com $x < y$ precisa $b_1 < \varepsilon m_1$: trabalhadores poupam o bem 1.
- $A_{VV} = 0$ degenera: $g = 0 \Rightarrow D_2 = 0$ exato (L4 singular); fora dos gates
  ($\rho(A_{VV}) > 0$ obrigatório no solver).

**Status: ABERTO** (sinal geral), com probe empírico: busca dirigida 120k amostras,
famílias A (cruzada), B (espelho), C ($A_{HH}$ off-diagonal), D (near-boundary $c_1$)
— em background (`31-round5-D2-search.py`), 0 ocorrências de $D_2 \leq 0$ até o momento
(parcial; o censo F1 inteiro: 600/600 com $D_2 > 0$).

## 4. Conclusão analítica para $n_H = 2$ — TEOREMA (memo 43)

Em $n_H = 2$, $u_1$ e o termo de cruzamento partilham o denominador
$\det(I - (1+r_H)\hat B)$: o ataque do adjunto FUNCIONA — a parte em
$\varepsilon$ cancela exatamente e sobra

$$E := \tilde D_2\det(I-(1+r_H)\hat B) = 1 + (1+r_H)B,\quad
B := p_{H1}b_2 c_{12} + p_{H2}b_1 c_{21} - p_{H2}b_2 c_{11} - p_{H1}b_1 c_{22},$$

com $E \geq 1 - (1+r_H)\rho(A_{HH}) > 0$ estrito (Perron + resolvente).
Logo $D_2 > 0$ em TODO equilíbrio $n_V=1$, $n_H=2$. Prova completa e
verificação (5e-15 em 3.000 economias): `43-round5-D2-teorema.md` +
`41-round5-D2-theorem-verify.py`. Corroboração: busca 31 completa,
74.972 equilíbrios, 0 com $D_2 \leq 0$.
