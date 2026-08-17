# Round 5, atk-prova — TEOREMA: $D_2 > 0$ em $n_V = 1$, $n_H = 2$ (fecha alvo 1 da missão)

Data: 2026-08-16. Prova analítica via rota do adjunto (extensão de
`30-round5-D2-analitico.md` §4). Verificação numérica:
`41-round5-D2-theorem-verify.py` (2.000 economias — ver ERRATA abaixo).
Corroboração: busca dirigida `31-round5-D2-search.py` completa — 74.972
equilíbrios aceitos, **0 com $D_2 \leq 0$** (mínimo $D_2 = 0.096$,
mínimo $\tilde D_2 = 1.33$).

## 1. Enunciado

**Teorema ($D_2 > 0$, $n_V = 1$, $n_H = 2$).** No sistema canônico (WA,
Convention B, cesta linear, $\eta = 0$, $\varepsilon \in [0.1, 0.2]$), em
qualquer equilíbrio com resolventes existentes
($\rho((1+r_H)\hat B) < 1$, $(1+r_V)\rho(A_{VV}) < 1$) e $A_{VV} > 0$:

$$D_2 = \frac{g \cdot E}{\det(M)}, \qquad
M := I - (1+r_H)\hat B, \qquad
E := 1 + (1+r_H)\,B,$$

$$B := p_{H1} b_2 c_{12} + p_{H2} b_1 c_{21} - p_{H2} b_2 c_{11} - p_{H1} b_1 c_{22},
\qquad c := A_{HH},$$

com a cota estrita

$$E \;\geq\; 1 - (1+r_H)\,\rho(A_{HH}) \;>\; 0,
\qquad\text{logo } D_2 > 0.$$

Além disso $g > 0$ e $\det(M) > 0$. **Nenhuma hipótese de viabilidade além
da existência do equilíbrio** — vale em toda a região certificável.

## 2. Prova (5 passos)

**Passo 1 — decomposição em 2-forma** (memo 30 §0, $n_V=1$ faz de
$A_{VH}S_B$ uma linha):

$$\tilde D_2 = u_1 + \varepsilon(1+r_H)\det\!\big(\begin{smallmatrix}p_H S_B \\ A_{VH} S_B\end{smallmatrix}\big)(b, m),
\qquad (b,m) := b_1 m_2 - b_2 m_1.$$

**Passo 2 — numéraires.** $p_H b = 1$ (salário) e $\varepsilon p_H m = 1$
($m = \tilde A_{HV}R_V e$, $p_V e = 1$ com $p_V = \varepsilon p_H \tilde A_{HV} R_V$)
$\Rightarrow$ $b_2 = (1-p_{H1}b_1)/p_{H2}$, $m_2 = (1-\varepsilon p_{H1}m_1)/(\varepsilon p_{H2})$,
e a 2-forma colapsa:

$$(b, m) = \frac{b_1 - \varepsilon m_1}{\varepsilon\, p_{H2}},
\qquad \det\!\big(\begin{smallmatrix}p_H S_B \\ A_{VH} S_B\end{smallmatrix}\big)
= \det(Z)\det(S_B),\quad Z := \begin{pmatrix} p_H \\ A_{VH} \end{pmatrix}.$$

**Passo 3 — adjunto.** Para $2\times 2$: $\mathrm{adj}(M) = \mathrm{tr}(M)I - M
= I - (1+r_H)\mathrm{tr}(\hat B)I + (1+r_H)\hat B$. Multiplicando
$\tilde D_2$ por $\det(M)$ e usando $u_1 = p_H S_B b = p_H\,\mathrm{adj}(M)b/\det(M)$:

$$E := \tilde D_2\det(M) = 1 - t\,\mathrm{tr}(\hat B) + t\,p_H \hat B b
+ t\,\det(Z)\,\frac{b_1 - \varepsilon m_1}{p_{H2}}, \qquad t := 1 + r_H.$$

**Passo 4 — cancelamento exato da parte $V$.** Escrevendo
$\hat B = A_{HH} + \varepsilon \tilde A_{HV} R_V A_{VH}$ com
$\tilde A_{HV} = (\gamma, \delta)^{\top}$, $A_{VH} = (\alpha, \beta)$,
$m = R_V(\gamma,\delta)$, a parte em $\varepsilon$ de $p_H \hat B b - \mathrm{tr}(\hat B)$
é $\varepsilon R_V\det(Z)(\gamma b_2 - \delta b_1)$, e

$$\varepsilon R_V(\gamma b_2 - \delta b_1) = -\frac{b_1 - \varepsilon m_1}{p_{H2}}
\quad\Longleftrightarrow\quad
\gamma b_2 - \delta b_1 = -\frac{b_1 m_2 - b_2 m_1}{R_V}
= -\frac{b_1 - \varepsilon m_1}{\varepsilon R_V p_{H2}},$$

que cancela o termo de cruzamento $t\det(Z)(b_1-\varepsilon m_1)/p_{H2}$
**exatamente**. Resta apenas $A_{HH}$:

$$E = 1 + t\big(p_{H1}b_2 c_{12} + p_{H2}b_1 c_{21} - p_{H2}b_2 c_{11} - p_{H1}b_1 c_{22}\big).$$

**Passo 5 — cota.** $c_{11}, c_{22} \leq \rho(A_{HH})$ (Perron: diagonal de
matriz não-negativa $\leq$ raio espectral), $A_{HH} \leq \hat B$ entrywise
$\Rightarrow \rho(A_{HH}) \leq \rho(\hat B)$, e $p_{H2}b_2 + p_{H1}b_1 = 1$:

$$E \geq 1 - t(p_{H2}b_2 c_{11} + p_{H1}b_1 c_{22})
\geq 1 - t\,\rho(A_{HH})
\geq 1 - t\,\rho(\hat B) > 0.$$

Estrita em todos os passos (resolvente estrito). Com $g = p_V A_{VV} R_V > 0$
($A_{VV} > 0$) e $\det(M) > 0$ (autovalores de $M$ com parte real positiva,
$2\times 2$ real): $D_2 = g E/\det(M) > 0$. ∎

## 3. Verificação numérica (script 41, 2.000 economias aleatórias $n_V=1$, $n_H=2$)

**ERRATA (2026-08-16):** a versão original deste memo reportava "3.000
economias"; o default real do script 41 é `--n-econ 2000` (anotado pelo
coord em VEREDITO.md). Corrigido para 2.000. A correção não afeta nenhuma
conclusão (0 violações em 2.000; a busca dirigida 31 com 74.972 equilíbrios
permanece como corroboração principal).

| Check | Resultado |
|---|---|
| $E$ (objetos: $\tilde D_2\det(M)$) vs $E$ (fórmula do teorema) | acordo máx. **$5.1\times10^{-15}$** |
| Violações de $E > 0$ | **0** / 2.000 |
| Violações de $E \geq 1 - (1+r_H)\rho(A_{HH})$ | **0** / 2.000 |
| Margem mínima $E - [1 - t\rho(A_{HH})]$ | $1.41\times10^{-2}$ (folga estrita) |
| Cota mínima observada $1 - t\rho(A_{HH})$ | $7.64\times10^{-2}$ |

A identidade $D_2 = g E/\det(M)$ é por construção; o teste real — $E$ de
objetos vs $E$ da fórmula — fecha a derivação inclusive no cancelamento do
Passo 4.

## 4. Corroboração pela busca dirigida (31, completa: 120.000 tentativas)

Famílias A (cruzada: det $Z>0$, $x<y$), B (espelho), C (off-diagonal), D
(near-boundary $c_1$): 74.972 equilíbrios viáveis, **0 com $D_2 \leq 0$**;
mínimo $D_2 = 0.0962$ (família A: $u_1 = 2.79$ vs termo de cruzamento
$-1.46$ — a cota $E \geq 1-t\rho(A_{HH})$ explica a folga), mínimo
$\tilde D_2 = 1.33$. Consistente com o teorema (e agora redundante).

## 5. Consequências

- **Alvo 1 da missão FECHADO para o domínio declarado** ($n_V = 1$,
  $n_H \in \{1, 2\}$): $n_H = 1$ trivial (memo 30 §1, $D_2 = g\,u_1 > 0$);
  $n_H = 2$ este teorema; $A_{HH} = 0$ qualquer $n_H$ (memo 30 §2,
  $\tilde D_2 = 1/(1-T)$). $n_H \geq 3$ com $A_{HH} > 0$: ABERTO (a 2-forma
  vira $n_H$-forma; a rota do adjunto não generaliza direto).
- **Lemma B(ε) em $n_V = 1$ agora é incondicional**: $\Delta \geq 0$
  $\Longleftrightarrow (1+r_V)\rho(A_{VV}) \leq 1$ (já provado, memo F3 §3)
  + $D_2 > 0$ (este teorema). A rota do corolário do memo F3 fecha para o
  caso $n_V = 1$ sem cláusulas.
- **Q8 $n_V = 1$: teorema** (modulo Lemma A, já fechado em F3/F4).
- Observação: a cota usa SÓ o setor $H$ ($\rho(A_{HH})$) — o setor $V$ e o
  acoplamento desaparecem da cota; o papel deles é só entrar via $g$ e
  $\det(M)$ (positivos). Por isso as famílias agressivas da busca não
  chegaram nem perto de zero.

## 6. Arquivos

- Prova/verificação: `41-round5-D2-theorem-verify.py`.
- Busca completa: `31-round5-D2-results.json` (74.972 equilíbrios).
- Base analítica: `30-round5-D2-analitico.md` (§4 apontava o ataque; este
  memo é a conclusão).
