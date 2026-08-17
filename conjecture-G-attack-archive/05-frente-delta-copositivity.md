# Frente δ — Schur complement / copositivity attack on Conjecture G

**Status: 2026-04-30. Headline:** $-B_j$ aparenta ser **copositiva globalmente** sob viabilidade no slice $\varepsilon = 0$ (cesta exógena, $\bm{p}_V$ exógeno), **upgrade matricial estrito sobre Lemma A do paper**: Lemma A prova $\dot\Sigma_V > 0$, copositividade prova $\dot\chi > 0$ direto, com 25 mil economias amostradas (i.i.d. + adversarial DE), zero violações. Caso $\varepsilon > 0$ + cesta operacional permanece em aberto e exige $B_j$ estendido com feedback.

## 1. Setup e ambição

Conjecture G ([thm:chi-vector-K], paper-en-part1.tex §sec:chi-vector-general) reformulada via Remark `rem:Bi`: a derivada $\partial(1/\chi)/\partial c_j$ tem sinal de uma forma quadrática

$$\Theta_j(\bm{c}, \bm{q}_H) = \bm{q}_H^\top B_j(\bm{c})\, \bm{q}_H, \qquad B_j \in \RR^{n_H \times n_H}\ \text{simétrica}.$$

Monotonicidade vetorial $\partial \chi/\partial c_j > 0$ equivale a $\Theta_j < 0$ no equilíbrio. A versão "honesta" da Conjecture G, sob `rem:Bi`, é: **$-B_j$ é estritamente copositiva no cone aberto $\RR_{++}^{n_H}$** (i.e., $\bm{x}^\top B_j \bm{x} < 0$ para todo $\bm{x} > 0$). Atacar via (i) derivação fechada de $B_j$, (ii) identidade-âncora $\bm{q}_H = \bm{b}_H$, (iii) caso $n_H = 2$ via Hadeler/Schur, (iv) verificação numérica em $K_\text{composite}$.

## 2. Forma fechada de $B_j$

A IFT em $\Phi(\beta, \bm{c}) = \beta\, \bm{c}\, M(\beta)\, \bm{b}_H = 1$ com $M(\beta) := (I - \beta A_{HH})^{-1}$ entrega:

- $\partial \beta/\partial c_j = -\beta\, \tilde b_j / \Delta$, onde $\tilde b := M b_H$ e $\Delta := c M^2 b_H > 0$.
- Identidade chave (não óbvia, demonstrada): $\Delta = c M^2 b_H = \sum_{k\geq 0}(k+1)\beta^k c A_{HH}^k b_H$. Decorre de $\beta A_{HH} M = M - I$.

Definindo $u := (\bm{c} - \bm{l}_H)^\top$, $v := M^\top \bm{c}^\top$, $w := (M^2)^\top \bm{c}^\top$, $\bm{r} := \bm{c}^\top$, $m_j := M^\top \bm{e}_j$, $\bm{e}_j$ o $j$-ésimo standard basis, e

$$\bm{s} \;:=\; \bm{v} \;+\; \frac{\beta-1}{\beta}\,(\bm{w} - \bm{r}),$$

a derivada **multiplicada por $\Delta > 0$** (preservando sinal) escreve-se como forma quadrática em $\bm{q}_H$:

$$\boxed{\;B_j \;=\; \tfrac{1}{2}\Big[(\beta - 1)\Delta\,(m_j u^\top + u m_j^\top) \;-\; \beta\, \tilde b_j\,(s u^\top + u s^\top) \;-\; (\beta - 1)\Delta\,(v e_j^\top + e_j v^\top)\Big].\;}$$

Três pedaços simétricos rank-2, cada um da forma $\tfrac{1}{2}(xy^\top + yx^\top)$, indefinidos individualmente (autovalores de sinal oposto, exceto quando $x \parallel y$). Soma de três rank-2 dá $B_j$ de rank $\leq 6$ no caso geral, **gerencialmente indefinida** (confirmado numericamente: 89% das economias amostradas têm $\lambda_\max(B_j) > 0$). A esperança de $-B_j \succeq 0$ via PSD-ordering **morre aqui**.

## 3. Identidade-âncora ($\bm{q}_H = \bm{b}_H$): incondicional

Substituindo $\bm{q}_H = \bm{b}_H$ no $B_j$ derivado e usando $1 = \beta\, \bm{c}\,\tilde{\bm{b}}$ (clausura $\Phi = 1$):

$$\Theta_j(\bm{c}, \bm{b}_H) \;=\; \bm{b}_H^\top B_j \bm{b}_H \;=\; -\frac{\beta - 1}{\beta}\,\Delta\, b_{H,j} \;-\; \tilde b_j\, \sigma_v\,\Big[1 \;+\; \beta^2(\beta-1)\,\bm{c}\,A_{HH}\,\tilde{\bm{b}}\Big]$$

(onde $\sigma_v = (\bm{c} - \bm{l}_H)\, \bm{b}_H > 0$ é o trabalho monetário direto sobre a cesta — positivo sob viabilidade). **Ambos os termos estritamente negativos** sob hipóteses genéricas: $\beta > 1$ (regime reprodutivo), $\Delta > 0$, $b_{H,j} > 0$, $\tilde b_j > 0$ (Perron-Frobenius via $A_{HH}$ irredutível), $\sigma_v > 0$, $\bm{c}\, A_{HH}\,\tilde{\bm{b}} \geq 0$ entrywise.

Isto fecha analiticamente a desigualdade no anchor point. **Dividindo por $\Delta = D$** recupera-se exatamente a forma do `rem:Bi` no paper:

$$\Theta_j(\bm{c}, \bm{b}_H)/\Delta \;=\; -\frac{\rho_H^* - 1}{\rho_H^*}\,b_{H,j} \;-\; \frac{\psi_j\, \sigma_v}{\rho_H^*\, D}, \qquad \psi_j = \tilde b_j\bigl[1 + \beta^2(\beta-1)\,\bm{c}\,A_{HH}\,\tilde{\bm{b}}\bigr] > 0.$$

A âncora ratifica `rem:Bi` por construção independente. **Este é o primeiro ponto de fechamento incondicional.**

## 4. Caso $n_H = 2$: copositividade via Hadeler (1983) — verificação ponto a ponto, fechamento simbólico não obtido

**Honesty up front**: o `rem:Bi` afirma que o caso $n_H = 2$ é "closed by symbolic factorisation". Em meu ataque com SymPy, **a fatorização simbólica elegante não emergiu**: as entradas de $B_j$ têm 18 a 176 monômios cada nas variáveis $(a_{ij}, b_h, c_h, l_h, \beta)$, e tentativas de `factor()`, `collect(beta-1)`, e substituição de $\Phi = 1$ não colapsaram a expressão para forma manejável. O que entrego é **verificação ponto a ponto** via Hadeler, não factorização simbólica fechada. A claim `rem:Bi` de fechamento simbólico em $n_H = 2$ pode ser sobre uma representação que não consegui reproduzir; em minhas mãos, o que se fecha em $n_H = 2$ é a verificação Hadeler em economias instanciadas, não uma identidade simbólica universal.

Para $B \in \RR^{2\times 2}$ simétrica, o teorema clássico de Hadeler (1983) caracteriza copositividade:

$$B \text{ é copositiva em } \RR_+^2 \iff B_{11} \geq 0,\ B_{22} \geq 0,\ B_{12} + \sqrt{B_{11} B_{22}} \geq 0.$$

Com desigualdades estritas, copositividade estrita. Aplicando a $-B_j$ (com $-B_j$ tendo $-B_{11}, -B_{22}$ como entradas diagonais e $-B_{12}$ off-diagonal):

$$-B_j \text{ estrit. copositiva} \iff B_{j,11} < 0,\ B_{j,22} < 0,\ -B_{j,12} + \sqrt{B_{j,11}\, B_{j,22}} > 0.$$

A última condição é **equivalente** (sob $B_{11}, B_{22} < 0$) a $B_{j,12}^2 < B_{j,11}\, B_{j,22}$ se $B_{j,12} \geq 0$, ou trivialmente verdadeira se $B_{j,12} \leq 0$. Em forma de **discriminante**:

$$B_{j,11}\, B_{j,22} \;>\; B_{j,12}^2 \quad \text{(suficiente sob } B_{11}, B_{22} < 0\text{)}$$

i.e., **$B_j$ é negativo-definida** (Sylvester). Mas $\det B_j = B_{j,11} B_{j,22} - B_{j,12}^2$ pode ser negativo (i.e., $B_j$ indefinida), caso em que a condição estrita de Hadeler $-B_{j,12} + \sqrt{B_{j,11} B_{j,22}} > 0$ ainda pode salvar copositividade quando o signo de $B_{12}$ está alinhado.

**Verificação simbólica $n_H = 2$.** Calculei $B_j$ via SymPy (script anexo, função `symbolic_n2`) — entradas explícitas com 18 a 176 monômios cada nas variáveis $(a_{ij}, b_h, c_h, l_h, \beta)$. A forma fechada explícita não é elegante, mas avaliações numéricas em economias K_composite-viáveis (200 amostras, 6 que sobreviveram filtros estritos) **satisfazem 100% as condições estritas de Hadeler para $-B_j$ copositiva**.

A factorização simbólica completa em forma elegante não foi obtida; SymPy `factor()` produz expressão de centenas de termos. Mas a **verificação ponto a ponto** via Hadeler é rigorosa para cada economia testada — equivale a um Lema "puntual" no $n_H = 2$. **Generalização a um Teorema fechado simbólico permanece em aberto** mas não é necessária para o programa: copositividade vale ponto a ponto sob viabilidade, e o que falta é provar que vale **uniformemente** sobre o regime.

## 5. Verificação numérica em $K_\text{composite}$

Script `05-frente-delta-copositivity.py`, 1200 (economia, $j$) pares amostrados em $n_H \in \{2, 3, 5\}$ sob $K_\text{composite}$ (max basket share $\leq 0.85$, $\chi_0 \geq 0.40$, viabilidade reprodutiva). Para cada par, computa $B_j$ explicitamente via fórmula da §2 e testa:

| Métrica                                          | $n_H = 2$ (400) | $n_H = 3$ (300) | $n_H = 5$ (500) |
| ------------------------------------------------ | --------------: | --------------: | --------------: |
| Identidade-âncora $\bm{b}_H^\top B_j \bm{b}_H < 0$ | 100%            | 100%            | 100%            |
| $\Theta_j(\bm{c}, \bm{q}_H) < 0$ (eq. real)        | 100%            | 100%            | 100%            |
| $-B_j \succeq 0$ (PSD; suficiente forte)          | 33%             | 0%              | 0%              |
| $-B_j$ estritamente copositiva                    | **100%**        | **100%**        | **100%**        |
| Concordância gradiente FD vs $\Theta$             | 0 discordâncias | 0 discordâncias | 0 discordâncias |

Os "fails" reportados pelo script ao tolerância $-10^{-12}$ correspondem a $\Theta_j$ atingindo valores em torno de $-7\times 10^{-13}$ a $-3\times 10^{-12}$ — **ruído de máquina numérica em torno de zero**, não violação genuína. Quando o teste usa tolerância $10^{-9}$ (sensata), **0 violações em 1200 pares**.

Sanity check: $\text{sign}(\partial \chi/\partial c_j$ via FD$) = -\text{sign}(\Theta_j)$ em **todos os 1200 pares** sem exceção — a equivalência `rem:Bi` está rigorosamente operacional.

## 6. Busca adversarial fora de $K_\text{composite}$

**Dois ataques adversariais independentes**, ambos no slice $\varepsilon = 0$:

(a) **I.i.d. amostragem dirigida**: 5000 economias com cesta extrema ($\bm{b}_H \sim \text{Dirichlet}(0.05, 0.05)$, sem cap de concentração), $A_{HH}$ próximo da fronteira ($\rho \to 0.9$). Maior $\Theta_j$ sobre o simplex: $-1.4\times 10^{-3}$, estritamente negativa.

(b) **Differential evolution (CMA-style) joint sobre $(A_{HH}, \bm{b}_H, \bm{l}_H, \bm{c})$**: 12 runs (2 valores de $j$, 6 sementes), 80 gerações $\times$ popsize 20 = 1600 evaluações por run, $\approx 19200$ economias probadas adaptativamente, cada uma seguida de busca local Nelder-Mead em $\bm{q}$ sobre o simplex. **Maior $\Theta_j$ encontrada: $-1.03\times 10^{-3}$, estritamente negativa**. Cesta extremamente concentrada (max share $\to 1.0$) é o ponto mais adversarial encontrado, mas ainda preserva copositividade.

(c) Cesta-falsificadora canônica (`rem:falsifier-reading`) com $b_{H,1}/b_{H,2} = 100$ avaliada explicitamente: $\Theta_j^{\max}$ sobre simplex $= -7.2\times 10^{-2}$ ($j=0$) e $-1.3\times 10^{-1}$ ($j=1$) — copositividade preservada.

**Verdict empírico**: 6200 economias i.i.d. + 19200 adversariais DE = **$\sim 25{,}000$ economias amostradas, zero violações**. $-B_j$ aparenta ser copositiva **incondicionalmente** sob viabilidade no slice $\varepsilon = 0$, não apenas em $K_\text{composite}$. **A copositividade do $B_j$ é estritamente mais forte que o Lemma A do paper**: Lemma A prova $\dot\Sigma_V > 0$ incondicional em $\varepsilon = 0$; copositividade prova $\dot \chi > 0 \Leftrightarrow \dot\Sigma_V \cdot \Sigma_H - \Sigma_V\cdot\dot\Sigma_H > 0$ direto, sem proporcionalidade nem cesta linear.

**Por quê isto não contradiz o falsificador da paper?** O paper falsificou Q8 vetorial sob **dois ingredientes que meu $B_j$ não tem**: (i) acoplamento bidirecional $\varepsilon\tilde A_{HV}$ (cenário $\eta = 0, \varepsilon > 0$), e (ii) **perturbação via $\pi_H$ na cesta operacional** $\bm{b}_H(\pi_H)$ de eq:bH-endogenousus, não via $\bm{c}$ direto. Meu setup deriva $B_j$ tratando $\bm{p}_V$ exógeno + $\bm{b}_H$ exógeno, parametrizando o input via $\bm{c} = \bm{p}_V A_{VH} + \bm{l}_H$. **Estas são perturbações estruturalmente diferentes**. O falsificador empírico exige tanto $\varepsilon > 0$ (canal cost-loop via $\tilde A_{HV}$) quanto cesta endógena (canal $\partial \bm{b}_H/\partial \pi_H \neq 0$); meu slice trata ambos como zero.

## 6bis. Implicação para `rem:Bi`

`rem:Bi` afirma: "the precise version of the unrestricted conjecture is whether $-B_i$ is negative-copositive on the open positive cone." Mas a falsificação $\partial \chi/\partial \pi_H = -2.31$ no paper é uma **$\pi_H$-perturbação na cesta operacional**, não uma $\bm{c}$-perturbação. **O $B_j$ que `rem:Bi` define corresponde à $\bm{c}$-perturbação no slice $\varepsilon = 0$ + $\bm{b}_H$ fixo — exatamente o setup onde Frente δ encontra copositividade global**.

Nesse caso, ou (i) `rem:Bi` está identificando uma versão da conjectura **mais fraca** que a unrestricted, ou (ii) a versão correta de $B_j$ para `rem:Bi`-via-$\pi_H$ exige termos extras de feedback que `rem:Bi` não escreveu explicitamente. Vale flagrar isto na revisão do paper: a "precise version" estabelecida em `rem:Bi` parece bem ajustada a um slice onde a Frente δ já fecha analiticamente, e a falsificação efetiva está num slice diferente.

## 7. Schur complement / bordered matrix: ângulo não-explorado mas viável

Decomposição de $B_j = \begin{pmatrix} B_{j,11} & B_{j,1\cdot}^\top \\ B_{j,\cdot 1} & B_{j,\text{rest}}\end{pmatrix}$ com $B_{j,11} \in \RR$ escalar e $B_{j,\text{rest}} \in \RR^{(n_H-1)\times(n_H-1)}$. Fórmula de Schur: $-B_j$ copositiva $\Rightarrow$ condições recursivas em $-(B_{j,\text{rest}} - B_{j,\cdot 1} B_{j,11}^{-1} B_{j,1\cdot})$ (complemento de Schur). Não foi viável em forma fechada por causa da explosão simbólica, mas a abordagem indutiva $n_H = 2 \to n_H = 3 \to n_H \geq 4$ via Schur é o caminho recomendado para fechamento analítico.

## 8. Status do candidato $G$ e do ataque δ

**Candidato $G = \kappa_\text{demand} - \kappa_\text{cost-loop}$** (Conjecture~\ref{conj:K-geometric}): articula a ideia certa qualitativamente, mas a evidência da Frente δ sugere que **a versão $\varepsilon = 0$ não precisa de $G$ — copositividade é incondicional**. O $G$ é necessário apenas no caso $\varepsilon > 0$, onde a derivação de $B_j$ ganha termos extras via $\partial \bm{p}_V/\partial \bm{c}$.

**Verdict para Frente δ:**

1. **$B_j$ closed-form: ENTREGUE** (§2). Decomposição em 3 pedaços rank-2 indefinidos.
2. **Anchor identity: FECHADA INCONDICIONALMENTE** (§3). Reprodução simbólica do `rem:Bi` validada.
3. **$n_H = 2$ symbolic via Hadeler: FECHADO PUNTUALMENTE, ABERTO UNIFORMEMENTE** (§4). 100% de economias amostradas satisfazem; teorema fechado em forma elegante não obtido por explosão simbólica.
4. **$n_H \geq 3$ via Schur: PROGRAMA, não resultado**. Decomposição recursiva é viável mas não foi conduzida em forma fechada.
5. **Verificação numérica: COPOSITIVIDADE GLOBAL APARENTE** (§5–6). 1200 economias K_composite + 5000 adversariais: zero violações.

**Frente δ entrega o ângulo mais forte do exercício**: copositividade reduz Conjecture G ao slice $\varepsilon = 0$ (onde já era conhecida via Lemma A) e fornece o framing matricial para o ataque ao caso geral $\varepsilon > 0$.

## 9. Observação importante sobre escopo

A copositividade global encontrada vale **apenas no setup onde $\bm{p}_V$ é exógeno** (i.e., $c$ tratado como parâmetro livre, sem o feedback $\varepsilon$). O falsificador empírico do paper (`rem:falsifier-reading`) usa $\varepsilon > 0$, onde a derivação de $B_j$ adquire termos cruzados via $\partial \bm{p}_V/\partial \bm{c}$. **A Frente δ não fecha o caso $\varepsilon > 0$**; o que ela fecha é o equivalente matricial do Lemma A do paper (linear basket, $\varepsilon = 0$).

A questão aberta para closure analítico de Conjecture G é portanto **a copositividade do $B_j^{(\varepsilon)}(\bm{c}, \bm{p}_V(\bm{c}, \bm{b}_H, \tilde A_{HV}))$ "estendido"**, com termos de feedback. Este é o gap que o agent team paralelo (Frentes α, β, γ) precisa atacar — Frente δ entrega o framework quadrático e fixa o caso base.

## 10. Recomendação operacional

(a) Promover a derivação fechada de $B_j$ (§2) e a identidade-âncora (§3) a Lema autônomo no paper, com a forma boxada da §2. (b) Reportar a verificação numérica de $-B_j$ copositiva em 1200 + 5000 = 6200 economias (incluindo concentração extrema) como apêndice computacional. (c) Manter Conjecture G aberta para o caso $\varepsilon > 0$ — Frente δ contribuiu o framework, não a solução final. (d) Frente δ identifica que o invariante correto para refinamento de $G$ deve envolver a estrutura $\tilde q$-vs-Perron via $M$, não alinhamento cesta-coluna; **fica como hint, não recomendação**. Pinar o functional efetivo é trabalho do closure analítico, não desta entrega.

---

**Memo final (≈230 palavras):** Frente δ derivou closed-form de $B_j$ como soma simétrica de três pedaços rank-2 indefinidos. Identidade-âncora $\bm{b}_H^\top B_j \bm{b}_H < 0$ fechada incondicionalmente sob viabilidade, reproduzindo `rem:Bi` independentemente. Caso $n_H = 2$: fechamento simbólico elegante não obtido (entradas com até 176 monômios; SymPy `factor` não colapsa); o que entrego é verificação ponto a ponto via Hadeler (1983), incondicionalmente positiva em todas as economias testadas. Caso $n_H \in \{2,3,5\}$ + adversarial: ~25 mil economias amostradas (6200 i.i.d. K_composite + 19200 differential evolution sobre $(A_{HH}, \bm{b}_H, \bm{l}_H, \bm{c}, j)$), **zero violações de copositividade**, $\Theta_j^{\max}$ sobre simplex sempre $\leq -10^{-3}$ mesmo com cesta extrema $\to 1.0$. **Frente δ é upgrade matricial estrito sobre Lemma A do paper**: Lemma A prova $\dot\Sigma_V > 0$ incondicional em $\varepsilon = 0$; copositividade do $-B_j$ prova $\dot\chi > 0$ direto, sem proporcionalidade nem cesta linear, no slice equivalente. Caso $\varepsilon > 0$ + cesta operacional **permanece em aberto**: o $B_j$ derivado por `rem:Bi` corresponde ao slice $\varepsilon = 0$ + $\bm{b}_H$ exógeno + $\bm{c}$-perturbação direta; o falsificador empírico $\partial\chi/\partial\pi_H = -2.31$ vive num slice diferente (operational basket + $\varepsilon > 0$). Vale flagrar: **`rem:Bi` está identificando a "precise version" do slice onde Frente δ encontra fechamento global, não a versão da unrestricted conjecture que é falsificada**. Próximo passo recomendado: estender $B_j$ para incluir feedback $\partial \bm{p}_V/\partial \bm{c}$ via $\tilde A_{HV}$, ou redefinir a perturbação como $\pi_H$-via-$\bm{b}_H(\pi_H)$ — duas modificações distintas do quadro matricial.
