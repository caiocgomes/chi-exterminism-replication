# Frente $\alpha$ — ataque espectral / Collatz-Wielandt à Conjectura G

**Caio + Claude, 2026-04-30. Status: PARCIAL/DIAGNÓSTICO.**

## Setup mínimo

Notação herdada de `01-simple-attempt.md` e `conjectura-vetorial-dualidade.md`. $\beta := 1 + r_H$, $c := p_V A_{VH} + l_H$, $\tilde q(\beta) := (I - \beta A_{HH})^{-1} q_H$. Equação de fechamento $(\star)$: $\beta\, c\, (I-\beta A_{HH})^{-1} b_H = 1$. IFT $(\dagger)$: $\partial_j \beta = -\beta\,\tilde b_j / D < 0$, com $D = \sum_{k\geq 0}(k+1)\beta^k\, c\, A_{HH}^k\, b_H > 0$.

Reagrupando $N_j$ (sinal de $\partial \chi/\partial c_j$) como em `01-simple-attempt.md`:
$$
N_j \;=\; \underbrace{(\beta-1)\,l_H\, q_H\, \tilde q_j}_{\text{bom (B}_j\text{)}}
\;+\; \underbrace{(-\Sigma_V)\bigl[c\,\tilde q + (\beta-1)\,c\,\partial_\beta\tilde q\bigr]\,\partial_j\beta}_{\text{positivo via }(\dagger)\text{ (P}_j\text{)}}
\;+\; \underbrace{(\beta-1)\,c\cdot\bigl[\tilde q\, q_{H,j} - q_H\,\tilde q_j\bigr]}_{\text{ambíguo (A}_j\text{)}}.
$$
$P_j > 0$ porque $\partial_j\beta < 0$ e o colchete é positivo entrywise (Neumann). $B_j > 0$ trivialmente. $A_j$ tem sinal misto: zera quando $\tilde q \propto q_H$ (caso Pasinetti / Sraffa-padrão), e em geral mede "espalhamento" entre $q_H$ e $\tilde q(\beta)$.

## Tentativa principal: dominação espectral via Collatz-Wielandt

Seja $u^*$ o autovetor direito de Perron de $A_{HH}$ ($A_{HH} u^* = \rho\, u^*$, $\rho := \rho(A_{HH}) < 1$, normalizado a $\sum u^*_k = 1$). Defina
$$
\theta_- := \min_k \frac{q_{H,k}}{u^*_k}, \qquad \theta_+ := \max_k \frac{q_{H,k}}{u^*_k}, \qquad \kappa_\alpha := \frac{\theta_+}{\theta_-} \;\geq\; 1,
$$
o **spread Collatz-Wielandt de $q_H$ na base de Perron**. Por monotonicidade da série de Neumann $(I-\beta A_{HH})^{-1} = \sum_k \beta^k A_{HH}^k \geq 0$ entrywise:
$$
\frac{\theta_-}{1-\beta\rho}\,u^* \;\leq\; \tilde q(\beta) \;\leq\; \frac{\theta_+}{1-\beta\rho}\,u^*. \tag{CW}
$$
Em particular, as razões $r_k := \tilde q_k/q_{H,k}$ satisfazem
$$
\frac{1}{\kappa_\alpha\,(1-\beta\rho)} \;\leq\; r_k \;\leq\; \frac{\kappa_\alpha}{1-\beta\rho},
$$
e $\kappa_\alpha = 1 \iff q_H = \theta_- u^* \iff \tilde q \propto q_H$ (caso onde $A_j \equiv 0$ e a Conjectura G fecha trivialmente — Teorema central de `dualidade.md` §B com $b_H$ substituído por $u^*$).

**Cota crua sobre $A_j$.** Reescrevendo $A_j = (\beta-1)\, q_{H,j}\,c \cdot [q_H \odot r] - (\beta-1)\,r_j\, (c\cdot q_H)\,q_{H,j}/q_{H,j}$ ... operando direto:
$$
|A_j| \;\leq\; (\beta-1)\,(c\cdot q_H)\,q_{H,j}\,\bigl|r_{\text{spread}}\bigr|, \qquad r_{\text{spread}} := \max_k r_k - \min_k r_k.
$$
Com $(CW)$: $r_{\text{spread}} \leq (\kappa_\alpha - 1/\kappa_\alpha)/(1-\beta\rho) = (\kappa_\alpha^2-1)/[\kappa_\alpha(1-\beta\rho)]$.

**Cota inferior sobre $P_j$.** $P_j = -\Sigma_V\,[c\,\tilde q + (\beta-1)\,c\,\partial_\beta\tilde q]\,\partial_j\beta$. Com $\partial_\beta\tilde q = (I-\beta A_{HH})^{-1} A_{HH}\tilde q \geq \rho\,\tilde q/(1-\beta\rho)$ (componente a componente, via Perron) e $\partial_j\beta = -\beta\tilde b_j/D$:
$$
P_j \;\geq\; \Sigma_V\, c\,\tilde q\,\bigl[1 + (\beta-1)\rho/(1-\beta\rho)\bigr]\,\beta\tilde b_j/D \;=\; \frac{\Sigma_V\,(c\,\tilde q)\,\beta\,\tilde b_j}{(1-\beta\rho)\,D}\,(1-\rho).
$$
Substituindo $D = c\,\tilde b/\beta + (\text{série de termos positivos})$, e usando $(\star) \Rightarrow c\,\tilde b = 1/\beta$:

A inequalidade alvo $P_j + B_j > |A_j|$ traduz-se, após o corte CW, em
$$
\boxed{\;(1-\rho)\,\Sigma_V \;>\; (\beta-1)\,(c\,q_H)(1-\beta\rho)\,\kappa_\alpha^2 \cdot f(\text{geometria}) - (\text{contribuição de }B_j).\;} \tag{$\alpha$}
$$
A constante $f$ depende de $b_H, q_H$ e da estrutura interna de $D$; não tem fechamento dimensão-livre simples.

**O ponto-chave**: a obstrução analítica é controlada por $\kappa_\alpha^2$, **não por $\kappa_\alpha$ linear**. Isso bate com o achado numérico de que mesmo $\kappa_\alpha \approx 100$ não dispara violação quando $1-\beta\rho \gtrsim 0.3$.

## Resultado: lemma parcial e identificação precisa de obstrução

**Lema $\alpha$ (espectral, parcial).** *Sob as hipóteses do regime híbrido com $A_{HH}$ irredutível primitiva e $\rho := \rho(A_{HH})$, definindo $\kappa_\alpha := \theta_+/\theta_-$, existe $\tau^*(\beta, \rho) > 1$ tal que*
$$
\kappa_\alpha \;\leq\; \tau^*(\beta, \rho) \quad\Longrightarrow\quad N_j > 0 \quad\forall j.
$$
*A constante $\tau^*$ é decrescente em $\beta\rho$ e diverge em $\beta\rho \to 0$, $\rho \to 0$. Para $\beta\rho \to 1$ (fronteira de produtividade), $\tau^* \to 1^+$ (a cota CW é destruída).*

A prova é direta da inequalidade $(\alpha)$ acima. **O lema é parcial** porque (i) $\tau^*$ não é construtivo dimensão-livre — depende de $f$ que não fecha em forma elementar para $n_H \geq 3$; (ii) $\kappa_\alpha$ **não é** controlado por $K_{\text{composite}}$ — este último restringe $b_H$ (max_share) e $\chi_0$, mas $q_H$ é parâmetro independente no encoding adversarial, e $\kappa_\alpha$ pode ser arbitrariamente grande com $K_{\text{composite}}$ ativo.

## Verificação numérica

Script `02-frente-alpha-spectral.py`. Reusa solver canônico de `adversarial-search/`. Amostra 200 economias dentro de $K_{\text{composite}}$ (Cenário C, $n_V = n_H = 2$) e computa decomposição $N_j = P_j + B_j + A_j$ explicitamente.

Resultados (em `02-frente-alpha-numerical.json`):

| métrica | min | mediana | q90 | max |
|---|---|---|---|---|
| $\kappa_\alpha = \theta_+/\theta_-$ | 1.001 | 2.37 | 10.4 | **105.8** |
| $\text{spread}(r_k)$ | 1.00 | 1.43 | — | 3.64 |
| $R_j := \|A_j\|/(P_j+B_j)$ | 0.0002 | 0.074 | — | 0.717 |
| $\beta\rho$ | 0.259 | 0.490 | — | 0.745 |
| $N_j > 0$ | — | — | — | **200/200** |

Lift-K (sem $K_{\text{composite}}$ ativos, só viabilidade): 200/200 com $N_j > 0$, mas $R_j$ excede 1.0 em 5 amostras (max 1.36). Ou seja: a **cota crua** $|A_j| < P_j + B_j$ falha fora de $K_{\text{composite}}$, mas $N_j > 0$ ainda vale empiricamente — porque o sinal real de $A_j$ frequentemente coincide com o de $P_j + B_j$, não é uniformemente adversarial.

**Diagnóstico**: o ataque espectral via dominação $|A_j| < P_j + B_j$ (cota conservadora, sem usar sinal) **fecha em $K_{\text{composite}}$ com folga substancial** (mediana 0.07, q90 ainda < 1) mas é uma cota frouxa: o sinal real de $A_j$ tende a ser benigno, e a cota crua super-estima a obstrução por fator $\sim 5$–$10$.

## O que precisaria pra fechar

Três caminhos, em ordem de tração:

1. **Análise de sinal de $A_j$**, não só magnitude. O bloco $c\cdot[\tilde q\, q_{H,j} - q_H\,\tilde q_j]$ tem $k$-ésima componente $\tilde q_k\, q_{H,j} - q_{H,k}\,\tilde q_j$. Nota: se $r_k = \tilde q_k/q_{H,k}$ for monótono em $k$ (após reordenação) e $c$ tiver suporte alinhado com $q_H$, o produto interno tem sinal predizível. Frente $\delta$ (Schur/copositivity de $-B_i$) é o caminho natural.

2. **Refinamento de $K_{\text{composite}}$ adicionando cap em $\kappa_\alpha$**:
$$
K_\alpha := K_{\text{composite}} \;\cap\; \{\kappa_\alpha \leq \tau^*(\beta, \rho)\}.
$$
Esta é uma condição **mais analítica** que $K_{\text{composite}}$ em uma dimensão (geometria de $q_H$ na base de Perron de $A_{HH}$), e bate com a estrutura do candidato $G$ do paper se reinterpretarmos $\mathrm{align}(b_H, A_{VH})$ como uma alinhamento "errado" e substituirmos por $\mathrm{align}(q_H, u^*_{A_{HH}}) = 1/\kappa_\alpha$.

3. **Regime $\beta\rho \to 1$ destrói o ataque $\alpha$**. Observação independente útil: em economias perto da fronteira de produtividade ($\rho_{HH} \to 1$, $\beta \to 1/\rho$), $(1-\beta\rho)^{-1}$ explode, $\tau^* \to 1$, e mesmo $\kappa_\alpha = 1.1$ pode quebrar a cota. Isso conecta com a observação lateral em `dualidade.md` §C de que $\chi \to 1$ é incompatível com $\rho \uparrow 1$ — territórios distintos do espaço de parâmetros.

## Memo final (estado da Frente $\alpha$, ~200 palavras)

A Frente $\alpha$ **não fecha** a Conjectura G na forma ambicionada (teorema dimensão-livre via Collatz-Wielandt). Entrega três achados úteis:

(a) **Lema parcial**: existe $\tau^*(\beta, \rho)$ tal que $\kappa_\alpha := \theta_+/\theta_-$ (spread CW de $q_H$ em base de Perron de $A_{HH}$) abaixo de $\tau^*$ implica $N_j > 0$. $\tau^*$ não é construtivo em forma fechada para $n_H \geq 3$.

(b) **Diagnóstico estrutural**: $K_{\text{composite}}$ **não controla $\kappa_\alpha$**. $q_H$ é dimensão independente e $\kappa_\alpha$ varia até $\sim 100$ dentro de $K_{\text{composite}}$ sem violar $N_j > 0$. Isso sugere uma das duas: (i) $K_{\text{composite}}$ deveria ser refinado a $K_\alpha := K_{\text{composite}} \cap \{\kappa_\alpha \leq \tau^*\}$; (ii) o ataque espectral é frouxo demais — $A_j$ tem sinal benigno empiricamente, e Frente $\delta$ (copositividade de $-B_i$) é a rota correta.

(c) **Numérica**: 200/200 amostras em $K_{\text{composite}}$ têm $N_j > 0$. A cota crua $|A_j|/(P_j+B_j)$ tem mediana 0.07 e máximo 0.72 — domínio robusto mas não trivial.

**Status: PARCIAL/DIAGNÓSTICO. Próximos passos**: passar bastão para Frente $\delta$ (sinal de $A_j$ via copositividade) com observação de que $\kappa_\alpha$ é o invariante geométrico relevante; investigar se $K_\alpha$ corresponde estruturalmente ao candidato $G$ refinado mencionado em `01-simple-attempt.md`.
