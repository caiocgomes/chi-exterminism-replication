# r5-02 — Cancelamento de Perron: $r_V/(1+r_V)\,p_V\,(I-A_{VV})^{-1} = p_V$ e a estrutura exata do resíduo

**Frente:** atk-simbolico (round 5)
**Script:** `r5-02-perron-cancellation.py`
**Resultado:** **GATE PASS** (`GATE_PASS: true`, runtime 1071 s)
**Convenção:** F1 canônica sem fator extra no RHS; $\eta$ e $\varepsilon$ livres
(aqui o testador não restringe a $\eta=0$ — o claim é sobre a álgebra do
bloco $V$, não sobre a banda round-4).

---

## Claim testado

O cancelamento espectral descoberto na Frente A do ataque à Conjectura G
(2026-05-04, `canal_b_cancelamento_espectral_epsilon0.md`):

$$ \frac{r_V}{1+r_V}\,p_V\,(I - A_{VV})^{-1} = p_V \qquad \text{em } \epsilon = 0, \eta = 0 . $$

Isso porque, nesse regime, $p_V$ é o autovetor de Perron de $A_{VV}$ (com
$r_V = 1/\rho(A_{VV}) - 1$), e $(I-A_{VV})^{-1}$ age como multiplicador
$1/(1-\rho) = (1+r_V)/r_V$ sobre a direção de Perron.

## Método e resultados

- **C0 (simplificação algébrica, $n \in \{2,3\}$):** com $A_{VV}$ literal
  simétrica de bloco, a identidade
  $r_V/(1+r_V) \cdot W_V \cdot p_V - p_V = 0$ reduz a **zero simbolicamente**
  (`sp.cancel`), para $n=2$ e $n=3$. Exata, sem termo de erro.
- **C1C2 (resíduo geral, $n \in \{2,3\}$):** para $(\eta,\varepsilon)$
  genéricos o cancelamento **não** é exato; o resíduo tem a forma fechada

  $$ p_V - \frac{r_V}{1+r_V}\,p_V\,W_V = -\frac{\eta\,\tilde l_V + \varepsilon\, p_H\,\tilde A_{HV}}{1+r_V}\,W_V , $$

  verificada simbolicamente (diferença entre os dois lados $\equiv 0$) para
  todos os $\eta, \varepsilon$ — inclusive fora da banda round-4. Ou seja: o
  termo de erro do cancelamento é **linear em $(\eta, \varepsilon)$** com
  coeficiente $-(1+r_V)^{-1} W_V$ atuando sobre o termo de fonte. Em $\eta=0$
  (banda round-4), o resíduo é $\frac{-\varepsilon}{1+r_V}\,p_H\,\tilde A_{HV} W_V$
  — de ordem $\varepsilon$, e **cresce com $\rho(A_{VV})$** via $W_V$: é esse
  o germe algébrico do Canal B.
- **C3 (identidade de operadores):** a forma matricial ingênua
  $\frac{r_V}{1+r_V} W_V = I$ é **falsa** ($\| \frac{r_V}{1+r_V} W_V - I \|_{\max} = 0.163$);
  a forma correta é a identidade de distributividade
  $R(I-A)W - R(I-(1+r_V)A)W = r_V R A W$, que vale exatamente (n=2 simbólico;
  n=3 o teste reduz ao caso n=2 por bloco). O cancelamento vive na direção de
  Perron, não como igualdade de operadores.
- **Numérico:** 123 economias com $n=2$, $\rho_{VV}$ até 0.999, $\eta, \varepsilon$
  sorteados: pior mismatch entre o lado esquerdo e o lado direito da fórmula
  C1C2: $1.5 \times 10^{-13}$; pior resíduo em $\epsilon=0$:
  $1.5 \times 10^{-13}$.

## Censo do Canal B (regime $\rho(A_{VV}) \to 1$)

| $\rho_{VV}$ | $\varepsilon$ | $n_{viable}/120$ | $W_{max}$ | D4 | D6 |
|---|---|---|---|---|---|
| 0.9 | 0.0 | 38 | 0 | 0 | 1.14 |
| 0.9 | 0.15 | **0** | — | — | — |
| 0.99 | 0.0 | 45 | 0 | 0 | 0.84 |
| 0.99 | 0.15 | **0** | — | — | — |
| 0.999 | 0.0 | 37 | 0 | 0 | 0.87 |
| 0.999 | 0.15 | **0** | — | — | — |

Leitura: na banda round-4 ($\varepsilon \in [0.1, 0.2]$) com
$\rho_{VV} \geq 0.9$, **nenhuma economia é viável** — o colapso de viabilidade
(raiz do numerário negativa ou $\rho(\tilde B) \geq 1$) precede a divergência
da cunha $W$; em $\epsilon = 0$ a cunha é nula em todos os $\rho_{VV}$ e o
resíduo D6 remanescente (0.84–1.14) é o termo $\eta$-livre
$p_V A_{VH} q_H - \eta \tilde l_V q_V$ previsto pelo canto $\epsilon=0$
(ver r5-03 C2). O Canal B não opera em $\epsilon=0$ (cancelamento espectral
exato) e, em $\epsilon>0$ na banda, ele mata a economia antes de produzir
equilíbrio com cunha divergente.

## Expressões de resíduo (TERMO-DE-ERRO)

1. $\epsilon=0, \eta=0$: resíduo **nulo** (identidade exata, direção de
   Perron).
2. $(\eta,\varepsilon)$ gerais:

   $$ \mathcal{R} := p_V - \frac{r_V}{1+r_V}\,p_V\,W_V = -\frac{\eta\,\tilde l_V + \varepsilon\,p_H\,\tilde A_{HV}}{1+r_V}\,W_V . $$

   Em $\eta=0$: $\mathcal{R} = -\dfrac{\varepsilon}{1+r_V}\,p_H \tilde A_{HV} W_V$,
   $\|\mathcal{R}\| \sim \varepsilon \cdot (1-\rho_{VV})^{-1}$.

## Convenção e escopo

F1 canônica; numeraire $p_V \cdot e = 1$. Fora de escopo: $n>3$ simbólico
(bloco), $\eta$ arbitrário (a banda round-4 usa $\eta=0$).

## Veredito

**PASS.** O cancelamento é exato no regime $\epsilon=\eta=0$; para fora dele o
resíduo é de primeira ordem em $(\eta,\varepsilon)$ com a forma fechada acima —
não há termo de ordem superior. A interpretação econômica: a divergência do
Canal B requer $\varepsilon>0$; em $\varepsilon=0$ ela é cancelada
espectralmente, confirmando a memória `canal_b_cancelamento_espectral_epsilon0.md`.
