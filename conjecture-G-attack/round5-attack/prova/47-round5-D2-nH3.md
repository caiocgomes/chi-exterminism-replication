# Round 5, atk-prova — $D_2 > 0$ em $n_V = 1$, $n_H \geq 3$ (T7): busca dirigida + causa-raiz da morte da rota $b \perp v^{\top}$

Data: 2026-08-16. Script: `47-round5-D2-nH3-search.py` (resultados em
`47-round5-D2-nH3-results.json`). Fecha o item T7 do ledger com evidência
dirigida e documenta a causa-raiz da inviabilidade da rota (b) do memo 46.

## 1. Estado do alvo

Teorema fechado para $n_V = 1$, $n_H \in \{1, 2\}$ e $A_{HH} = 0$ (memo 43:
rota do adjunto, $D_2 = gE/\det(M)$, $E \geq 1-(1+r_H)\rho(A_{HH}) > 0$).
Em $n_H \geq 3$ a 2-forma vira $n_H$-forma e a rota do adjunto não
generaliza direto; o caminho do coord é a fatoração
$D_2/g = u_1 + \varepsilon(1+r_H)\det[(p_H S_B; A_{VH}S_B)](b, m)$ com o
duplo numéraire ($p_H b = 1 = \varepsilon p_H m$). Este memo: evidência
computacional dirigida em $n_H \in \{3, 4\}$.

## 2. Amostragem e famílias

- Família near-boundary (receita do script 45): $\rho(A_{HH}) \in [0.5, 0.95]$,
  acoplamento assimétrico ($A_{VH}$ até 30x), cesta concentrada, $l_H$
  assimétrico.
- Família boundary-consistent: $\rho \in [0.7, 0.98]$ com $l_H$, $b_{min}$ E
  $c\cdot\eta_c$ escalados por $s = 0.3(1-\rho)/(l_0 b_0 + c_0)$ — sem a
  escala, o numéraire $p_H(0)\cdot b \sim (l\cdot b + c)/(1-\rho)$ estoura
  ($f(0) > 0$ mata a viabilidade; verificado no diagnóstico).
- Família rank-1 Perron: $A_{HH} = \rho\cdot uv^{\top}/(v^{\top}u) +$ ruído
  pequeno, $\rho \in [0.8, 0.985]$ — concentra a fronteira numa direção.
- 30.000 tentativas por dimensão, $\varepsilon \in \{0.10, 0.15, 0.20\}$.

## 3. Resultados

| $n_H$ | equilíbrios viáveis | com $D_2 \leq 0$ | min $D_2/g$ |
|---|---|---|---|
| 3 (script 45 + 47) | 161 (65 + 96) | **0** | 2.82 |
| 4 (47, famílias dirigidas) | 6 (1 + 5) | **0** | 5.07 |

Cobertura: famílias com $\rho(A_{HH})$ até 0.95-0.985 (as rank-1 Perron
atingem $\rho(\hat B)$ perto de 1), assimetrias de acoplamento e cestas
concentradas. O mínimo observado $D_2/g = 2.82$ fica longe de zero — coerente
com a estrutura da cota do memo 43 (o termo dominante $u_1 = p_H S_B b$ é
positivo e o termo de cruzamento é $O(\varepsilon(1+r_H))$ vezes um Gram).

## 4. Diagnóstico da inviabilidade near-boundary em $n_H = 4$

A região near-boundary em $n_H = 4$ é um **filete**: os gates do solver
matam quase tudo — (i) o numéraire $f(0) = p_H(0)\cdot b - 1 > 0$ (com
$l_H$, $b$ fixos, $(I-A_{HH})^{-1} \sim 1/(1-\rho)$ estoura); (ii) mesmo com
a escala boundary-consistent, $q_H = (I-\tilde B)^{-1}b$ ganha entradas
negativas ($\rho(\tilde B)$ perto de 1). A família rank-1 Perron contorna e
produz 5 equilíbrios viáveis, todos com $D_2 > 0$ (min 5.07). A cobertura
numérica em $n_H \geq 4$ near-boundary permanece fina — o resultado é
"nenhum falsificador encontrado em 167 equilíbrios $n_H \geq 3$", não uma
certificação.

## 5. Causa-raiz da morte da rota $b \perp v^{\top}$ (memo 46, sec. 3.3)

No ponto $t = 0.9$ (cesta 90% ortogonal ao Perron esquerdo de $\hat B$):
o sistema de preços tem solução (grid em $r_H$: 1 cruzamento de
$f(r_H) = p_H b - 1$; na raiz, $p_H \geq 0$, $p_V \geq 0$, $q_H \geq 0$,
$\rho(\tilde B) = 0.933$, residual $5.7\times10^{-13}$, numéraires OK) —
**mas $\Sigma_V = -0.0419 < 0$** ($\chi = -0.053$): o setor V perde dinheiro
no ponto, fora do domínio econômico (gate $\chi \in (0,1)$ de todo o
ataque). O solver não retorna esse ponto porque o fixed point externo
$p_V \leftrightarrow p_H$ diverge na vizinhança (bracket do V-block falha em
iterações transientes; `max_outer=500` não resolve). Conclusão: a rota (b)
**não atinge $v^{\top}b = 0$ dentro do domínio** — e em todo o trecho viável
ela melhora $\rho_s$ (memo 46). Não é ameaça a Lemma B.

## 6. Peça nova (2026-08-18): rota profunda em $n_H = 3$ — cancelamento de $O(\delta^{-3})$ verificado

A rota do memo 46 ($l_H \to s\cdot l_H$, $n_V = 1$) roda em $n_H = 3$ com a
receita deste script: numa economia $n_H = 3$ viável ($\rho(A_{HH}) = 0.772$,
$\chi_0 = 0.018$), $s \in [1, 0.001]$:

| $s$ | $\delta$ | $\delta\cdot D_2$ | $D_2$ | margem | $\rho_s$ | $r_H$ |
|---|---|---|---|---|---|---|
| 1.0 | 3.292e-3 | 0.083 | 25.1 | 1.5724 | +9.88 | 0.1923 |
| 0.01 | 3.311e-5 | 0.083 | 2500.7 | 1.5080 | +17.02 | 0.1959 |
| 0.001 | 3.311e-6 | 0.083 | 25005.8 | 1.5074 | +17.13 | 0.1959 |

- **$\delta = 0.00329\cdot s$ linear**; $\delta\cdot D_2 \to 0.0828$ constante
  (3 algarismos em 4 décadas de $s$) — $D_2 \sim \delta^{-1} > 0$ na fronteira,
  **qualquer $n_H$** (o limite fechado do memo 46 é dimension-free).
- **Cancelamento $O(\delta^{-3})$ confirmado em $n_H=3$**: o termo de
  cruzamento $\tilde D_2/g - u_1 = +6929$ (grande) com $\delta\cdot(\tilde
  D_2/g - u_1) = 0.023 = O(1)$ — as potências $\delta^{-2}$, $\delta^{-3}$ do
  Gram somem exatamente (no limite rank-1, linhas de $S_B$ colineares a
  $v^{\top}$ matam $\delta^{-3}$ e $\delta^{-2}$ do determinante).
- **Fator de cauda em $n \geq 3$**: $\delta\cdot D_2 = 0.0828$ vs $ge = 0.0810$
  (2.2%; em $n_H=2$ o acordo era 0.08%). A cauda espectral (direções
  não-Perron de $S_B$) contribui ao coeficiente líder de $D_2$ em $n \geq 3$ —
  fator $O(1)$ positivo, não muda a positividade. A identidade do Perron
  esquerdo (memo 46 sec. 4.5.1) é exata em $n_H=3$ ($1\times10^{-15}$); a
  forma de gap da margem dá $|\Delta_{\text{amp}}|/T = 0.0017$ no ponto
  profundo (margem observada 1.5074, $\rho_s = +17$ — termo de perigo
  POSITIVO aqui, sem ameaça).

**Consequência para T7:** a positividade near-boundary de $D_2$ em $n_H \geq 3$
ganha a peça assintótica: $D_2 \sim \delta^{-1}\cdot c$ com $c > 0$ (verificado
$c = 0.0828 \approx ge$). O que resta para o teorema é o **volume** (fora da
vizinhança da fronteira): a fatoração de Gram do coord com o duplo numéraire.

**Fechamento da anomalia "Btil.M − I = 2.84" (diagnóstico `51a-...-diag.py`):**
o check original estava mal posto, não é resíduo. De $\tilde M =
(I-\tilde B)^{-1}$ vale $\tilde B\tilde M = \tilde M - I$, logo
$\tilde B\tilde M - I = \tilde M - 2I \neq 0$ trivialmente, com magnitude da
ordem de $\|\tilde M\|$ (amplificação do resolvente). O resíduo correto é
$(I-\tilde B)\tilde M - I = 2.2\times10^{-16}$ (zero de máquina) em todos os
pontos da rota profunda; $\tilde M$ do dicionário bate com
$\text{solve}(I-\tilde B, I)$ a 0.0; a L-identity segue a $10^{-15}$. Nenhuma
identidade derivada é afetada. Verificado também numa economia fresca
(ρ(A_HH) = 0.735, χ = 0.13): δ·D₂ constante 0.2949 em 3 décadas de $s$, D₂ ~
δ⁻¹ = 3.9×10⁴, margem +2.71 — mesma estrutura do memo com constantes
diferentes.

## 6b. Estado e pendência

- $D_2 > 0$ em $n_V = 1$, $n_H \geq 3$: **consistente com toda a evidência**
  (0 violações em 167 equilíbrios dirigidos; mínimo $D_2/g = 2.82$; fronteira
  via rota profunda $n_H=3$: $D_2 \sim \delta^{-1}\cdot 0.083 > 0$). A prova
  estrutural permanece aberta — o caminho do coord (fatoração de Gram +
  duplo numéraire, com o cancelamento assintótico de $O(\delta^{-3})$ agora
  verificado também em $n_H = 3$) é o ataque natural; a peça nova fecha o
  lado near-boundary.
- Para um futuro round: sampler mais inteligente para $n_H \geq 4$
  near-boundary (a família rank-1 Perron é o caminho; o filete de
  viabilidade é informação, não ruído — economias lá são measure-tiny).

## 7. Arquivos

- `47-round5-D2-nH3-search.py` + `47-round5-D2-nH3-results.json`.
- Base: memo 43 (teorema $n_H = 2$), script 45 (famílias $n_V = 1$), memo 46 (rota (b)).
