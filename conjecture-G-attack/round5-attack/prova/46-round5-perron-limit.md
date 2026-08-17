# Round 5, atk-prova — Limite de Perron da margem de Lemma B: saturação estrutural (Targets A/B/C da rota de dominância)

Data: 2026-08-16. Script: `46-round5-perron-limit.py` (resultados em
`46-round5-perron-limit-results.json`). Economia base: a $\Delta = -10.35$
do memo 38 (mesma do memo 44; ponto refinado reproduzido exatamente, sec. 6).

## 1. Pergunta

O coord pediu (Target C) verificar se o mínimo da **margem completa**
(margem $= \tilde T + \Omega_\eta + v\Delta/D_2$, não $\Delta$ isolado) tem
comportamento estrutural melhor. A saturação observada no sweep do memo 44
($\rho_s := v\Delta/(D_2(\tilde T+\Omega_\eta)) \to -0.11$ sem cruzar $-1$)
ficou sem explicação. Aqui: atacar a fronteira de Perron
$\delta := 1 - (1+r_H)\rho(\hat B) \to 0$ por rotas dirigidas, medir os
limites e validar a predição assintótica rank-1.

## 2. Análise de escala: duas rotas de escape

Com $S_B \approx \delta^{-1} \Pi$, $\Pi = uv^{\top}/(v^{\top}u)$ (u direito,
$v^{\top}$ esquerdo de $\hat B$) e os DOIS numéraires (F3: $p_H b = 1$;
F4: $\varepsilon p_H m = 1$), a escala dos objetos de Lemma B na fronteira:

- $u_1 = p_H S_B b \sim \delta^{-2}(lu)(v^{\top}b)$, $\text{phm} \sim \delta^{-2}(lu)(v^{\top}m)$
  com $(lu)(v^{\top}b) \sim \delta$ e $(lu)(v^{\top}m) \sim \delta$ (os numéraires
  impõem as duas igualdades) $\Rightarrow u_1 \sim \text{phm} \sim \delta^{-1}$;
- $s_b = A_{VH}S_B b \sim (A_{VH}u)(v^{\top}b)/(\delta v^{\top}u) = O(1)$
  (o numéraire cancela o $\delta^{-1}$), análogo $s_m = O(1)$ $\Rightarrow$
  $\kappa = O(1)$, $u_2 = O(1)$;
- $D_2 = u_1\kappa - t\,u_2\,\varepsilon\,\text{phm} \sim \delta^{-1}$ (as duas
  partes $O(\delta^{-3})$ cancelam exatamente — mesmo cancelamento da prova
  $n_H=2$ do memo 43, agora assintótico);
- $\Omega_b = p_H S_B W\tilde M b \sim \delta^{-2}(lu)(v^{\top}W\tilde M b)$:
  o $O(\delta^{-2})$ SÓ sobrevive se $(lu) = O(1)$ — a rota (b);
- $\tilde T = l_H\tilde M\eta_c = O(1)$, $\Omega_\eta \sim \delta^{-1}(lu)(v^{\top}W\tilde M\eta_c)$.

**Rota (a)** — $l_H \to 0$ ($lu \to 0$): $\tilde T \to 0$, $\Omega_\eta \to$
constante finita, $\Delta \sim \delta^{-1}$ (termo $(lu)$ do numerador cai
junto), $D_2 \sim \delta^{-1}$ $\Rightarrow$ razão $\Delta/D_2 \to$
**constante finita**; $\rho_s \to v\Delta/(D_2\Omega_\eta)$ — saturação.

**Rota (b)** — $v^{\top}b \to 0$ (cesta quase ortogonal ao Perron esquerdo):
aí $\Omega_b \sim \delta^{-2}$ contra $D_2 \sim \delta^{-1}$ $\Rightarrow$
$\Delta/D_2 \to -\infty$ — potencialmente fatal. Mas $b \perp v^{\top}$ exige
ajuste fino da cesta, e o numéraire F3 com $v^{\top}b \to 0$ muda a
mecânica do equilíbrio (a resolução deixa de divergir na direção $v^{\top}$).

A pergunta numérica: qual rota o equilíbrio realmente permite?

## 3. Resultados

### 3.1 Sweep $\lambda \cdot A_{HH}$ (replica o memo 44, agora com dados de Perron)

$\delta$ **satura em 0.038** e o equilíbrio **não morre** em $\lambda = 1$
(resolve até $\lambda = 1.003$ — o memo 44 reportava infeasibility a partir
de $\lambda > 1$; com o sweep mais fino vê-se que o problema era a
resolução do fixed point, não a existência). $\rho_s$: $-0.0896 \to -0.1108$
monótono, margem cresce (0.45 → 2.33). O limite da rota $\lambda$ é
inacessível: $\delta$ estagna em 0.038 porque o numéraire F3 com $l_H$, $b$
fixos impede $(1+r_H)\rho(\hat B) \to 1$ (a análise da sec. 2 exige
$(lu)(v^{\top}b) \sim \delta$ — com $l_H$, $b$ fixos, o equilíbrio recusa a
fronteira).

### 3.2 Rota (a): $l_H \to s\cdot l_H$ — A FRONTEIRA É ATINGIDA, LINEARMENTE

| $s$ | $\delta$ | $\rho_s$ | margem | $D_2$ | $\Delta$ | $\tilde T$ | $\Omega_\eta$ |
|---|---|---|---|---|---|---|---|
| 1.0 | 3.845e-2 | -0.1106 | 2.2429 | 124.71 | -10.35 | 1.9613 | 0.5605 |
| 0.2 | 7.543e-3 | -0.2797 | 0.7025 | 647.98 | -52.43 | 0.3923 | 0.5830 |
| 0.05 | 1.878e-3 | -0.3960 | 0.4140 | 2611.97 | -210.12 | 0.0981 | 0.5874 |
| 0.01 | 3.752e-4 | -0.4456 | 0.3372 | 13087.04 | -1051.09 | 0.0196 | 0.5886 |
| 0.002 | 7.503e-5 | -0.4571 | 0.3218 | 65462.47 | -5255.93 | 0.0039 | 0.5888 |
| 0.001 | 3.751e-5 | **-0.4586** | **0.3199** | 130931.76 | -10511.99 | 0.0020 | 0.5889 |
| 0.0005 | 1.876e-5 | -0.4594 | 0.3189 | 261870.3 | -21024.1 | 0.0010 | 0.5889 |
| 0.0002 | 7.503e-6 | -0.4598 | 0.3183 | 654686.1 | -52560.4 | 0.0004 | 0.5889 |

- **$\delta = 0.03751\cdot s$ exato** (linear até 4 algarismos) — a rota (a)
  atinge a fronteira de Perron em linha reta no espaço de parâmetros.
- **Escalas confirmam a sec. 2**: $\delta\cdot D_2 \to 4.91$ e
  $\delta\cdot|\Delta| \to 0.395$ (constantes) $\Rightarrow$
  $\Delta \sim D_2 \sim \delta^{-1}$, **razão $\Delta/D_2 \to -0.0803$ finita**.
- $\tilde T \to 0$ (colapso da base), $\Omega_\eta \to 0.5889$, $v \to 3.3748$.
- **Limites**: $\rho_s \to -0.459 > -1$ e **margem $\to +0.318 > 0$**
  (margem $= \Omega_\eta + v\Delta/D_2 = 0.5889 - 0.2710$). Lemma B sobrevive
  à fronteira com folga estrita.

### 3.3 Rota (b): $b \to \perp v^{\top}$ — INÓCUA, e morre antes do limite

| $t$ (fração $\perp$) | $\delta$ | $\rho_s$ | $v^{\top}b$ | $\Delta$ |
|---|---|---|---|---|
| 0.0 | 0.0385 | -0.1106 | 0.1347 | -10.37 |
| 0.3 | 0.0318 | -0.1101 | 0.1094 | -7.93 |
| 0.6 | 0.0234 | **-0.0840** | 0.0785 | -3.92 |
| ≥ 0.9 | NAO SOLVE | | | |

A ortogonalização **melhora** $\rho_s$ (o mecanismo $\Omega_b$ perde a
amplificação de fronteira quando $v^{\top}b$ cai). Em $t \geq 0.9$ o sistema
não resolve: causa-raiz em `47-round5-D2-nH3-search.py` — na raiz do sistema
de preços existe solução (gates de positividade, resolventes e residual
todos OK), mas **$\Sigma_V = -0.0419 < 0$** (V perde dinheiro,
$\chi = -0.053 \notin (0,1)$) — a rota (b) **sai do domínio econômico**
(gate $\chi \in (0,1)$ usado em todo o ataque) antes de chegar a
$v^{\top}b = 0$. Não é uma fronteira estrutural de Lemma B.

### 3.4 Rota $\eta_c \to 0$ — margem $\to 0^{+}$, infimum não atingido

| $t$ | $\rho_s$ | margem | $\tilde T$ | $\Omega_\eta$ | $v$ |
|---|---|---|---|---|---|
| 1.0 | -0.1106 | 2.2429 | 1.9613 | 0.5605 | 3.3601 |
| 0.1 | -0.0516 | 0.2545 | 0.1961 | 0.0722 | 0.6425 |
| 0.01 | -0.0225 | 0.0263 | 0.0196 | 0.0073 | 0.0707 |
| 0.001 | **-0.0190** | **0.0026** | 0.0020 | 0.0007 | 0.0071 |

margem $/t \to 2.6 > 0$ (o bracket assintótico
$\tilde T + \Omega_\eta + v\Delta/D_2$ por unidade de $t$ é positivo).
$\rho_s \to -0.019$ — dominância trivial. A margem completa tem **ínfimo 0
não atingido** (o domínio exclui $\eta_c = 0$, que degenera a direção de
pressão $c$). Estritamente positiva no interior — exatamente o que Lemma B
exige.

## 4. Validação da predição rank-1 (ansatz $S_B \approx \delta^{-1}\Pi$)

| ponto | $\rho_s$ real | $\rho_s$ pred | $\Delta$ real/pred | $D_2$ real/pred |
|---|---|---|---|---|
| $\lambda=1.0$ ($\delta=3.8$e-2) | -0.1106 | -0.1043 | -10.35/-17.20 | 124.71/207.50 |
| $s=0.2$ ($\delta=7.5$e-3) | -0.2797 | -0.2750 | -52.4/-86.9 | 648/1081 |
| $s=0.01$ ($\delta=3.8$e-4) | -0.4456 | -0.4425 | -1051/-1742 | 13087/21832 |
| $s=0.001$ ($\delta=3.8$e-5) | -0.4586 | -0.4556 | -10512/-17423 | 130932/218425 |

- $\Delta$ e $D_2$ individuais superestimados por fator **constante 1.668**
  (a cauda espectral fora do modo de Perron de $S_B$), independente de
  $\delta$ — **cancela na razão**.
- $\rho_s$ predito converge: erro 5.7% em $\delta = 3.8$e-2 → **0.65% em
  $\delta = 3.8$e-5** (sistematicamente subestimado em módulo; limite real
  $\approx -0.460 \pm 0.002$).
- Consequência: a fórmula de limite estrutural (Target A) pode ser derivada
  dos dados de Perron de $(\hat B, A_{HH}, \tilde A_{HV}, A_{VH}, W, \tilde M,
  l_H, b, \eta_c)$ — o problema na fronteira é **finito-dimensional**:
  mostrar $\Delta_\infty/D_{2\infty} \geq -\Omega_{\eta\infty}/v_\infty$
  para todo dado admissível, com os objetos $\infty$ dados pela substituição
  do ansatz (fator comum $1/\delta^2$ cancelado).

## 4.5 Limite fechado (lema de fronteira) — fórmulas exatas dos dados de Perron

Combinando o ansatz com os DOIS numéraires no limite $l_H \to 0$ ($lu \sim \delta$,
que mata as divergências $O(\delta^{-2})$ de $\Omega_b$, $\text{phm}$; e o
cancelamento $O(\delta^{-3})$ de $D_2$, sec. 2), o limite é **fechado**:

$$\delta\cdot D_2 \to g\cdot e, \qquad
\delta\cdot\Omega_b \to \frac{v^{\top}W\tilde M b}{v^{\top}b}, \qquad
\delta\cdot\text{phm} \to \frac{v^{\top}m}{v^{\top}b},$$
$$v \to \frac{v^{\top}\eta_c}{v^{\top}b}, \qquad
\Omega_\eta \to \frac{v^{\top}W\tilde M\eta_c}{v^{\top}b},$$
$$\frac{\Delta}{D_2} \to \frac{\varepsilon(v^{\top}m)(gA_{VH}\tilde M b) - (g\cdot e)(v^{\top}W\tilde M b)}
{(g\cdot e)(v^{\top}b)}.$$

Verificação na economia do memo 38 (rota $l_H \to 0$, $\delta = 3.75\times10^{-5}$):

| objeto | observado | predição | erro |
|---|---|---|---|
| $\delta\cdot D_2$ | 4.912 | $ge = 4.916$ | 0.08% |
| $\delta\cdot\Omega_b$ | 0.1749 | $v^{\top}W\tilde M b/v^{\top}b = 0.1749$ | < 0.01% |
| $\delta\cdot\text{phm}$ | 6.6663 | 6.6668 | 0.008% |
| $v$ | 3.3748 | 3.3748 | < 0.01% |
| $\Omega_\eta$ | 0.5889 | 0.5889 | < 0.01% |
| $\Delta/D_2$ | -0.08029 | -0.07977 | 0.65% (erro residual do ansatz; converge com $\delta$) |

(O erro de 0.65% no $\Delta/D_2$ é o mesmo do rank-1 na sec. 4 — o fator
espectral 1.668 cancela na razão; os limites exatos são os da tabela.)

**Consequência — a dominância de fronteira (Target A) é uma desigualdade
finito-dimensional explícita:**

$$\text{margem}_\infty \cdot (g\cdot e)(v^{\top}b)^2 =
(g\cdot e)(v^{\top}b)(v^{\top}W\tilde M\eta_c)
+ (v^{\top}\eta_c)\big[\varepsilon(v^{\top}m)(gA_{VH}\tilde M b)
- (g\cdot e)(v^{\top}W\tilde M b)\big] > 0,$$

com $u$, $v^{\top}$ = vetores de Perron (direito/esquerdo) de $\hat B$ no
raio espectral, e os demais objetos avaliados no equilíbrio limite. Tudo que
resta para fechar a dominância: provar esta desigualdade para todo dado
admissível (trabalho em aberto; as estruturas que parecem relevantes:
$R_V - W_V = r_V W_V A_{VV} R_V$, $p_V = \varepsilon p_H\tilde A_{HV}R_V$,
$ge > 0$). A numérica valida o formalismo em todas as rotas (sec. 3).

### 4.5.1 Redução Wronskiana — a desigualdade fecha em dois termos exatos

Defina $L(x) := v^{\top}\tilde A_{HV}(R_V - W_V)A_{VH}\tilde M x$ (o funcional
que entra em $\Omega_\eta$, $\Omega_b$). Como $v^{\top}$ é Perron esquerdo de
$\hat B$ ($v^{\top}\hat B = \rho v^{\top}$) e $W = \hat B - \tilde B$ com
$\tilde B\tilde M = \tilde M - I$, vale a **identidade do Perron esquerdo**,
exata em TODO equilíbrio (não só na fronteira):

$$\varepsilon\, L(x) = v^{\top}W\tilde M x
= \rho\, v^{\top}\tilde M x - v^{\top}\tilde B\tilde M x
= v^{\top}x - (1-\rho)\, v^{\top}\tilde M x, \qquad \rho := \rho(\hat B).$$

Verificação: 6 dígitos nas duas sondas ($x = \eta_c$, $x = b$), $\delta = 3.8\times10^{-5}$.

Substituindo em (★★) e usando $b = b_{min} + c\,\eta_c$ ($c = \pi_H\alpha_H$),
os termos em $c$ cancelam **exatamente** e o Wronskiano colapsa:

$$\text{margem}_\infty = \frac{\varepsilon\,\hat v\,\hat m\,(gS_b)
- (g\cdot e)(1-\rho)\, W_M}{(g\cdot e)\,\hat b^2}, \qquad
W_M := (v^{\top}\tilde M\eta_c)(v^{\top}b_{min}) - (v^{\top}\eta_c)(v^{\top}\tilde M b_{min}),$$

com $\hat b := v^{\top}b$, $\hat v := v^{\top}\eta_c$,
$\hat m := v^{\top}\tilde A_{HV}R_V e$, $gS_b := (g\,A_{VH}\tilde M b)$,
$g := p_V A_{VV}R_V$, e $1-\rho = \dfrac{r_H + \delta}{1 + r_H}$ (exato).

Dois termos, ambos com interpretação limpa:

- **Termo líder** $\varepsilon\,\hat v\,\hat m\,(gS_b) > 0$ manifestamente
  (todos os fatores > 0: Perron positivo, $\eta_c > 0$, $R_V \geq 0$,
  $A_{VH}\tilde M b > 0$, $g > 0$). É o limite da margem se $W_M = 0$.
- **Correção** $-(g\cdot e)(1-\rho)W_M$: sinal = sinal de $-W_M$; suprimida
  por $1-\rho \approx r_H/(1+r_H)$ (a taxa de lucro do setor H no limite).
  O Wronskiano $W_M$ **não depende de $c$** — só da geometria de
  $(b_{min}, \eta_c)$ sob os funcionais $(v^{\top}, v^{\top}\tilde M)$.

Na economia do memo 38 (rota $l_H \to 0$, $s = 0.001$): $W = -1.56\times10^{-4}$
($W_M = +4.22\times10^{-4}$, $1-\rho = 0.0556$), termo líder $+0.32098$,
correção $-0.00130$ (0.4% — **não** diverge e não muda de sinal em todo o
sweep $s$; a suspeita original de $O(\delta^{-3})$ cancelado fica confirmada:
a correção é $O(1)$ com o fator $1-\rho$). As duas formas da fórmula
concordam em 6 dígitos (0.319679) e com a margem observada no ponto profundo
(0.319861, diferença $O(\delta)$).

**Probe sobre economias aleatórias (script 48, receita do memo 45, $s = 0.03$):**

| estatística | valor |
|---|---|
| economias com equilíbrio em $s=1$ | 85 / 150 (65 mortas na receita — viabilidade, não do probe) |
| mortas no passo profundo $s = 0.03$ | **2** / 85 |
| razão $R = |\text{correção}|/\text{líder}$ | máx **0.2095**, mediana 0.021, p90 0.0875; nenhuma $\geq 1$ |
| $\text{margem}_\infty$ (fórmula) | mín **+0.0539** (0 com $\leq 0$) |
| $\text{margem}_\infty$ (observada no ponto profundo) | mín +0.0605 (0 com $\leq 0$) |
| sinal de $W_M$ | + em 48, − em 35 (objeto com sinal; ambos ocorrem) |
| drift $\|\text{fórmula} - \text{obs}\|$ | máx 0.085, mediana 0.014 ($O(\delta)$ do ponto finito) |

Pior caso ($R = 0.2095$): $r_H = 0.271$, $1-\rho = 0.214$, $W_M = +6.9\times10^{-3}$,
margem observada $+0.293$ — a correção cresce com $r_H/(1+r_H)$ mas o líder
vence por 5x. **Nenhum falsificador em 83 pontos profundos**; a desigualdade
a provar (não trivial só quando $W_M > 0$) é

$$\varepsilon\,\hat v\,\hat m\,(gS_b) > (g\cdot e)\,\frac{r_H}{1+r_H}\,W_M,$$

finito-dimensional e com folga $\geq 5$x no pior caso empírico. O passo que
falta para prova estrutural: limitar $|W_M|$ (cruzamento de $(b_{min}, \eta_c)$
sob $v^{\top}\tilde M$) contra $\hat v\,\hat m\,gS_b$ — cotas grosseiras por
norma não fecham; a estrutura do problema é o alinhamento de $b_{min}$ com
$\eta_c$ no modo de Perron (observável nos dados: $W_M$ tipicamente
$\sim 10^{-3}\|\hat b\,\hat v\|$).

## 5. Conclusões (Targets A/B/C)

- **Target C (margem como falsificador): confirmado estruturalmente.** O
  mínimo da margem completa é o objeto certo: em TODAS as rotas viáveis ela
  satura estritamente acima de zero. Rotas: $\lambda$-sweep (margem → cresce;
  $\delta$ inacessível), $l_H \to 0$ (margem → +0.318, $\rho_s \to -0.459$),
  $b \perp v^{\top}$ (melhora e sai do domínio via $\Sigma_V < 0$),
  $\eta_c \to 0$ (margem → 0⁺ com bracket +2.6, $\rho_s \to -0.019$).
  **Nenhuma rota viola Lemma B.** A saturação observada no memo 44 não é
  artefato do sampler: é o limite de fronteira.
- **Target B (ponto refinado): caracterizado.** Na base
  ($\delta = 0.03845$, $\rho(\hat B) = 0.9443$): $D_2 = 124.71$ com
  $u_1 = 24.46$, $\kappa = 5.93$, $\text{phm} = 165.0$; o motor do
  $\Delta = -10.35$ é $\text{term\_neg} = -g\cdot e\cdot\Omega_b = -21.92$
  ($\Omega_b = 4.297$, $ge = 5.101$) com $\text{term\_pos} = +11.62$ e
  Gram $\text{exch} = -0.048$ (ordem $\varepsilon^3$, irrelevante). A
  amplificação de $S_B$ (máx 22.8, $\delta^{-1} = 26$) atravessa $u_1$ e
  $\Omega_b$; a margem sobrevive porque $\tilde T + \Omega_\eta = 2.52$
  domina $|v\Delta/D_2| = 0.28$. No limite $l_H \to 0$ a dominância passa
  para $\Omega_\eta = 0.589$ vs $|v\Delta/D_2| = 0.271$.
- **Target A (cota estrutural): reformulado e quase fechado.** A cota
  original ($\tilde T \geq l_H\eta_c$) colapsa na fronteira ($\tilde T \to 0$)
  mas é substituída pela dominância assintótica: no limite, a base é
  $\Omega_\eta = p_H W\tilde M\eta_c$ e a desigualdade a provar é
  $\Delta_\infty/D_{2\infty} \geq -\Omega_{\eta\infty}/v_\infty$ com todos
  os objetos dados pelos dados de Perron (sec. 4). A redução Wronskiana
  (sec. 4.5.1) colapsa a desigualdade em dois termos exatos: líder
  manifestamente positivo $\varepsilon\hat v\hat m(gS_b)$ + correção
  $-(ge)(1-\rho)W_M$ com $1-\rho = r_H/(1+r_H)$ e $W_M$ o Wronskiano de
  $(b_{min}, \eta_c)$ sob $(v^{\top}, v^{\top}\tilde M)$ — a correção é
  $O(1)$, nunca diverge, e no probe sobre 83 economias aleatórias nunca
  passou de 21% do líder (0 falsificadores; folga $\geq 5$x). A
  desigualdade em si permanece aberta como problema de fronteira
  finito-dimensional (limitar $|W_M|$ contra $\hat v\hat m gS_b$), mas a
  estrutura de dominância está fechada: nenhuma rota chega perto de violar
  Lemma B na fronteira **nas famílias dos probes 48/50 (83+16 economias
  dirigidas, 0 falsificadores)**. Escopo declarado (correção 2026-08-18,
  dados do atk-busca): os pontos com geometria custo-$\varepsilon$/cesta
  concentrada (T9, entry 22, entry 144; $\delta \approx 0.002$) violam na
  fronteira — por gap-exceedance ($\Delta_{\text{amp}} > T$), o discriminador
  universal do memo 49 §6; a "folga $\geq 5\times$" é propriedade das
  famílias dos probes, não global.

## 6. Reconciliação com o memo 44 (Target B, números)

A economia é a mesma (χ = 0.4012, r_V = 1.7477, Δ = −10.349, D₂ = 124.71,
term_pos = +11.62, exch = −0.048, term_neg = −21.92, v = 3.360, margem =
2.243, ρ_s = −0.111 — todos batem com o memo 44 a 4 algarismos). **Mas os
auxiliares do memo 44 não fecham com a decomposição exata**: aqui
term_neg = −ge·Ω_b exatamente com ge = 5.101 e Ω_b = 4.297 (u1 = 24.46,
phm = 165.0, T̃ = 1.961, Ω_η = 0.560), enquanto o memo 44 reporta
Ω_b = 80.64, u1 = 33.13, phm = 29.48, T̃ = 1.871, Ω_η = 0.650. Como
term_neg, Δ, D₂, margem e ρ_s são idênticos, os auxiliares do memo 44 vêm
de outro ponto de parâmetros (provável ε ou iteração do sweep) — sinalizado
para o coord; a decomposição deste memo é exata por construção
(verificada: ge·Ω_b = 21.918 = −term_neg).

## 7. Arquivos

- Script/resultados: `46-round5-perron-limit.py`, `46-round5-perron-limit-results.json`.
- Redução Wronskiana + probe: `48-round5-boundary-margin-probe.py`,
  `48-round5-boundary-margin-probe-results.json`.
- Causa-raiz da morte da rota (b): `47-round5-D2-nH3-search.py` (gate_at_crossing).
- Base: memo 44 (status da margem), memo 38 (economia Δ < 0), memo 43 (D₂ teorema).
