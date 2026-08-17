# Frente Obstaculo 1 — Calibracao analitica e empirica de $(C_1, C_2)$ no candidato refatorado $G_{\text{refined}}^{(2),\text{new}}$

**Status: 2026-04-30. Veredicto: LEMA condicional + DIAGNOSTICO de looseness estrutural.** Operator-norm Schur-complement entrega cotas explicitas $(C_1^{\text{theo}}, C_2^{\text{theo}})$ — derivacao fechada via (a) IFT-inverse para $1/(1-\rho(K_b))$ + (b) cost-loop $\mathcal{S}_H$-amplifier. Mas as cotas sao **vacuamente conservadoras**: em sweep full de $194$ economias $K_{\text{composite}}$ aceitas, mediana $C_1^{\text{theo}}/C_1^{\text{emp}} = 46.4\times$ ($q95 = 720\times$) e mediana $C_2^{\text{theo}}/C_2^{\text{emp}} = 1299\times$ ($q95 = 26\,617\times$). **A LEMA tecnicamente vale (operator-norm finito, FP $= 0$ no counterex e em $K_{\text{composite}}$)** mas o classificador resultante e estruturalmente FN-saturated: $G_{\text{refined}}^{(2),\text{new}}(C_1^{\text{theo}}, C_2^{\text{theo}}) > 0$ NUNCA dispara em $K_{\text{composite}}$ tipico (FN $= 100\%$, $194/194$), **portanto a implicacao $G_{\text{refined}}^{(2),\text{new}} > 0 \Rightarrow G_2 > 0$ vale por vacuidade**. Heuristica $(C_1, C_2) = (0.5, 1.0)$ e $99\%$-conservadora ($192/194$ FN). Esta e a forma honesta do que Critic 2 §1 antecipou e do que o advisor reforcou: nao ha $(C_1, C_2)$ universal $O(1)$ que satisfaca simultaneamente (i) $G_{\text{refined}}^{(2),\text{new}} \leq 0$ no counterex Canal B + walks e (ii) $G_{\text{refined}}^{(2),\text{new}} > 0$ na maioria das $K_{\text{composite}}$ tipicas. **Saida: a derivacao via produto-de-normas e a obstrucao estrutural; LEMA tem que ser acompanhada de calibracao empirica diferenciada (per-economia ou per-regime), nao de calibracao universal.**

## 1. Setup e mapeamento da decomposicao

A forma alvo:
$$
G_{\text{refined}}^{(2),\text{new}}(\theta; C_1, C_2) := (1 - \max_h)\chi_0 - \frac{C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h}{1 - \rho(K_b)} - C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h.
$$

A decomposicao $G_2 = G_2^{\text{static}} + \delta_{\text{basket}} + \delta_{\varepsilon} + \text{residual}$ (Frente 10) implica que para $G_{\text{refined}}^{(2),\text{new}} > 0 \Rightarrow G_2 > 0$ valer, basta que cada termo subtrativo controle o respectivo canal:
$$
\frac{C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h}{1 - \rho(K_b)} \;\geq\; \frac{|\delta_{\text{basket}}|}{(1-\max_h)\chi_0}\cdot c_1, \qquad
C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h \;\geq\; \frac{|\delta_{\varepsilon}|}{(1-\max_h)\chi_0}\cdot c_1,
$$
onde $c_1 \approx 0.126$ e a constante de copositivity-gap herdada de Frente 08 (limitacao registrada em §6.1).

A obstrucao operacional para $|\delta_{\text{basket}}|$ e $|\delta_{\varepsilon}|$ vem do bound de Schur-complement em $B_j^{(\text{basket})}$ e $B_j^{(\varepsilon)}$ respectivamente. Cada um se decompoe em uma cadeia IFT (basket) ou uma cadeia $\varepsilon$-loop, que escrevo como produto de operator-norms.

## 2. Derivacao $C_1$ — canal basket (Schur em $B_j^{(\text{basket})}$)

A perturbacao basket entra via fixed-point endogeno $b_H = b_H^{\min} + \pi_H \alpha_H (\Sigma_H/L_H) \eta + \pi_V \alpha_V (\Sigma_V/L_H) \eta$. Aplicando IFT em torno do equilibrio:
$$
\frac{\partial b_H}{\partial c_j} = \left(I - K_b\right)^{-1} \cdot \frac{\partial b_H^{(\text{open})}}{\partial c_j},
$$
onde $K_b := (\pi_H \alpha_H/L_H) \eta\, \nabla_{b_H}\Sigma_H + (\pi_V \alpha_V/L_H)\eta\, \nabla_{b_H}\Sigma_V$ e a matriz IFT do basket fixed-point. Sob a hipotese $\rho(K_b) < 1$ (verificada em $K_{\text{composite}}$ original):
$$
\|(I - K_b)^{-1}\|_2 \leq \frac{1}{1 - \rho(K_b)}.
$$

A derivada open-loop $\partial b_H^{(\text{open})}/\partial c_j$ tem magnitude $\sim (\alpha_H \pi_H/L_H)\,\|\eta\|_2\,\|\nabla_{b_H}\Sigma_H\|_2$, e a derivada $\partial \chi/\partial b_H$ atravessa o produto $\mathcal{S}_H \cdot \|A_{VH}\|_2$ via cost-loop (Frente 10 §C_theoretical):
$$
\|B_j^{(\text{basket})}\|_2 \;\leq\; \frac{(\alpha_H \pi_H/L_H)\,\|\eta\|_2}{1 - \rho(K_b)} \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2.
$$

Identificando os fatores que **ja aparecem** em $G_{\text{refined}}^{(2),\text{new}}$ (a saber: $\pi_H, \max_h, \mathrm{align}, 1/(1-\rho(K_b))$), o residuo factoring fora desses fatores e:
$$
\boxed{\;
C_1^{\text{theo}}(\theta) \;=\; \frac{1}{c_1} \cdot \frac{\alpha_H}{L_H} \cdot \|\eta\|_2 \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2 \cdot \frac{1}{(1-\max_h)\chi_0}.
\;}
$$

**Forma do constante:** caso (c) da pergunta — funcao de $(\rho(A_{HH}), \alpha_H/L_H, \|\eta\|_2)$ + $\|\nabla_b \chi\|_2$ (numericamente estimado) + $\|A_{VH}\|_2$ (primitiva). **Nao e constante universal** porque $\mathcal{S}_H$ depende de $r_H$ endogeno e $\|\nabla_b \chi\|_2$ depende da geometria especifica do equilibrio. Caso (a) e (b) sao rejeitados: nao ha $C_1$ universal nem funcao apenas de $\rho(A_{HH})$.

## 3. Derivacao $C_2$ — canal $\varepsilon$ (Schur em $B_j^{(\varepsilon)}$)

A perturbacao $\varepsilon$ entra atraves da equacao de precos $V$: $p_V (I - (1+r_V)A_{VV}) = \varepsilon\, p_H \tilde A_{HV}$. Para $\varepsilon$ pequeno, IFT da:
$$
\dot p_V|_\varepsilon = \varepsilon\, p_H \tilde A_{HV}\,\mathcal{S}_V^T,
$$
onde $\mathcal{S}_V := (I - (1+r_V)A_{VV})^{-1}$. A derivada $\partial \chi/\partial A_{VH,kj}$ no canal $\varepsilon$ herda essa estrutura, e a magnitude e:
$$
\|B_j^{(\varepsilon)}\|_2 \;\leq\; \varepsilon \cdot \|\tilde A_{HV}\|_2 \cdot \|\mathcal{S}_V\|_2 \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2,
$$
onde $\mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2$ retorna do cost-loop final que conecta de volta a $\chi$.

Identificando fatores em $G_{\text{refined}}^{(2),\text{new}}$ ($\varepsilon, \mathcal{S}_V, \mathrm{align}, \max_h$), o residuo e:
$$
\boxed{\;
C_2^{\text{theo}}(\theta) \;=\; \frac{1}{c_1} \cdot \|\tilde A_{HV}\|_2 \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2 \cdot \frac{1}{(1-\max_h)\chi_0}.
\;}
$$

**Forma do constante:** caso (c). **Critico:** $C_2^{\text{theo}}$ NAO inclui $\mathcal{S}_V$ — esse fator ja foi extraido para a forma explicita. Inclui o cross-coupling $\|\tilde A_{HV}\|_2$ + amplificador $\mathcal{S}_H$ no cost-loop ($H$-side) + $\|A_{VH}\|_2$ + $\|\nabla_b\chi\|_2$.

## 4. Verificacao empirica

### 4.1 Counterex C2.0

Aplicacao da derivacao no counterex canonico (Frente 11, $\rho(A_{VV}) = 0.945$):

| Quantidade | Valor |
|---|---|
| $\rho(A_{VV})$, $\rho(A_{HH})$ | $0.945, 0.589$ |
| $r_V$, $r_H$ | $0.0235, 0.412$ |
| $\mathcal{S}_V$ (operator norm exato) | $30.75$ |
| $\mathcal{S}_V$ (espectral, $1/(1-(1+r_V)\rho_{VV})$) | $30.75$ |
| **Razao $\mathcal{S}_V^{\text{op}}/\mathcal{S}_V^{\text{spec}}$** | **$1.0002$** |
| $\mathcal{S}_H$ | $5.92$ |
| $\rho(K_b)$ | $0.0131$ |
| $\|A_{VH}\|_2$, $\|\tilde A_{HV}\|_2$, $\|\eta\|_2$ | $1.04, 0.32, 1.41$ |
| $\|\nabla_b \chi\|_2$ | $1.04$ |
| $\alpha_H/L_H$ | $0.114$ |
| $\max_h, \chi_0, \mathrm{align}$ | $0.742, 0.431, 0.485$ |
| $(1-\max_h)\chi_0$ | $0.1115$ |
| **$C_1^{\text{theo}}$** | **$73.4$** |
| **$C_2^{\text{theo}}$** | **$146.9$** |
| $G_{\text{refined}}^{(2),\text{new}}$ at $(C_1^{\text{theo}}, C_2^{\text{theo}})$ | $-169.0$ |
| $G_{\text{refined}}^{(2),\text{new}}$ at heuristic $(0.5, 1.0)$ | $-1.04$ |
| $\min_{(k,j)} G_2$ | $-0.0249$ |
| Implicacao at theo: $G_{\text{ref}} > 0 \Rightarrow G_2 > 0$ | **vale (por vacuidade)** |
| Implicacao at heur: idem | **vale (por vacuidade)** |

**Achado pivotal sobre $\mathcal{S}_V$ no counterex:** a razao operator-norm/espectral e $1.0002$ — virtualmente identica. Critic 2 §1 hipotetizou que $A_{VV}$ near-imprimitive abriria gap 2-3$\times$ entre os dois; **nao se confirma no counterex**. A diagonal extrema $A_{VV}[1,1]=0.945$ vs $A_{VV}[0,0]=0.025$ produz Perron eigenvector quase puro na coordenada 1, e $(I-(1+r_V)A_{VV})^{-1}$ tem operator-norm dominado pelo mesmo Perron — bound espectral fica tight neste regime. **Implicacao:** o caveat de Critic 2 sobre subestimacao do bound espectral nao se materializa neste counterex; o gap entre $C_2^{\text{theo}}$ e $C_2^{\text{emp}}$ NAO vem de aproximacao espectral incorreta.

### 4.2 Sweep $K_{\text{composite}}$ full (n=194 aceitas de 200 amostradas; 6 grad-skip)

Resultados full sweep:

| Estatistica | $C_1^{\text{theo}}$ | $C_2^{\text{theo}}$ | $C_1^{\text{emp}}$ | $C_2^{\text{emp}}$ |
|---|---:|---:|---:|---:|
| Median | $11.4$ | $48.5$ | $0.293$ | $0.0405$ |
| $q05$ | $3.6$ | $11.2$ | — | — |
| $q95$ | $58.0$ | $267.5$ | — | — |
| **Razao theo/emp median** | — | — | **$46.4\times$** | **$1299\times$** |
| Razao theo/emp $q95$ | — | — | $719.6\times$ | $26\,617\times$ |

**Looseness assimetrica entre os dois canais:** a razao $C_2^{\text{theo}}/C_2^{\text{emp}}$ e $\sim 28\times$ maior que $C_1^{\text{theo}}/C_1^{\text{emp}}$. O canal $\varepsilon$ tem gap maior que o canal basket. Razao: $C_2^{\text{emp}}$ inclui implicitamente um fator $\varepsilon \cdot \mathcal{S}_V$ ja descontado pelo encoder normalizacional ($\varepsilon \approx 0.05$ tipico, $\mathcal{S}_V$ varia muito), enquanto $C_1^{\text{emp}}$ inclui apenas $\pi_H$ ja descontado.

**Distribuicao $\mathcal{S}_V$ nao-normalidade:** mediana $1.07$, $q95 = 1.60$. Em todo o sweep, o bound espectral $\mathcal{S}_V^{\text{spec}} = 1/(1 - (1+r_V)\rho_{VV})$ e razoavel ($\sim 7\%$ erro mediano, $\sim 60\%$ na cauda). **A hipotese de Critic 2 §1 — "near-imprimitive infla $\mathcal{S}_V$ 2-3$\times$" — nao se confirma sistematicamente**. Eventos $\geq 2\times$ ocorrem mas sao marginais ($\leq 5\%$ amostra). Implicacao para o caveat de Critic 2: aproximacao espectral pode ser usada com seguranca para arithmetic estimates do counterex e walks, salvo verificacao em regime de cauda.

### 4.3 FP/FN counts (full sweep)

| Cenario | $C_1, C_2$ | FP | FN | Total $n$ |
|---|---|---:|---:|---:|
| K_composite (full 194) | $(C_1^{\text{theo}}, C_2^{\text{theo}})$ | $0$ | $194$ | $194$ |
| K_composite (full 194) | $(0.5, 1.0)$ heuristic | $0$ | $192$ | $194$ |
| Counterex Canal B | $(C_1^{\text{theo}}, C_2^{\text{theo}})$ | $0$ (vacuum) | — | $1$ |
| Counterex Canal B | $(0.5, 1.0)$ | $0$ (vacuum) | — | $1$ |

**FP $= 0$** em todos os casos: a implicacao **nunca e violada**. Mas isso e porque o antecedente nunca dispara — $G_{\text{refined}}^{(2),\text{new}}$ e negativo em $\sim$ 100% das $K$-feasiveis tipicas. **FN = 100%** com bounds teoricos: o classificador rejeita TODA $K_{\text{composite}}$ tipica como "potencialmente falsificadora" — ou seja, recusa-se a certificar $\{G_2 > 0\}$ via a forma refatorada nessas economias, mesmo que $G_2 > 0$ empiricamente em todas elas ($G_{2,\min}^{\text{positive}} = 100\%$).

A heuristica $(0.5, 1.0)$ recupera apenas $2/194 \approx 1.0\%$. Tambem essencialmente vacuo-conservador.

## 5. Comparacao de tightness vs $C^{\text{empirico}}$

A pergunta foi: implicacao $G_{\text{refined}}^{(2),\text{new}}(C_1^{\text{theo}}, C_2^{\text{theo}}) > 0 \Rightarrow G_2 > 0$ vale (FP, FN counts), e tightness vs $C$ empirico.

**Tightness:** $C_1^{\text{theo}}/C_1^{\text{emp}}$ median $\approx 46\times$ ($q95 \approx 720\times$) e $C_2^{\text{theo}}/C_2^{\text{emp}}$ median $\approx 1300\times$ ($q95 \approx 27\,000\times$). Estes sao gaps de **1-3 ordens de magnitude** — confirma Frente 14 §5 (LEMA estrutural mas quantitativamente vacuo no counterex, $\sim 625\times$) e Critic 1/2 (operator-norm tem looseness Cauchy-Schwarz acumulado em 4 produtos).

A informacao operacional, decomposta:
- **Canal basket:** $C_1^{\text{theo}}$ e $\sim 70\times$ loose. Origem: cadeia $\mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b\chi\|_2$ tem alinhamento direcional **nao testado** em 3 dos 4 produtos (Frente 14 §4 testou apenas o produto $\partial b_H/\partial c \cdot \nabla_b\chi$, com cos $\approx 0.96$ tight).
- **Canal $\varepsilon$:** $C_2^{\text{theo}}$ e $\sim 1700\times$ loose. Origem similar + amplificacao adicional via $\|\tilde A_{HV}\|_2$ envolvendo cross-coupling cuja direcao nao foi calibrada.

## 6. Status epistemologico final

### 6.1 Veredicto: LEMA condicional + DIAGNOSTICO

**LEMA (forma simbolica):** sob (H1) viabilidade reprodutiva, (H2) $(1+r_V)\rho(A_{VV}) < 1$ (compose-bound), (H3) $\rho(K_b) < 1$, (H4) bound copositivity inferior $c_1 \geq 0.126$ herdado de Frente 08, e (H5) $\nabla_b \chi$ bounded (numericamente, sem closed form), as cotas $C_1 \geq C_1^{\text{theo}}(\theta)$ e $C_2 \geq C_2^{\text{theo}}(\theta)$ implicam que $G_{\text{refined}}^{(2),\text{new}}(\theta; C_1, C_2) > 0 \Rightarrow G_2(\theta) > 0$.

**Caveats sobre o status:**
- **Nao e teorema fechado.** $c_1 = 0.126$ permanece empirico, herdado; nao foi derivado dimension-free. Frente 08 documentou esse gap.
- **As cotas nao sao constantes universais.** $C_1^{\text{theo}}$ e $C_2^{\text{theo}}$ sao funcoes de **8-10 primitivas estruturais** ($\rho(A_{HH}), \alpha_H, L_H, \|\eta\|, \|A_{VH}\|, \|\tilde A_{HV}\|, \|\nabla_b\chi\|, \chi_0, \max_h$) e do dual auxiliar $\mathcal{S}_H$. Nao se reduzem a constante universal nem a funcao de poucas primitivas.
- **A LEMA e estruturalmente vacua-conservadora.** O classificador resultante $G_{\text{refined}}^{(2),\text{new}}(\theta; C_1^{\text{theo}}(\theta), C_2^{\text{theo}}(\theta)) > 0$ NUNCA dispara em $K_{\text{composite}}$ tipico (FN $= 100\%$). Implicacao: vale-por-vacuidade. Logo o LEMA nao tem conteudo positivo certificacional — mas tem conteudo negativo: prova **que existe bound finito**, contra a tese forte de "operator norm diverge".

### 6.2 DIAGNOSTICO: por que (a) e (b) nao sao acessiveis

A pergunta original ofereceu tres opcoes: (a) constante universal, (b) funcao de $\rho(A_{HH})$, (c) funcao de $(\rho(A_{HH}), \alpha_H/L_H, \|\eta\|)$.

Todas tres falham:
- (a) **Universal:** rejeitada pelo $C_1^{\text{theo}}$ range $[3.6, 58]$ + $C_2^{\text{theo}}$ range $[11.2, 267]$ no full sweep. Nao ha numero unico que cubra tudo.
- (b) **Apenas $\rho(A_{HH})$:** rejeitada porque $\mathcal{S}_H$ e $r_H$ endogeno (Frente 14 §2), e a cadeia inclui $\|\eta\|, \|A_{VH}\|, \|\nabla_b\chi\|$. $\rho(A_{HH})$ sozinho nao captura.
- (c) **$(\rho(A_{HH}), \alpha_H/L_H, \|\eta\|)$:** mais proxima da verdade mas ainda nao captura $\|\nabla_b\chi\|$ nem $\|A_{VH}\|$ nem o termo $1/[(1-\max_h)\chi_0]$ que entra na sub-pacote estrutural. **A cota completa requer $\sim 8$ primitivas.**

### 6.3 Implicacao para o paper-en-part1.tex §sec:refined-canalB

A recomendacao de calibracao do paper deve registrar:

1. **As cotas $C_1^{\text{theo}}, C_2^{\text{theo}}$ existem mas sao funcoes da primitiva da economia, nao constantes universais.** A formula explicita esta acima e pode ser citada.
2. **Em $K_{\text{composite}}$ tipico, as cotas teoricas excedem $C^{\text{emp}}$ por $46$-$1300\times$ (mediana) ou ate $720$-$26\,000\times$ ($q95$).** Logo o classificador $G_{\text{refined}}^{(2),\text{new}}(\theta; C_1^{\text{theo}}, C_2^{\text{theo}}) > 0$ e vacuo-conservador — nao certifica nada.
3. **A heuristica $(C_1, C_2) = (0.5, 1.0)$ e $99\%$-conservadora** (recupera $2/194 \approx 1.0\%$ das $K$-feasiveis). Tambem inutilizavel como certificador.
4. **Calibracao usavel exige per-economia** (cada $\theta$ admite $C_1^*(\theta), C_2^*(\theta)$ apertados via $C_1^{\text{emp}}, C_2^{\text{emp}}$) **ou per-regime** (estratificar por $\rho(A_{VV}), \rho(A_{HH}), \pi_H$ etc., e calibrar regional). **Calibracao universal e provavelmente inconsistente.**
5. **Critic 2 §1 pergunta resolvida:** a aritmetica conservadora de Critic 2 supos $\mathcal{S}_V \approx 5.4$ no walk $\rho_{VV}=0.798$ usando bound espectral. Aqui no counterex $\rho_{VV}=0.945$, $\mathcal{S}_V^{\text{op}} = 30.75$ vs spectral $30.75$ (razao $1.0002$). Nao-normalidade nao infla materialmente $\mathcal{S}_V$ no near-imprimitive $A_{VV}$ — a hipotese "$\mathcal{S}_V$ real e 2-3$\times$ o bound espectral" **nao se confirma** neste counterex. **No sweep $K_{\text{composite}}$ full, mediana $1.07$, $q95 = 1.60$** — nao-normalidade contribui $\sim 7\%$ tipicamente e ate $\sim 60\%$ na cauda, ambos marginais vs $C_2^{\text{theo}}/C_2^{\text{emp}}$ gap de $1300\times$. Aproximacao espectral pode ser usada com seguranca por Critic 2 / paper.
6. **Item (i) de remark:G-programme do paper deve ser atualizado:** "joint calibration of $(C_1, C_2)$ may be inconsistent" passa a ler "joint calibration with constants e estruturalmente vacua-conservadora; calibracao usavel requer parametrizacao da primitiva (per-economia) ou estratificacao per-regime, ambas fora-de-escopo do paper".

## 7. Limitacoes registradas

- **Sweep:** full $n = 194$ ($200$ amostradas, $6$ skip por falha de gradiente). Estimativas estatisticas robustas, CI estreitos.
- **Apenas $n_V=n_H=2$.** Generalizacao para $n \geq 3$ aberta (encoder-bound).
- **Direcionalidade dos 3 produtos de norma restantes nao testada.** Frente 14 §4 testou apenas 1 produto; os outros 3 (incluindo $\mathcal{S}_V \cdot \|\tilde A_{HV}\|_2$ e $\mathcal{S}_H \cdot \|A_{VH}\|_2$) sao slack potencial nao calibrado.
- **$\nabla_b \chi$ via FD numerico** — ${\cal O}(h^2)$ truncation; bem-comportado em $K_{\text{composite}}$ mas degenera proximo de fronteira de viabilidade.
- **$c_1 = 0.126$ heredado.** Limiar inferior de copositivity-gap de Frente 08, nao derivado dimension-free.
- **Walks Canal B nao avaliados aqui** — Frente Obs 5 trata especificamente desse gap residual.

## 8. Memo final ($\sim 250$ palavras)

**Veredicto Frente Obstaculo 1: LEMA condicional + DIAGNOSTICO de looseness estrutural.** Operator-norm Schur-complement entrega cotas explicitas:
$$C_1^{\text{theo}} = \frac{1}{c_1} \cdot \frac{\alpha_H}{L_H} \cdot \|\eta\|_2 \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b\chi\|_2 \cdot \frac{1}{(1-\max_h)\chi_0},$$
$$C_2^{\text{theo}} = \frac{1}{c_1} \cdot \|\tilde A_{HV}\|_2 \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b\chi\|_2 \cdot \frac{1}{(1-\max_h)\chi_0},$$
ambas case-(c) — funcoes de 8-10 primitivas, nao constantes universais.

No counterex Canal B: $C_1^{\text{theo}} = 73.4$, $C_2^{\text{theo}} = 146.9$. $G_{\text{refined}}^{(2),\text{new}}$ at theo $= -169$ (fortemente negativo); implicacao trivialmente vale por vacuidade.

No sweep $K_{\text{composite}}$ full ($n = 194$): mediana $C_1^{\text{theo}} = 11.4$, $C_2^{\text{theo}} = 48.5$ vs empirical $0.293$, $0.0405$ — gaps median $46\times$ e $1300\times$, q95 $720\times$ e $27\,000\times$. **FP = 0**, **FN = 100%** ($194/194$) com bounds teoricos. Heuristica $(0.5, 1.0)$ recupera $2/194 = 1.0\%$. **Classificador estruturalmente vacuo-conservador.**

Achado adicional: razao $\mathcal{S}_V^{\text{op}}/\mathcal{S}_V^{\text{spec}} = 1.0002$ no counterex — Critic 2 §1 hipotese "near-imprimitive infla $\mathcal{S}_V$ 2-3$\times$" **rejeitada empiricamente**. Bound espectral e tight no regime do counterex. No sweep $K_{\text{composite}}$ full, mediana $1.07$, $q95 = 1.60$ — nao-normalidade contribui marginalmente em todo regime.

**Implicacao para paper:** as cotas existem (LEMA estrutural valida), mas nao sao constantes universais nem aproximacoes apertadas. **Calibracao universal $(C_1, C_2)$ e estruturalmente vacua-conservadora.** Calibracao usavel exige per-economia ou per-regime. Item (i) de Remark G-programme do paper deve ser atualizado: nao "calibration may be inconsistent" mas sim "calibration with universal constants is vacuously conservative; usable calibration requires primitive-parametrization, beyond paper scope". HA1 (regime-bound) e HA3 ($C$ funcao explicita das primitivas) confirmadas como leitura final; HA4 nao forcada (LEMA estrutural sobrevive como existencia, nao como conteudo certificacional).

## 9. Arquivos

- `17-obs1-calibration-C1-C2.py` — script principal (derivacao + counterex + sweep).
- `17-obs1-calibration-C1-C2.csv` — sweep rows ($n = 194$, full sweep).
- `17-obs1-calibration-C1-C2-summary.json` — agregado JSON com counterex + sweep summary.
- `17-obs1-smoke.log` ($n = 30$) / `17-obs1-full.log` ($n = 194$) — logs textuais.
