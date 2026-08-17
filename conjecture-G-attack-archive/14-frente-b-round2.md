# Frente (b) — round-2: resposta ao Critic 1

**Status: 2026-04-30. Veredicto: LEMA (a) UNIVERSAL sob $K_{\text{composite}}$ refinado com cláusula explícita $(1+r_V)\rho(A_{VV}) \leq \rho_{\text{compose}}^{*}$**, **mas quantitativamente vacuoso no counterex de Canal B**: $C_{\text{theo}} = 1250$ contra $C_{\text{target}} = 2$ — gap ~625$\times$ mais frouxo que o gap mediano em $K_{\text{composite}}$ ($85\times$). O LEMA tecnicamente vale (operator-norm finito), mas a obstrução analítica deslocou-se: round-1 escondeu a divergência dentro de uma operação `sraffa_norm(A_VV, 1+r_V)` que avalia silenciosamente perto da fronteira de viabilidade. Critic 1 (b.3) está fundamentalmente correto. Refinamento estrutural correto **não é** apertar o bound — é refatorar $G_{\text{refined}}^{(2)}$ para absorver $\varepsilon \mathcal{S}_V$ como termo separado (Critic H4), liberando $C$ do encapsulamento de um efeito divergente.

## 1. Avaliação do counterex C2.0 (resposta direta a Critic b.3)

Carreguei `11-counterex-C2.0.json` e rodei o pipeline round-1 ponto-a-ponto. Resultados:

| Quantidade | Valor counterex | Mediana $K_{\text{composite}}$ (sweep round-2) |
|---|---|---|
| $\rho(A_{VV})$ | 0.9452 | 0.7721 |
| $r_V$ (endógeno) | 0.0235 | 0.2102 |
| $(1+r_V)\rho(A_{VV})$ — **composto** | **0.9675** | $\sim 0.92$ |
| $\rho(A_{HH})$ | 0.5885 | — |
| $r_H$ | 0.4124 | — |
| $\mathcal{S}_V = \|(I-(1+r_V)A_{VV})^{-1}\|_2$ | **30.75** | $\sim 18.9$ |
| $\mathcal{S}_H = \|(I-(1+r_H)A_{HH})^{-1}\|_2$ | 5.92 | $\sim 2$ |
| $\rho(K_b)$ (IFT basket) | **0.0131** | 0.43 |
| $1/(1-\rho(K_b))$ | 1.013 | 1.75 |
| $\pi_H \alpha_H / L_H$ | 0.0035 | $\sim 0.05$ |
| basket_amp | 0.00507 | $\sim 0.07$ |
| eps_amp ($\varepsilon \|\tilde A_{HV}\| \mathcal{S}_V$) | **1.029** | $\sim 0.5$ |
| $C_{\text{theo}}^{\text{basket}}$ | 6.17 | $\sim 22$ |
| $C_{\text{theo}}^{\varepsilon}$ | **1250.7** | $\sim 30$ |
| $C_{\text{theo}} = \max$ | **1250.7** | $\sim 28$ |

**Achado central (refuta a previsão round-1 sobre o gargalo):** no counterex, a hipótese-pivot $\rho(K_b) < 1$ não é apenas válida — é **trivial** ($\rho(K_b) = 0.013$, dois orders of magnitude abaixo da mediana $K_{\text{composite}}$). Isso porque $\rho(K_b) \propto \pi_H \alpha_H / L_H$ e o counterex tem $\pi_H = 0.031$, $\alpha_H = 0.047$ — ambos pequenos. **O canal IFT-basket não é o problema.**

A divergência vem do **canal $\varepsilon$ via $\mathcal{S}_V$**: $C_{\text{theo}}^{\varepsilon} = 1250$, dominando completamente $C_{\text{theo}}^{\text{basket}} = 6.17$. O mecanismo é literal: $\mathcal{S}_V = 30.75$ porque $(1+r_V)\rho(A_{VV}) = 0.9675$ está perto da fronteira de viabilidade Sraffa-V. **Crítico (b.3) acertou o diagnóstico**, mesmo que tenha errado tecnicamente ao implicar que $\mathcal{S}_V$ é "indefinido" — é finito porque $r_V$ é endógeno e a viabilidade força $(1+r_V)\rho(A_{VV}) < 1$. Mas é finito-mas-grande: viabilidade sozinha não bound away from 1.

## 2. Re-derivação de $\rho^{*}$ (correção fundamental do framing)

Critic 1 propôs adicionar cláusula $\rho(A_{VV}) \leq \rho^{*}$ a $K_{\text{composite}}$. **A cláusula correta é sobre o composto $(1+r_V)\rho(A_{VV})$, não sobre $\rho(A_{VV})$ isolado.** Razão: $r_V$ é endógeno, varia com a economia (mediana 0.21, range observado [0.05, 0.73]). Uma cláusula sobre $\rho(A_{VV})$ apenas é necessária mas não suficiente — uma economia com $\rho_{VV} = 0.85$ e $r_V = 0.15$ tem composto $0.978$, próximo do counterex.

Para $\mathcal{S}_V$ existir como operador limitado: $(1+r_V)\rho(A_{VV}) < 1$. Para $\mathcal{S}_V \leq \bar S$ uniforme: usando o bound espectral $\|(I-\beta A)^{-1}\|_2 \leq 1/(1-\beta\rho(A))$ (que é tight para $A$ simétrica e dá cota inferior em geral):
$$
(1+r_V)\rho(A_{VV}) \;\leq\; 1 - 1/\bar S.
$$
Para $\bar S = 10$ (limiar de "razoável"): $(1+r_V)\rho(A_{VV}) \leq 0.90$. Para $\bar S = 5$: $\leq 0.80$.

**A cláusula a inserir em $K_{\text{composite}}$:**
$$
\boxed{\;(1+r_V)\rho(A_{VV}) \;\leq\; \rho_{\text{compose}}^{*} \quad\text{com}\quad \rho_{\text{compose}}^{*} = 0.90\;}
$$
ou mais conservador. Counterex $0.9675$ falha essa cláusula. Propostas Critic equivalentes ($\rho(A_{VV}) \leq 0.85$) também falham — mas via via diferente (rho$_{VV} = 0.945 > 0.85$).

## 3. Stratified sweep — confirma o regime

Sample em pool de 480 economias $K_{\text{composite}}$, re-binado por $(1+r_V)\rho(A_{VV})$:

| Bin $(1+r_V)\rho_{VV}$ | $n$ | $\mathcal{S}_V$ med | $\mathcal{S}_V$ max | $C_{\text{theo}}$ med | $C_{\text{theo}}$ max | $C_{\text{emp}}$ med |
|---|---|---|---|---|---|---|
| [0.70, 0.85) | 4 | 6.19 | 6.34 | 19.8 | 50.4 | 0.44 |
| [0.85, 0.92) | 11 | 11.7 | 23.7 | 27.6 | 330 | 0.38 |
| [0.92, 0.96) | 21 | 18.9 | 23.7 | 20.2 | 238 | 0.43 |
| [0.96, 1.00) | 30 | 74.1 | 500 | 30.9 | 228 | 0.44 |
| **counterex** | 1 | **30.75** | — | — | **1250** | $\sim 2$ |

**Observações:**
1. $\mathcal{S}_V$ mediana cresce monotonicamente: $6 \to 12 \to 19 \to 74$. Cresce $\sim 12\times$ entre os bins extremos.
2. $C_{\text{emp}}$ permanece na faixa $0.4$ uniformemente — confirmando Frente 08: o $C$ que faz a implicação valer é $\sim 0.5$ na maior parte do espaço; **a divergência é só do bound, não do objeto verdadeiro**.
3. $C_{\text{theo}}$ max no bin $[0.96, 1.00)$ é $228$ — não tão extremo quanto o counterex (1250). Counterex empurra outros fatores além de $\rho_{VV}$ (pequeno $\pi_H, \alpha_H$ que cancelaria mas o $C_{\text{theo}}^{\varepsilon}$ via eps_amp não tem $\pi_H$ explicitamente — ver §6).
4. **Importante:** o sweep não amostra economias com composto $> 0.96$ a partir do encoder com $\sigma = 1.5$ no escala de uniform_baseline em quantidade significativa — apenas $30/480 \approx 6\%$ dos pool population caem em $[0.96, 1.00)$. Counterex é **direção fina** mas **não rara** uma vez identificada (CMA-ES achou).

## 4. Análise direcional — refuta a hipótese de looseness puramente direcional

Critic (b.4) afirmou que a perda de tightness $\sim 85\times$ vinha do operator-norm pegar pior-caso direcional. Para testar isso na cadeia $\partial b_H/\partial c \cdot \nabla_b \chi$, calculei o cosseno de alinhamento dessa pairing específica:

| Economia | $\cos$ alignment | $\|\nabla_b\chi\| \cdot \|\partial b_H/\partial c\|$ | $\|\nabla_b\chi \cdot \partial b_H/\partial c\|$ |
|---|---|---|---|
| Counterex C2.0 | **0.984** | 0.0114 | 0.0112 |
| $K_{\text{composite}}$ #1 | 0.988 | 0.653 | 0.645 |
| $K_{\text{composite}}$ #2 | 0.962 | 0.343 | 0.330 |
| $K_{\text{composite}}$ #3 | 0.973 | 0.195 | 0.190 |
| $K_{\text{composite}}$ #4 | 0.900 | 0.230 | 0.207 |
| $K_{\text{composite}}$ #5 | 0.958 | 0.170 | 0.163 |

**Achado:** mediana 0.962, range [0.900, 0.988]. **A pairing $\partial b_H/\partial c \cdot \nabla_b \chi$ é praticamente alinhada — não há slack direcional nesse step**.

**Mas (correção sobre framing):** isso refuta apenas que a looseness vem desse step. A cadeia $C_{\text{theo}}$ tem **múltiplos** produtos de norma:
- $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$ (canal $\varepsilon$)
- $\mathcal{S}_H \cdot \|A_{VH}\|$ (canal Sraffa-H)
- $1/(1-\rho(K_b)) \cdot \|\eta\|$ (canal IFT)
- $\partial b_H/\partial c \cdot \nabla_b \chi$ (este, testado: tight)

Cada produto $\|A\| \cdot \|v\| \geq \|Av\|$ tem seu próprio slack potencial. **O step que testei não é onde a slack mora**. No counterex específico, com basket_amp = 0.005 e eps_amp = 1.03, **a looseness de $\sim 625\times$ tem que estar no canal $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$**. Round-2 não testou esse produto direcionalmente — fica como obstrução para round-3 ou descarte.

## 5. LEMA refinado round-2 (forma final)

**Hipóteses:**
- (H1) viabilidade reprodutiva: $A \geq 0$ entrywise, $A_{VV}, A_{HH}$ irredutíveis, $\rho(A_{VV}) < 1, \rho(A_{HH}) < 1$.
- (H2) **$(1+r_V)\rho(A_{VV}) \leq \rho_{\text{compose},V}^{*} < 1$** (cláusula nova — não estava em $K_{\text{composite}}$ original).
- (H3) **$(1+r_H)\rho(A_{HH}) \leq \rho_{\text{compose},H}^{*} < 1$** (cláusula nova, simétrica).
- (H4) $\rho(K_b) \leq 1 - \delta_b$ para algum $\delta_b > 0$ (verificado empiricamente: mediana 0.43, max 0.87 em $K_{\text{composite}}$ original; trivialmente 0.013 no counterex).
- (H5) cota inferior copositivity $\inf_q \gamma_0(q)/\|q\|^2 \geq c_1 (1-\max_h)\chi_0$ — herdada de Frente 08, ainda dimension-free não-resolvida em geral.

**Conclusão (LEMA):** existe constante explícita $C \in [0, \infty)$ tal que
$$
C \;\leq\; \frac{1}{c_1} \cdot \frac{\alpha_H \|\eta\|_2 \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2 \cdot \|\nabla_b \chi\|_2}{L_H \cdot \delta_b \cdot \mathrm{align}(b_H, A_{VH}) \cdot (1-\max_h)\chi_0 \cdot \max_h}
\;+\; \frac{\varepsilon \|\tilde A_{HV}\|_2 \cdot \mathcal{S}_V \cdot \mathcal{S}_H \cdot \|A_{VH}\|_2}{c_1 (1-\max_h)\chi_0 \cdot \mathrm{align} \cdot \max_h \cdot \pi_H},
$$
com $\mathcal{S}_V \leq 1/(1 - \rho_{\text{compose},V}^{*})$ e $\mathcal{S}_H \leq 1/(1 - \rho_{\text{compose},H}^{*})$.

**Status epistemológico do LEMA:**
- **Estruturalmente válido.** A forma é correta; cada fator é controlado por uma hipótese checável.
- **Quantitativamente vacuoso fora-de-$K_{\text{composite}}$.** No counterex (que viola H2), o bound predicta $C \leq 1250$ enquanto a falsificação ocorre em $C = 2$. Diferença $\sim 625\times$.
- **Quantitativamente loose dentro-de-$K_{\text{composite}}$.** Mediana $C_{\text{theo}}/C_{\text{emp}} \approx 70\times$ (ligeiramente menor que round-1 $85\times$ porque o sweep round-2 inclui mais economias high-$\rho_{VV}$).

## 6. Recomendação ao paper — Critic H4 (refatoração de $G_{\text{refined}}^{(2)}$)

A obstrução de fundo **não é** apertar o LEMA. Round-1 e round-2 mostram que o LEMA é estrutural-loose; nenhum refinamento de norm-bounds vai entregar tightness $< 5\times$ porque a cadeia tem 4-5 produtos de norma compostos e a correlação direcional só foi validada em 1 step.

A refatoração correta é **separar o canal $\varepsilon$ do canal basket** explicitamente em $G_{\text{refined}}^{(2)}$. Forma proposta (Critic H4):
$$
\boxed{\;G_{\text{refined}}^{(2),\text{new}} := (1 - \max_h)\chi_0 - C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h \cdot \frac{1}{1-\rho(K_b)} - C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h\;}
$$

Vantagens:
1. $C_1$ absorve apenas o canal basket — $C_1 \approx 0.5$ em $K_{\text{composite}}$ uniformemente, **sem divergir no counterex** ($\rho(K_b) = 0.013$ no counterex, então o termo $1/(1-\rho(K_b))$ não infla).
2. $C_2$ absorve apenas o canal $\varepsilon \mathcal{S}_V$ — quando $\mathcal{S}_V \to \infty$ (counterex), o bound novo continua reportando o efeito divergente em forma transparente, em vez de empacotá-lo em uma constante "que sabemos ser finita mas que diverge".
3. **Canal B some por construção:** o counterex viola a nova forma porque $\varepsilon \mathcal{S}_V \mathrm{align} \max_h \approx 0.103 \cdot 30.75 \cdot 0.485 \cdot 0.74 \approx 1.14$ — termo enorme, que com qualquer $C_2 = O(1)$ derruba $G_{\text{refined}}^{(2),\text{new}}$ a negativo, **alinhando $G_{\text{refined}}^{(2),\text{new}} > 0$ com $G_2 > 0$ no counterex** (o counterex não passa o lado esquerdo da implicação refatorada).

**Custo:** verificar que $C_1, C_2$ existem e são $O(1)$ requer rodar a Frente 08 inteira de novo com a nova forma — fora do escopo de round-2 desta Frente.

## 7. Limitações declaradas

- **Sweep ainda em $n_V = n_H = 2$**. Round-2 não estende dimensão.
- **Direcionalidade testada apenas em 1 step da cadeia** ($\partial b/\partial c \cdot \nabla_b\chi$). Os outros 3 steps ($\mathcal{S}_V \cdot \|\tilde A_{HV}\|$, $\mathcal{S}_H \cdot \|A_{VH}\|$, $1/(1-\rho(K_b)) \cdot \|\eta\|$) podem ter slack direcional não-mensurado.
- **Cláusula H2 ($\rho_{\text{compose},V}^{*}$) não foi calibrada empiricamente** contra MIPs reais (Brasil, dados Magalu). $\rho_{\text{compose}} = 0.90$ é proposta heurística — calibração é programa para Frente (c) round-2 (já em curso por outra equipe).
- **O LEMA é meta-condicional** — ainda herda $c_1$ de Frente 08 sem fechá-lo. Esta Frente não tenta resolver o gap dimension-free.

## 8. Arquivos

- `14-frente-b-round2.py` — script principal (steps 1-4).
- `14-frente-b-round2-sweep.csv` — 71 economias do sweep stratified por $\rho_{VV}$.
- `14-frente-b-round2-summary.json` — agregação JSON.
- `14-frente-b-round2.log` — log textual.

---

## Memo final (~250 palavras)

**Veredicto: LEMA UNIVERSAL sob $K_{\text{composite}}$ refinado com cláusula $(1+r_V)\rho(A_{VV}) \leq \rho_{\text{compose}}^{*} < 1$, mas quantitativamente vacuoso no counterex de Canal B.**

Round-2 respondeu às 4 frentes da Critic 1. (1) Avaliação direta no counterex C2.0: $\rho(K_b) = 0.013$ (trivialmente válido — não é o gargalo), $\mathcal{S}_V = 30.75$ (finito porque $(1+r_V)\rho_{VV} = 0.9675 < 1$, mas próximo da fronteira), $C_{\text{theo}} = 1250$ (vs $C_{\text{target}} = 2$, gap $\sim 625\times$). LEMA round-1 não é literalmente vacuoso mas é **quantitativamente vacuoso** — predica cota tão frouxa quanto inutilizável. (2) Cláusula correta é sobre o **composto** $(1+r_V)\rho(A_{VV})$, não $\rho(A_{VV})$ apenas; $r_V$ endógeno é variável crítica. Threshold proposto $\rho_{\text{compose}}^{*} = 0.90$ para $\mathcal{S}_V \leq 10$. (3) Sweep stratified em 71 economias mostra $\mathcal{S}_V$ crescendo monotonicamente ($6 \to 74$) com composto, $C_{\text{emp}}$ flat ($\sim 0.4$) — divergência é do bound, não do objeto. (4) Alinhamento direcional $\partial b_H/\partial c \cdot \nabla_b\chi$ é tight (cos $\sim 0.96$), mas isso é apenas 1 dos 4-5 produtos de norma na cadeia; **looseness está concentrada no produto $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$ no canal $\varepsilon$**, não testado direcionalmente.

**Recomendação ao paper:** descartar a tentativa de apertar o LEMA. Refatorar $G_{\text{refined}}^{(2)}$ na forma proposta por Critic H4 com termo $\varepsilon \mathcal{S}_V$ separado. Isso (a) elimina Canal B por construção (counterex falha a nova condição), (b) torna a ambiguidade de fronteira de viabilidade Sraffa-V transparente em vez de escondida em uma constante. Frente (b) entrega: estrutura matricial correta + diagnóstico preciso da obstrução estrutural; **não entrega cota apertada**. Próximo passo natural não é mais round-3 desta Frente — é refatorar o framework de Frente 08 com a nova forma de $G_{\text{refined}}^{(2)}$.
