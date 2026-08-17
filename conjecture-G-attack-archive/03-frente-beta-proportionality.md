# Frente $\beta$ — proporcionalidade aproximada como cota perturbativa para Conjectura G

## TL;DR

A hipótese literal "$\bm{q}_H$ está $L^2$-perto de $\kappa^* \bm{b}_H$ implica $N_j > 0$ uniformemente" é **empiricamente refutada como cota útil**: $\varepsilon_b$ é tipicamente $O(1)$ em $K_{\text{composite}}$ e $\partial \chi/\partial A_{VH,kj} > 0$ vale com folga.

Mais importante: ao isolar a Conjectura G no escopo correto ($\partial \chi/\partial c_j$, derivada parcial estática a $\pi_H = 0$, com $\bm{q}_H, \bm{b}_H$ fixos), **o "contraexemplo" do paper deixa de ser contraexemplo**. O paper achou um ponto onde $\partial \chi/\partial \pi_H = -2.31$, que é uma derivada **total** sob endogenização da cesta — não a derivada parcial vetorial. Em $\pi_H = 0$ no mesmo ponto, $\partial \chi/\partial A_{VH}$ é uniformemente positiva. Esta é uma clarificação importante para a redação do paper.

## Setup

Conjectura G (formal, do paper §sec:K-geometric): existe funcional $G$ tal que $G > 0 \Rightarrow \chi$ estritamente crescente em $\bm{p}_V$ e $A_{VH}$. $K_{\text{composite}}$ é a inner approximation empírica certificada por busca adversarial $n_H = 2$.

O caso $\bm{q}_H = \kappa \bm{b}_H$ está fechado (Theorem chi-vector-prop). A pergunta operacional desta frente: se $\bm{q}_H$ está perto da configuração proporcional, $\partial\chi/\partial c_j > 0$ persiste perturbativamente?

Definimos:
- $\kappa_b^*(\bm{q}_H, \bm{b}_H) := \langle \bm{q}_H, \bm{b}_H\rangle / \|\bm{b}_H\|^2$
- $\bm{\delta}_b := \bm{q}_H - \kappa_b^* \bm{b}_H$, $\varepsilon_b := \|\bm{\delta}_b\|/\|\bm{b}_H\|$

Computamos $N_j$ analiticamente E o ground truth numérico $\partial \chi/\partial A_{VH,kj}$ via diferença central, em **$\pi_H = 0$** (cesta exógena, sem feedback de basket endogenization).

## Convenção de preço — ponto técnico crucial descoberto durante a frente

A formulação `01-simple-attempt.md` usa $p_H(I - \beta A_{HH}) = \beta \bm{c}$ (com fator $\beta$), levando a $\Sigma_H = (\beta-1)\bm{c}\tilde{\bm{q}}$ e $\partial_j \beta = -\beta \tilde b_j/D$.

O **solver canônico** (`adversarial_search.solve_full`) usa $p_H(I - \beta A_{HH}) = \bm{c}$ (sem $\beta$), levando a $\Sigma_H = (\beta-1)/\beta \cdot \bm{c}\tilde{\bm{q}}$ e $\partial_j\beta = -\tilde b_j/(c\,\partial_\beta\tilde b)$. Esta é a convenção neoclássica/marxista usual onde lucro se aplica apenas a meios de produção.

A discrepância das duas convenções faz $\Sigma_H$ diferir por um fator $\beta$, que é amplo (β $\in$ [1.1, 1.5] tipicamente). **Sanity check numérico (perturbar $A_{VH,kj}$, verificar $\Delta\chi/h$ vs analítico)** validou a convenção do solver com erro $< 10^{-7}$ em scenario A. As fórmulas no `compute_N_vector` foram re-derivadas correspondentemente.

Em scenario C ($\varepsilon > 0$), a fórmula é apenas aproximada (erro 1-7%) porque $p_V$ depende de $p_H$ via $\varepsilon p_H \tilde A_{HV}$ — feedback V↔H não capturado pela derivação isolada. Para isso, usamos ground truth numérico.

## Diagnóstico empírico: 450 economias + contraexemplo

Amostragem em scenario C, $\pi_H = 0$, $n_V = n_H = 2$: 250 dentro de $K_{\text{composite}}$ + 200 fora ($\chi_0 \in [0.05, 0.40)$ ou $\max\text{share} > 0.85$). Sem filtro por $\partial\chi/\partial c > 0$ — sample broad. Ground truth: $\partial \chi/\partial A_{VH,kj}$ via diferença central com $h = 10^{-5}$, $4$ entradas de $A_{VH}$ por economia.

### Resultado central

| | $N$ analítico, all_pos | gt numérico, all_pos | gt_min mediana |
|---|---|---|---|
| in $K_{\text{composite}}$ ($n=250$) | **250/250** | **250/250** | $0.83$ |
| out $K_{\text{composite}}$ ($n=200$) | **200/200** | **200/200** | $0.27$ |
| **contraex** | **all positive** | **all positive** | $\approx 0.7$ (estimado) |

**Q8 vetorial (operacional como $\partial \chi/\partial c$ a $\pi_H = 0$) vale em 100% das economias amostradas, incluindo o contraexemplo do paper.** Valor mediano de gt_min é menor fora de $K_{\text{composite}}$ — a folga é menor — mas o sinal nunca vira.

### Distribuição de $\varepsilon_b$ dentro de $K_{\text{composite}}$ ($n = 250$)

| Quantil | $\varepsilon_b$ | $\varepsilon_e$ (eigvec) | wedge_norm | gt_min |
|---------|-----------------|--------------------------|------------|--------|
| min     | 0.005           | 0.0003                   | 0.0005     | 0.056  |
| p25     | 0.602           | 0.061                    | 0.086      | 0.412  |
| mediana | 1.072           | 0.144                    | 0.204      | 0.827  |
| p75     | 1.616           | 0.243                    | 0.344      | 1.365  |
| max     | 2.927           | 0.638                    | 0.903      | 5.180  |

$\varepsilon_b$ é tipicamente $O(1)$. Em todas as 250 economias com $\varepsilon_b$ até 2.93, $\partial \chi/\partial A_{VH} > 0$ uniformemente.

### A hipótese literal $\beta$ é falsa

**Hipótese**: $\varepsilon_b \leq \varepsilon^* \Rightarrow N_j > 0$. **Status empírico**: refutada como cota suficiente útil. $\varepsilon^*_{\text{clean}} = 0.977$ vem do contraexemplo isolado (que TAMBÉM é positivo a $\pi_H = 0$); 245 economias têm $\varepsilon_b > 0.977$ e $N_j > 0$.

**Conclusão**: a Frente $\beta$ literal — proporcionalidade $L^2$ com $\bm{b}_H$ — **não é o ângulo certo**. Empiricamente, $\partial \chi/\partial c_j > 0$ vale com folga em todo o regime operacional sem qualquer hipótese de proporcionalidade aproximada.

### O wedge é um discriminator natural mas não há contraexemplo para discriminar

O diagnóstico de `01-simple-attempt.md` aponta para o wedge $\tilde{\bm{q}}\bm{q}_H^\top - \bm{q}_H\tilde{\bm{q}}^\top$ como obstrução algébrica. Este wedge vanecisce **iff** $\bm{q}_H$ é autovetor de $A_{HH}$. Mediremos:
- wedge_norm $:=$ $\|\tilde{\bm{q}}\bm{q}_H^\top - \bm{q}_H\tilde{\bm{q}}^\top\|_F / (\|\bm{q}_H\|\|\tilde{\bm{q}}\|)$, em $[0, \sqrt{2}]$
- $\varepsilon_e := \|\tilde{\bm{q}} - \gamma^* \bm{q}_H\|/\|\tilde{\bm{q}}\|$ (resíduo eigvec)

| Quantil | $\varepsilon_e$ in $K$ | wedge_norm in $K$ |
|---------|------------------------|---------------------|
| max | 0.638 | 0.903 |

São quantidades pequenas-moderadas em $K_{\text{composite}}$. **Não temos contraexemplo a $\pi_H = 0$ para validar discriminação**; só temos o contraex do paper que é a $\pi_H > 0$ via $\partial\chi/\partial\pi_H$.

## Lemma de continuidade local (item iv)

A homotopia foi computada congelando $p_V, p_H, \beta$ no equilíbrio do contraexemplo e variando apenas $\bm{q}_H$ ao longo de $\bm{q}_H(t) = (1-t)\bm{q}_H^{\text{contra}} + t \kappa^* \bm{b}_H$. Resultado:

| $t$ | $\varepsilon_b$ | $N_{\min}$ | sinal |
|-----|-----------------|------------|-------|
| 0.00 (contraex) | 0.980 | $+1.557$ | $+$ |
| 0.50 | 0.490 | $+1.113$ | $+$ |
| 1.00 (proporcional) | 0.000 | $+0.736$ | $+$ |

$N_{\min}(t)$ permanece positivo e diminui monotonicamente conforme $t \to 1$. Curiosa: a configuração proporcional pura tem $N_{\min}$ MENOR que o contraex! O ganho de proporcionalidade não é monótono em magnitude, embora seja monótono em sinal (e o sinal nunca vira). 

**Esta é uma evidência adicional**: para a Conjectura G como derivada parcial estática $\partial\chi/\partial c_j$, a proporcionalidade não é mecanismo crucial. O paper Theorem chi-vector-prop é correto, mas a proporcionalidade dá folga MENOR que muitas configurações não-proporcionais.

## Esboço do lemma analítico

**Proposição (perturbação em $\bm{q}_H$ a equilíbrio congelado).** Sob hipóteses de viabilidade e equilíbrio reprodutivo, $N_j$ é polinomial em $\bm{q}_H$:
- $\Sigma_V$ é linear em $\bm{q}_H$ (via $\Sigma_V = (\bm{c} - \bm{l}_H)\bm{q}_H$, scenario A)
- $\Sigma_H = (\beta-1)/\beta \cdot \bm{c}\,M^{-1}\bm{q}_H$, linear em $\bm{q}_H$
- $\partial \Sigma_H/\partial c_j$ é linear em $\bm{q}_H$ (via $\tilde{\bm{q}}_j$ e termos $c\partial_\beta\tilde{\bm{q}}$)
- $\Sigma_V \cdot \partial\Sigma_H/\partial c_j$ é quadrático em $\bm{q}_H$
- $N_j = q_{H,j}\Sigma_H - \Sigma_V\partial_j\Sigma_H$ é portanto quadrático em $\bm{q}_H$.

Substituindo $\bm{q}_H = \kappa^*\bm{b}_H + \bm{\delta}$:
$$N_j(\kappa^*\bm{b}_H + \bm{\delta}) = N_j^{(0)} + L_j^\top \bm{\delta} + \tfrac12 \bm{\delta}^\top H_j \bm{\delta}.$$
$N_j^{(0)} > 0$ (Theorem chi-vector-prop). Cota perturbativa: $\|\bm{\delta}\| < \varepsilon^*$ implica $N_j > 0$, com $\varepsilon^*$ raiz da quadrática $N_j^{(0)} - \|L_j\|x - \tfrac12\|H_j\|x^2 = 0$.

A constante $\varepsilon^*$ depende de $A_{HH}, \bm{c}, \beta$ via $\|L_j\|, \|H_j\|$. Degenera quando $\rho(A_{HH}) \uparrow 1$ ou $\beta - 1 \to 0$. Não é dimension-free.

**O lemma vale em equilíbrio congelado.** Para a derivada $\partial \chi/\partial c$ ao longo de mudanças que afetam o equilíbrio (perturbar $A_{VH}$, que move $p_V$, que move $c$, que move $\beta$), o argumento de continuidade adicional via Theorem da Função Implícita aplicado ao sistema de equilíbrio mantém o sinal de $N_j$ em vizinhança de qualquer ponto onde o equilíbrio é regular. Empíricamente, isto é o que gt_min > 0 verifica.

## Conexão com $K_{\text{composite}}$

A conjectura inicial era: $\max\text{share}(\bm{b}_H) \leq 0.85$ + $\chi_0 \geq 0.40$ implicam cota natural sobre $\|\bm{\delta}_b\|/\|\bm{b}_H\|$.

**Verdadeiro fraco**: $\text{corr}(\max\text{share}_b, \varepsilon_b) = +0.53$ dentro de $K_{\text{composite}}$. Cesta dispersa tende a $\varepsilon_b$ menor.

**Falso operacionalmente**: max $\varepsilon_b$ em $K_{\text{composite}}$ é 2.93. Não há cota direta $K_{\text{composite}} \Rightarrow \varepsilon_b < \text{constante pequena}$.

A linha "$\bm{q}_H$ herda dispersão de $\bm{b}_H$ via Leontief inverse" só vale sob Sraffa-closure de subsistência, que NÃO é o que o encoder aplica.

## Observação central para a estrutura do paper

O contraexemplo `near_miss_C_2x2.json` foi construído por CMA-ES minimizando $\partial \chi/\partial \pi_H$, derivada que ENGLOBA dois canais distintos:

1. **Canal estático $\partial \chi/\partial c$ via $A_{VH}$ (Conjectura G)**: positiva no contraex (achado desta frente).
2. **Canal dinâmico via $\bm{b}_H$ endógena**: $\bm{b}_H$ varia com $\pi_H$ pela equação de basket endogenization, que retroalimenta $c$ via $p_V A_{VH}$ e via $p_H$ se $\varepsilon > 0$. Este é o canal onde o contraex tem $\partial\chi/\partial\pi_H < 0$.

**Implicação para o paper**: a Conjectura G como literalmente formulada (monotonicidade em $\bm{p}_V, A_{VH}$, derivada parcial vetorial) parece valer com folga MUITO maior do que o paper atribui. O fenômeno adversarial reside no canal de basket endogenization, não na derivada vetorial estática.

Vale considerar **separar os dois statements**:
- Conjectura $G_1$ ($\partial\chi/\partial c > 0$): muito mais robusta, talvez fechável sob hipóteses bem mais brandas que $K_{\text{composite}}$.
- Conjectura $G_2$ ($\partial\chi/\partial\pi_H > 0$ via cesta endógena): exige $K_{\text{composite}}$ ou equivalente; é onde o contraex morde.

Esta é a recomendação operacional principal da Frente $\beta$.

## Limitações declaradas

- $n_V = n_H = 2$ apenas (mesma limitação do paper).
- Sample broad com encoder uniforme vs CMA-ES adversarial — 450 economias random não substituem 12k avaliações adversariais. Mas o ground truth a $\pi_H = 0$ sugere que mesmo CMA-ES adversarial não encontra contraex em $\partial \chi/\partial c$.
- Ground truth perturba apenas $A_{VH}$ (4 entradas em $n_V = n_H = 2$). Para verificar Conjectura G completa, idealmente perturbar $\bm{p}_V$ também — mas $\bm{p}_V$ é determinado pelo Perron eigenvector e não livre.
- Lemma analítico tem $\varepsilon^*$ que degenera nas fronteiras de viabilidade. Não é uniforme em $K_{\text{composite}}$.
- Homotopia opera com equilíbrio congelado.

## Arquivos

- `03-frente-beta-proportionality.py` — script de amostragem + N analítico + ground truth via $A_{VH}$ + homotopia.
- `03-frente-beta-proportionality.csv` — 451 economias com primitivos, N, gt.
- `03-frente-beta-homotopy.csv` — 21 pontos da homotopia.
- `03-frente-beta-proportionality.png` / `.pdf` — scatter plots.
- `_sanity_check.py` — validação numérica da fórmula corrigida (passa em 100% das economias scenario A; 1-7% erro em scenario C por feedback V↔H).
