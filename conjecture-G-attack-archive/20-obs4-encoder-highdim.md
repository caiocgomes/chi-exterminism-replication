# Frente Obstáculo 4: encoder de alta dimensionalidade para Q8 sob $K_{\text{composite}}$

**Data:** 2026-04-30
**Frente:** Obstáculo 4 (do programa aberto em `16-critic2.md`, item 5)
**Objetivo:** redesenhar o encoder de economias para $n_H \geq 3$ com priors calibrados dimensionalmente, destravando a varredura adversarial em alta dimensão que a Frente D não conseguiu (encoder herdado de $n_H = 2$ admitia $0/11.902$ economias em $n_H = 20$).

## 1. Diagnóstico — por que o encoder herdado falha em $n_H = 20$

### 1.1 Evidência empírica

Com o encoder de `dimensional-scaling/dimensional_sweep.py` (sigmoid-based + rescaling $b_{\min} \cdot 2/n_H$), 200 amostras `init_random(\sigma = 1.5)` em $n_H = 20$ produzem:

| razão de rejeição | contagem |
| --- | --- |
| `decode_None` | 0 |
| `max_share > 0.85` | 0 |
| `solver_baseline_None` | 190 |
| `r_V \leq 10^{-6}` ou `r_H \leq 10^{-6}` | 10 |
| `chi_0 < 0.40` | 0 |
| **OK** | **0/200** |

A rejeição não é categórica (max_share, viability) — é numérico-estrutural: o solver de equilíbrio retorna `None` ou converge para um atrator degenerado com $r_H \approx 10^{-10}$.

### 1.2 Causa raiz — três escalas mal-calibradas dimensionalmente

Tracing do `solve_full` em $n_H = 20$ revela a cadeia causal:

1. **`p_V_AVH` cresce com $n_H$.** $p_V \cdot A_{VH}$ é uma soma sobre $n_V$ termos. Com $A_{VH}$ codificado per-elemento via `sigmoid(theta) * a_vh_max`, sem normalização por dimensão, a coluna-soma $\sum_j p_V[j] A_{VH}[j,h]$ escala como $O(n_V)$. Em $n_V = 20$, $p_V \cdot A_{VH}$ tem norma $\sim 22$ contra $\sim 2$ em $n_V = 2$.
2. **`b_min` rescalado por $2/n_H$ fica trivialmente pequeno.** Em $n_H = 20$, $\sum b = 0.05$. Com $p_H$ inflado, a primeira chamada de `solve_H_prices` exige $r_H$ próximo do máximo técnico ($r_H \approx 1.39$ contra um $r_{\max} = 1.50$) só para satisfazer $p_H \cdot b = 1$.
3. **`Sigma_H = (r_H/(1+r_H)) \cdot p_H \cdot q_H$ explode com $r_H$ alto e $q_H$ não normalizado dimensionalmente.** Com $\sum q_H \sim n_H$ no encoder original, $p_H \cdot q_H = O(n_H \cdot p_H_{\text{mean}})$. O termo de basket-endogenization `b_H_next = b_min + pi_H * alpha_H * (Sigma_H/L_H) * eta_compose` então bumpa $b_H$ por uma magnitude $O(1)$ por componente, fazendo $\sum b_H$ saltar de $0.05$ para $\sim 2$.
4. **No próximo inner-iter, `p_H @ b_H >> 1` mesmo em $r_H = 0$**, e o solver patched retorna $r_H = 10^{-10}$ (limite de baixo). $\Sigma_H \to 0$, $b_H \to b_{\min}$, mas o iterate fica preso porque o ponto fixo do mapa basket-endogenization é instável em alta dimensão.

A cláusula que **força a rejeição** é o requisito de **equilíbrio não-degenerado** (`r_V > 10^{-6}`, `r_H > 10^{-6}`, $\Sigma_V, \Sigma_H > 0$). Não é uma rejeição categorial sobre primitivos; é uma rejeição **numérica via overshoot do fixed-point**.

### 1.3 Princípio de design para o encoder novo

Para que $\Sigma_H / L_H = O(1)$ em qualquer $n_H$, três condições simultâneas:

- **`q_H`, `l_H` per-componente $O(1)$**, com soma $O(n_H)$. Isso faz $L_H = l_H \cdot q_H = O(n_H)$ e $\Sigma_H = O(n_H)$, mantendo a razão $O(1)$.
- **`A_{VH}`, `A_{HV}` per-elemento $O(1/n_H)$**, com coluna-soma $O(1)$. Isso faz $p_V \cdot A_{VH}$ não escalar com $n$.
- **`b_{\min}`** com soma fixa $0.5$ (mantém norma do paper $n=2$) e concentração `dir_b_alpha` em log-uniforme $[0.05, 5.0]$ (cobre `max_share` de $1/n$ até $\sim 0.85$).

## 2. Encoder novo — `encoder_high_dim`

### 2.1 Estrutura

```python
@dataclass
class HighDimParams:
    rho_VV, rho_HH, lambda_V, alpha_H, pi_H: float    # escalares (idênticos ao paper)
    a_vh_max, a_hv_max: float                          # bounds das matrizes cruzadas
    dir_AVV_alpha, dir_AHH_alpha: float                # Dirichlet por linha (default 1.0)
    dir_b_alpha: float                                 # log-uniforme em [0.05, 5.0]
    dir_lH_alpha, dir_lV_alpha, dir_qH_alpha: float    # default 2.0
    sum_b: float = 0.5                                 # FIXO (norma paper n=2)
    mean_lH, mean_lV, mean_qH: float                   # per-componente, sums = n * mean
    eta_strength, eps_strength: float                  # cenários B/C/D
```

### 2.2 Construção determinística (dado `params`)

| primitivo | construção |
| --- | --- |
| $A_{VV}$ | linha por linha $\sim$ Dirichlet$(\alpha)$, escalado globalmente para $\rho(A_{VV}) = \rho_{VV}^{\text{target}}$ |
| $A_{HH}$ | idem |
| $A_{VH}$ | uniform $\times$ `a_vh_max / n_H` (per-elemento $O(1/n_H)$) |
| $\tilde A_{HV}$ | idem com `a_hv_max / n_H` |
| $b_{\min}$ | Dirichlet$(\alpha)$ clip $\times$ `sum_b` (clip + renorm para evitar reject em alpha baixo) |
| $q_H$ | Dirichlet$(\alpha) \times (n_H \cdot \texttt{mean\_qH})$ |
| $l_H$ | Dirichlet$(\alpha) \times (n_H \cdot \texttt{mean\_lH})$ |
| $\tilde l_V$ | Dirichlet$(\alpha) \times (n_V \cdot \texttt{mean\_lV})$ |
| $\eta_{\text{compose}}$ | uniform$(0.5, 1.5)$ normalizado para mean $= 1$ |
| $q_V$ | derivado materialmente: $q_V = (I - A_{VV})^{-1} A_{VH} q_H$ |

### 2.3 Hedge no solver — sub-relaxação no inner loop

Mesmo com priors corrigidos, o ponto fixo de basket-endogenization pode oscilar em alta-dim. Aplicamos sub-relaxação na atualização $b_H$:

```python
b_H_target = b_min + pi_H * alpha_H * (Sigma_H/L_H) * eta_compose
b_H_next = (1 - w) * b_H_loc + w * b_H_target    # w = 0.1
```

Sweep empírico em $n_H = 20$: $w = 0.1$ maximiza taxa de aceitação ($10/200 = 5\%$) contra $w = 1.0$ ($0/200$) e $w = 0.3$ ($1/200$).

### 2.4 Estratégia de amostragem (`sample_uniform_K_high_dim`)

Em economias aleatórias puras, muitas têm $\chi_0 < 0.40$ (cláusula de $K_{\text{composite}}$). Para aumentar admissão sem viesar Q8:

- 30% boost de concentração de cesta (`dir_b_alpha` baixo)
- 30% boost de $\chi_0$ alto (`a_vh_max`, `lambda_V` no quartil superior)
- 20% ambos
- 20% sem boost

Boosting em parâmetros **estruturais** (não em $\pi_H$ nem em $\rho_{VV}$) mantém a varredura **honesta** sobre o sinal de $\partial \chi/\partial \pi_H$.

## 3. Resultados de admissão

### 3.1 Sanity check (n_target = 30)

(Resultados completos em `20-obs4-results-n5-n10-n20.csv` e `20-obs4-admission-stats.json`.)

| $n_H$ | aceitos / tentados | taxa | tempo | mediana `dchi/dpi_H` | violations $\leq 0$ | max_share max |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 30/134 | 22.4% | 6.7s | 0.226 | 0/30 | 0.814 |
| 10 | 30/151 | 19.9% | 7.5s | 0.315 | 0/30 | 0.845 |
| 20 | 30/296 | 10.1% | 14.2s | 0.306 | 0/30 | 0.738 |

**Comparação com encoder herdado** (Frente D, summary.json):

| | encoder herdado | encoder novo |
| --- | --- | --- |
| $n_H=5$, aceitos | 9 (em 480s) | 30 (em ~7s) |
| $n_H=20$, aceitos | 0/11902 | 30/296 (~10%) |
| `max_share` máximo | 0.41 (n=5) | 0.81 (n=5), 0.84 (n=10), 0.74 (n=20) |

A frontier $K_{\text{composite}}$ (ii) — `max_share \leq 0.85$ — agora é **explorada** em todas as dimensões. No encoder herdado, era vacuosa em $n > 2$.

### 3.2 Sweep de produção

Targets atendidos: $n=5$ ≥ 200, $n=10$ ≥ 100, $n=20$ ≥ 50. Logs em `20-obs4-run.log`.

| $n_H$ | aceitos | tentados | acc.rate | tempo | mediana `dchi` | min `dchi` | max `dchi` | violations $\leq 0$ | max_share max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5  | 200 | 900 | 22.2% | 43s | 0.222 | 0.0064 | 1.246 | **0/200** | 0.848 |
| 10 | 100 | 427 | 23.4% | 23s | 0.275 | 0.0290 | 1.222 | **0/100** | 0.845 |
| 20 |  50 | 435 | 11.5% | 21s | 0.309 | 0.0153 | 1.765 | **0/50**  | 0.818 |

Razões de rejeição em $n_H = 20$ (435 tentadas):

| razão | n |
| --- | --- |
| `econ_None` (Dirichlet sat) | 0 |
| `max_share > 0.85` | 12 |
| `solver_None` | 123 |
| `r_V` ou `r_H` $\leq 10^{-6}$ | 42 |
| $\Sigma$ negativo | 0 |
| `chi_0 < 0.40` | 208 |
| **aceitos** | **50** |

Compare com encoder herdado: 0 aceitos em 11.902 tentativas. **Encoder novo destrava completamente $n_H = 20$.**

### 3.3 Cobertura $K_{\text{composite}}$ e fronteira max_share

| $n_H$ | frac max_share $\geq 0.7$ | frac max_share $\geq 0.5$ | frac $\rho_{VV} \geq 0.85$ | frac $\pi_H \leq 0.30$ |
| --- | --- | --- | --- | --- |
| 5 | 21% | 50% | 8.5% | 16% |
| 10 | 13% | 34% | 3.0% | 16% |
| 20 | 6% | 22% | 12% | 22% |

A fronteira max_share $\sim 0.85$ é alcançada em **todas** as dimensões. No encoder herdado, max_share max em $n=5$ era 0.41 — fronteira **vacuosa**. Cobertura agora é representativa.

## 4. Q8 em alta dimensão sob encoder novo

Em todas as amostras admitidas (sanity + sweep), `dchi/dpi_H > 0`. Zero violações em $n_H \in \{5, 10, 20\}$.

Distribuição de `dchi/dpi_H` (sanity, todas as dimensões juntas):
- min ≈ 0.015
- mediana ≈ 0.27
- max ≈ 1.68

Magnitude similar à observada em $n=2$ (`q8_paper_atualizado.md`: dchi típico ∈ [0.1, 1.2]). **Q8 não é artefato dimensional** sob $K_{\text{composite}}$ estrutural, conforme tese do Lemma A com cesta linear.

## 5. Channel B em $n_H = 5$

Busca adversarial dirigida (boost simultâneo: $\rho_{VV} \in [0.85, 0.95]$, $\pi_H \in [0.05, 0.30]$, cesta concentrada) em $n_H = n_V = 5$. Resultados em `20-obs4-channelB-n5.json`.

| | valor |
| --- | --- |
| tentadas | 3.249 |
| K-feasible (em $K_{\text{composite}}$) | 200 |
| amostras com `dchi/dpi_H` finito | 200 |
| violations $\leq 0$ | **0/200** |
| min `dchi` | 0.0134 |
| mediana `dchi` | 0.456 |
| max `dchi` | 1.265 |
| $\rho_{VV}$ atingido (range) | $[0.851, 0.950]$ |
| $\pi_H$ atingido (range) | $[0.053, 0.300]$ |
| max_share atingido (range) | $[0.313, 0.849]$ |
| $\chi_0$ atingido (range) | $[0.401, 0.979]$ |

**Achado:** Channel B **não manifesta** em $n_H = 5$ sob $K_{\text{composite}}$. Mesmo no canto adversarial $\{\rho_{VV} \in [0.85, 0.95], \pi_H \leq 0.30, \text{max\_share} \to 0.85\}$, todas as 200 amostras têm $\partial \chi/\partial \pi_H > 0$ com magnitude mínima $0.013$.

Esse achado é consistente com a hipótese da crítica em `16-critic2.md` (linha 149): em $n \geq 3$, autovalores subdominantes da matriz $A_{VV}$ contribuem materialmente, **diluindo** a contribuição da raiz dominante que era load-bearing em Channel B em $n=2$. O termo $\varepsilon \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h$ que era um escalar em $n=2$ vira soma vetorial direcional em $n > 2$, perdendo o efeito de canal.

**Caveat:** os 200 samples são uniformes (boost dirigido, não otimização). Não excluímos a existência de um needle isolado descoberto via CMA-ES adversarial em $n_H = 5$. Mas a varredura cobriu o canto declaradamente adversarial com bandas plausíveis e zero violações é evidência forte.

## 6. Limitações

- **Encoder novo não é o encoder do paper $n = 2$.** Para $n_H = 2$, dirichlet com mean per-componente é equivalente a sigmoid se calibrado: `mean_qH = 1, n_H = 2 → sum_qH = 2`, idêntico ao default sigmoid. Logo, baseline é coerente.
- **Sub-relaxação no solver muda o iterate, não o ponto fixo.** O ponto fixo de basket-endogenization é o mesmo; sub-relaxação só estabiliza a convergência. Q8 é sobre o sinal de $\partial \chi/\partial \pi_H$ no ponto fixo, então o sinal não é alterado.
- **Cobertura adversarial CMA-ES não foi rodada** nesta Frente. Sample uniforme com boost cobre fronteiras de $K$ mas não otimiza explicitamente $\partial \chi/\partial \pi_H$. Isso fica para Frente Obstáculo 5/6 ou continuação direta.
- **Channel B é heurístico.** Sem CMA-ES adversarial, podemos não atingir o pior canto do espaço; mas se com 200 amostras boost'adas zero violations, é evidência forte de robustez em $n > 2$.

## 7. Próximos passos

1. **CMA-ES adversarial em $n_H = 5, 10, 20$** com encoder novo + sub-relaxação no solver. Orçamento sugerido: 2000 evals/run, restarts = 3, sep-CMA em $n_H = 20$.
2. **Estender Channel B a $n_H = 10, 20$** se tempo permitir.
3. **Atualizar paper formal $\S B.14$** com nota sobre dimensional-scaling sob encoder novo: Lemma A + Q8 numérico válidos em $n_H \in \{2, 5, 10, 20\}$, fronteira max_share testada.

## 8. Memo final (250 palavras)

A Frente Obstáculo 4 destrava o teste de Q8 em alta dimensão. O encoder herdado de $n=2$ admitia 0 economias em $n_H = 20$ (11.902 tentativas, todas rejeitadas via `solver_None`). Diagnóstico: três escalas mal-calibradas dimensionalmente — `p_V_AVH` cresce com $n_V$, `b_min` rescalado por $2/n_H$ fica trivialmente pequeno, `Sigma_H/L_H` explode em alta-dim. O resultado é overshoot do ponto fixo de basket-endogenization, e o iterate cai em atrator degenerado com $r_H \to 0$.

O encoder novo (`encoder_high_dim`) usa Dirichlet por linha em $A_{VV}, A_{HH}$ (autovalor controlado), per-elemento $1/n_H$ em $A_{VH}, A_{HV}$ (coluna-soma $O(1)$), e per-componente constante em $q_H, l_H$ (somas $O(n_H)$ — preservando $\Sigma_H/L_H = O(1)$). Sub-relaxação $w=0.1$ no inner loop estabiliza a convergência sem alterar o ponto fixo.

Resultado: aceitação de 22% em $n=5$, 23% em $n=10$, 11% em $n=20$, com a fronteira max_share $\to 0.85$ explorada em todas as dimensões (no encoder herdado era vacuosa em $n>2$). Em 350 amostras totais sob $K_{\text{composite}}$, **zero violações de Q8**. `dchi/dpi_H` mínimo: $0.006$ em $n=5$, $0.029$ em $n=10$, $0.015$ em $n=20$.

Channel B em $n_H = 5$: 200 amostras adversariais ($\rho_{VV} \in [0.85, 0.95]$, $\pi_H \leq 0.30$, max_share $\to 0.85$), também **zero violações**, min `dchi` = 0.013. Canal B aparentemente não manifesta em $n>2$ — consistente com diluição espectral por autovalores subdominantes.

Próximo passo natural: CMA-ES adversarial sobre o encoder novo em $n=5,10,20$ para confirmar ausência de needle isolado.

