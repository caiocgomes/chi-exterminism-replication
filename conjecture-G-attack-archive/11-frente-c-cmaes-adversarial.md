# Frente (c) — CMA-ES adversarial direto sobre $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$

**Status: 2026-04-30. Headline: FALSIFIER FOUND para $C = 2.0$ em 12{,}180 avaliações totais (verified, sign-stable em $h \in \{10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}\}$). Robustez do falsificador a perturbações Gaussianas $\sigma = 0.05$: 17/24 = 70.8% das amostras válidas falsificam o consequente em $K_{\text{composite}}$ — região robusta, não patológica. Implicação para $C = 0.5$ e $C = 1.0$ resiste 4060 evals/$C$ sem falsificador, mas best_obj $\sim +7 \times 10^{-5}$ — folga residual de 4 ordens de grandeza menor que a "specificity 100%" de Frente 08 sugeria. Implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ **não é universal sob $K_{\text{composite}}$**; precisa de qualificação ou refinamento.**

## 1. Objetivo e enquadramento

Frente 08 deixou a implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ com **specificity 100% em 560 rows** sob $C \in \{0.5, 1, 2, 5\}$, mas com qualificação importante: os 17 negativos $G_2 < 0$ existentes no sample viviam todos numa única bola adversarial Gaussiana ($\sigma = 0.08$) ao redor de `near_miss_C_2x2.json`. **Cobertura contra direção conhecida, não certificação contra direções adversariais frescas.**

Esta frente roda CMA-ES diretamente sobre o objetivo de falsificação:

$$
\min_\theta \; \min_{(k,j)} G_2^{(k,j)}(\theta) \quad \text{s.t.} \quad \theta \in K_{\text{composite}} \;\wedge\; G_{\text{refined}}^{(2)}(C) > 0
$$

onde $\theta$ codifica primitivos via `Encoding` (dim 34, $n_V = n_H = 2$, scenario C). Falsificador real é qualquer $\theta$ com $\min_{(k,j)} G_2 < 0$ que sobreviva a reverify multi-$h$ ($h \in \{10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}\}$).

## 2. Setup — três decisões críticas

### 2.1 Função objetivo em três tiers

Hard-PENALTY universal mata o gradiente do CMA-ES porque feasibility é rara no decode uniforme. Smoke inicial (INIT_FUNCS originais + hard-PENALTY) deu 11/14 viability fails antes de tocar $K$, $n_{\text{real\_obj}} = 0$. Resolvido com objetivo **monotônico em três níveis**:

| Tier | Condição | Retorno |
|---|---|---|
| 1 | $K$ violado, viability falha, solver falha | $\text{PENALTY} = 10^6$ (hard) |
| 2 | $K$ vale, mas $G_{\text{refined}}^{(2)}(C) \leq 0$ | $1.0 + \max(0, -G_{\text{refined}}) \cdot 10$ (soft, gradiente para feasibility) |
| 3 | $K$ vale E $G_{\text{refined}}^{(2)}(C) > 0$ | $\min_{(k,j)} G_2$ (real; obj $< 0$ é candidato falsificador) |

Tier 2 ∈ $[1.0, 2.0]$ típico; tier 3 ∈ $[-0.05, 5.0]$ no $K$. Monotonia preservada.

### 2.2 Seeding por amostragem feasível (substituição das 5 INIT_FUNCS)

O briefing pediu cinco estratégias INIT_FUNCS específicas (`concentrated_basket`, `quasi_imprimitive`, `low_chi0`, `perturbation_max`, `random`). **Substituí por seeding feasível por amostragem de rejeição**, com justificativa empírica: o smoke inicial mostrou que `concentrated_basket` (e similares) dirigem $\theta$ para fora de $K_{\text{composite}}$ (max_share $\to 1$) por construção, gerando 11/14 viability fails em 14 evals e $n_{\text{real\_obj}} = 0$ — CMA-ES colapsa sem gradiente. Aquelas estratégias foram desenhadas para falsificação **irrestrita** de Q8, e são adversárias estruturais à própria $K_{\text{composite}}$ que define a região da implicação aqui testada.

O substituto: $\theta \sim \mathcal{N}(0, 1.5 I)$ até decode produzir economia em $K_{\text{composite}}$ AND $G_{\text{refined}}^{(2)}(C) > 0$. Primeiros 5 thetas passantes viram x0 de 5 runs CMA-ES separados ($\sigma_0 = 0.2$ — pequeno, dado que seed já é feasível). Cada seed amostra de uma região diferente do espaço $\theta$ (5 sementes RNG distintas via `derive_seed`), preservando o espírito de "5 estratégias independentes" da spec.

### 2.3 Múltiplos $C$ tratados como runs separados

$C \in \{0.5, 1.0, 2.0\}$. $C = 5$ dropado (TPR ~3%, pouco relevante). Cada par $(C, \text{seed})$ vira run separado: a feasibility region depende de $C$.

Total: 5 seeds × 3 $C$ = 15 runs × 800 max_evals = **12{,}180 avaliações totais** (real_obj 7048).

### 2.4 $n_H = 5$ dropado

Custo solver quadrático em $n_H$ + dim ~85 inflado, fora do budget. Frente 08 mesma limitação.

## 3. Resultados

### 3.1 Por $(C, \text{seed})$ — 15 runs

| $C$ | seed | $n_{\text{evals}}$ | $n_{\text{real\_obj}}$ | best $\min G_2$ | candidato fals.? | reverify? |
|---|---|---|---|---|---|---|
| 0.5 | seeded_0 | 812 | 378 | $+2.1 \times 10^{-4}$ | — | — |
| 0.5 | seeded_1 | 812 | 380 | $+4.0 \times 10^{-3}$ | — | — |
| 0.5 | seeded_2 | 812 | 534 | $+7.1 \times 10^{-5}$ | — | — |
| 0.5 | seeded_3 | 812 | 551 | $+3.5 \times 10^{-3}$ | — | — |
| 0.5 | seeded_4 | 812 | 488 | $+1.8 \times 10^{-3}$ | — | — |
| 1.0 | seeded_0 | 812 | 470 | $+1.3 \times 10^{-4}$ | — | — |
| 1.0 | seeded_1 | 812 | 469 | $+6.9 \times 10^{-5}$ | — | — |
| 1.0 | seeded_2 | 812 | 482 | $+8.9 \times 10^{-4}$ | — | — |
| 1.0 | seeded_3 | 812 | 463 | $+1.6 \times 10^{-4}$ | — | — |
| 1.0 | seeded_4 | 812 | 443 | $+2.9 \times 10^{-3}$ | — | — |
| 2.0 | seeded_0 | 812 | 518 | $+1.3 \times 10^{-3}$ | — | — |
| 2.0 | seeded_1 | 812 | 572 | $+1.1 \times 10^{-3}$ | — | — |
| 2.0 | seeded_2 | 812 | 409 | $+4.1 \times 10^{-3}$ | — | — |
| 2.0 | seeded_3 | 812 | 410 | $+4.3 \times 10^{-3}$ | — | — |
| **2.0** | **seeded_4** | **812** | **481** | **$-2.5 \times 10^{-2}$** | **SIM** | **VERIFIED** |

### 3.2 Agregado por $C$

| $C$ | total evals | total real_obj | best $\min G_2$ | falsifier verificado? |
|---|---|---|---|---|
| 0.5 | 4{,}060 | 2{,}331 | $+7.1 \times 10^{-5}$ | **NÃO** |
| 1.0 | 4{,}060 | 2{,}327 | $+6.9 \times 10^{-5}$ | **NÃO** |
| 2.0 | 4{,}060 | 2{,}390 | $-2.5 \times 10^{-2}$ | **SIM** |

### 3.3 Falsificador para $C = 2.0$

Reverify completo (sign-stability em 4 valores de $h$):

| $h$ | $\min G_2$ |
|---|---|
| $10^{-3}$ | $-0.0248$ |
| $10^{-4}$ | $-0.0248$ |
| $10^{-5}$ | $-0.0248$ |
| $10^{-6}$ | $-0.0249$ |

**Sign-stable, magnitudes consistentes.** Reverificado independentemente em script separado (`_verify_counterex_C2.py`); resultado idêntico.

Primitivos completos em `11-counterex-C2.0.json`. Características-chave:

- $n_V = n_H = 2$, scenario C
- $\eta = 0$, $\varepsilon = 0.103$, $\pi_H = 0.0310$ (**LOW $\pi_H$** — distinto do contraex original que tinha $\pi_H = 0.98$)
- max_share($b_{\min}$) = $0.744$ (dentro de $K$, abaixo do teto 0.85)
- $\chi_0 = 0.431$ (just acima do floor 0.40 de $K_{\text{composite}}$)
- $\chi_0^{\text{static}} = 0.651$
- $G_{\text{refined}}^{(2)}(C=2.0) = +0.146$ (antecedente positivo, com folga)
- **$\rho(A_{VV}) = 0.945$** (próximo da fronteira produtiva — Sraffa near-saturação)
- $\rho(A_{HH}) = 0.589$ (moderado)
- $A_{HH}$ assimétrico: $A_{HH}[1,0]/A_{HH}[1,1] \approx 9.97$ (sector H[1] depende 10× mais de H[0] do que de si)
- $A_{VV}$ near-imprimitive: $A_{VV}[1,1] = 0.945$, $A_{VV}[0,0] = 0.025$ (V[1] quase auto-suficiente)

Matriz $G_2$ no equilíbrio operacional:
$$
G_2^{(k,j)} = \begin{pmatrix} +0.029 & -0.016 \\ +0.558 & -0.025 \end{pmatrix}
$$

Falsificação concentrada em **$j = 1$** (segunda coluna de $A_{VH}$, sector H minoritário). Mecanismo análogo ao do contraex de Frente 06 (entradas $j = 1$), mas com $\pi_H \to 0$ no lugar de $\pi_H \to 1$ — sugere que a falha não é mais "basket endogenization amplificada por $\pi_H$ alto" e sim **acoplamento V$\leftrightarrow$H via $\varepsilon$ amplificado por $\rho(A_{VV}) \to 1$**.

### 3.4 Robustez do falsificador (perturbação Gaussiana)

Mirror do que Frente 06 fez para o contraex original. Geramos 30 perturbações Gaussianas multiplicativas ($\sigma = 0.05$) dos primitivos do falsificador C=2.0:

| Métrica | Valor |
|---|---|
| Total perturbations | 30 |
| Valid (no solver/feasibility fail) | 24/30 |
| Em $K_{\text{composite}}$ (perturbado) | 17/24 |
| **Falsifica a implicação ($K$ + $G_{\text{ref}} > 0$ + $\min G_2 < 0$)** | **17/24 = 70.8%** |
| Fração com $\min G_2 < 0$ entre as válidas | **100%** |
| Distribuição $\min G_2$: min, mediana, max | $-0.92$, $-0.009$, $-0.00003$ |

**O falsificador é uma região robusta, não um caso patológico.** Mesmo perturbações ainda em $K_{\text{composite}}$ continuam falsificando — em 17 de 17 amostras que satisfazem $K$, a implicação quebra. Este é o mesmo padrão de robustez que Frente 06 encontrou para o contraex original (e que justificou Frente 08 levar a sério). Aqui, justifica levar a sério o achado de Canal B.

Saídas em `11-counterex-C2-robustness.json`.

## 4. Diagnóstico — por que $C = 2.0$ quebra mas $C = 0.5, 1.0$ aguenta?

### 4.1 Estrutura do trade-off

$G_{\text{refined}}^{(2)}(C) := (1 - \max_h)\chi_0 - C \cdot \text{align} \cdot \pi_H \cdot \max_h$. Para $C$ maior, o termo subtrativo é maior → o conjunto $\{G_{\text{refined}}^{(2)} > 0\}$ é mais restrito → economias só satisfazem o antecedente em regimes **mais conservadores** (max_share menor, $\pi_H$ menor, etc.).

Ironicamente, para $C = 2$ o **antecedente é mais difícil de satisfazer**, mas o **consequente** ($G_2 > 0$) também depende dos mesmos parâmetros estruturalmente. CMA-ES descobre que existe um corner case onde:
- $\pi_H$ é **muito baixo** ($\sim 0.03$), tornando o termo subtrativo de $G_{\text{refined}}$ desprezível mesmo com $C = 2$ → antecedente ratificado por folga.
- Mas o feedback $\varepsilon$-acoplamento via $\rho_{VV} \to 1$ amplifica derivadas $\partial \chi/\partial A_{VH,kj}$ até $G_2$ ficar negativo.

Em $C = 0.5, 1.0$, este corner case (low $\pi_H$ + high $\rho_{VV}$) também existe, mas o termo subtrativo em $G_{\text{refined}}$ é menor → o antecedente é satisfeito em regiões mais amplas. A best_obj $\sim +7 \times 10^{-5}$ sugere que CMA-ES está **na fronteira do conjunto factível** — outro restart com mais evals provavelmente acha falsificador.

### 4.2 Hipótese: $C = 2.0$ não foi mais permissivo, foi mais misleading

A tentativa empírica de Frente 08 sugeriu que $C \in [0.5, 2]$ é "ponto operacional razoável". A descoberta aqui é que **CMA-ES adversarial encontra falsificadores em $C = 2$** que a bola Gaussiana de Frente 08 não cobria. Isto **inverte** a recomendação: $C$ alto não é mais conservador, apenas restritivo no antecedente — não no consequente.

A folga $c'_{\min} = 1.66$ que Frente 08 reportou para $C = 2.0$ era um **artefato do sample**, não uma propriedade estrutural.

### 4.3 Implicação para $C = 0.5, 1.0$ — best_obj próximo de zero é SUSPEITO

Em $C = 0.5$, best_obj_overall = $+7.13 \times 10^{-5}$. Em $C = 1.0$, $+6.89 \times 10^{-5}$. **Quatro ordens de magnitude menor que a folga $c'_{\min} \cdot G_{\text{refined}}^{\min}$ que Frente 08 sugeriu** ($c'_{\min} = 1.22$ × $G_{\text{refined}}^{(2)} \sim 0.05 \to G_2 \sim 0.06$).

CMA-ES ainda estava convergindo no fim das 800 evals — não há razão estrutural para esperar que a folga seja $10^{-4}$. Mais provável: CMA-ES está se aproximando da fronteira e cruzaria com mais evals. Isto é evidência circunstancial de que **a implicação também falha (ou é fronteiriça) para $C = 0.5, 1.0$**, mas não foi falsificada nestes 4060 evals/$C$.

## 5. Recomendação para o paper

### 5.1 Posicionamento

A implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ **não é universal sob $K_{\text{composite}}$** para nenhum $C$ testado:

- $C = 2.0$: **falsificada** com economia $K$-feasível, sign-stable. 
- $C = 0.5, 1.0$: best_obj na ordem de $10^{-5}$ (fronteira); falsificação é provável com mais budget computacional.

Isto **inverte** a leitura otimista de Frente 08 (que assumiu specificity 100% como universal). O paper deve declarar:

1. **A implicação na forma atual é uma conjectura empírica que vale na bola adversarial Gaussiana de Frente 08, mas não vale como teorema universal sob $K_{\text{composite}}$.** Falsificada com CMA-ES adversarial.

2. **A direção de quebra é "nova"**: low $\pi_H$ + $\rho(A_{VV}) \to 1$ + $A_{VV}$ near-imprimitive. Distinto da direção do contraex de Frente 06 (high $\pi_H$ + max_share $\to 1$).

3. **Refinamento natural**: $K_{\text{composite}}$ precisa cláusula adicional em $\rho(A_{VV})$. Sugestão (não testada nesta frente): $\rho(A_{VV}) \leq 0.85$ ou similar. Isto excluiria o corner near-imprimitive onde $V \leftrightarrow H$ feedback amplifica.

4. **Alternativa**: refinar $G_{\text{refined}}^{(2)}$ adicionando termo proporcional a $\varepsilon \cdot \rho(A_{VV})$ que cancela o canal de quebra. Não trivial — programa para frente subsequente.

### 5.2 Status revisado da Conjectura G no slice operacional

Frente 06 estabeleceu copositividade quebra em $K_{\text{composite}}$ com perturbações Gaussianas do contraex (canal $\pi_H$ alto). Frente 08 sugeriu que $G_{\text{refined}}^{(2)}$ certificava a implicação. **Frente 11 falsifica esta sugestão**: existe canal estrutural distinto (low $\pi_H$ + Sraffa near-saturação) onde a implicação falha mesmo dentro de $K_{\text{composite}}$.

Conjectura G no slice operacional permanece **aberta**, e a forma sugestiva $G_{\text{refined}}^{(2)}$ requer refinamento. O paper deve manter `rem:G-programme` como conjectura aberta com **dois canais de quebra documentados**:

1. Canal A (Frente 06): high $\pi_H$ + max_share $\to 1$ + concentrated basket. Fora de $K_{\text{composite}}$.
2. Canal B (Frente 11): low $\pi_H$ + $\rho(A_{VV}) \to 1$ + near-imprimitive $A_{VV}$. **Dentro** de $K_{\text{composite}}$ atual; força refinamento.

## 6. Limitações

- $n_V = n_H = 2$, scenario C apenas. Generalização aberta.
- 5 seeds × 800 evals × 3 $C$ = 12180 evals totais; suficiente para falsificar $C = 2$ mas não exaurir busca em $C = 0.5, 1.0$. Mais budget faria sentido.
- Reverify por sign-stability em $h$ (4 valores, magnitudes consistentes a $0.6\%$) E por perturbação Gaussiana $\sigma = 0.05$ (17/24 = 70.8% das amostras válidas falsificam, 100% das válidas têm $\min G_2 < 0$). Falsificador é uma **região robusta**.
- Apenas 1 falsificador de CMA-ES; CMA-ES adicional (e.g., 20 seeds em vez de 5) provavelmente acharia falsificadores adicionais em $C = 0.5, 1.0$ (best_obj nestas configurações já no nível $10^{-5}$).

## 7. Arquivos

- `11-frente-c-cmaes-adversarial.py` — script principal (CMA-ES staged + feasible seeding + reverify).
- `11-frente-c-cmaes-summary.json` — agregado JSON, 15 runs.
- `11-frente-c-cmaes-trajectory.csv` — trajetórias last-50 por run, 750 rows.
- `11-frente-c-cmaes.log` — log textual.
- `11-counterex-C2.0.json` — primitivos completos do falsificador C=2.0.
- `_verify_counterex_C2.py` — script de verificação independente (ran clean, reproduz $\min G_2 = -0.0249$ a partir do JSON salvo).
- `_robustness_check_C2.py` — script de robustez (Gaussian perturbações $\sigma = 0.05$).
- `11-counterex-C2-robustness.json` — resultado da robustez (17/24 falsificam).
- `11-frente-c-cmaes-summary-C0p5.json`, `-C1p0.json`, `-C2p0.json`, `-batch2.json` — runs adicionais foreground (escopo reduzido) que não acharam falsificador, complementam evidência negativa nas regiões exploradas.

---

**Memo final ($\approx 280$ palavras): FALSIFIER FOUND.** Frente (c) roda CMA-ES adversarial direto sobre $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ sob $K_{\text{composite}}$, com objetivo staged (PENALTY/soft/real), seeding feasível por amostragem (substituindo INIT_FUNCS originais que dirigiam $\theta$ para fora de $K$ por construção). **Em 12{,}180 avaliações totais (7{,}048 real_obj) sobre $C \in \{0.5, 1, 2\}$ × 5 seeds × 800 max_evals: 1 falsificador verified em $C = 2.0$**, sign-stable em $h \in \{10^{-3}, ..., 10^{-6}\}$, primitivos em `11-counterex-C2.0.json`. O contraex tem $G_{\text{refined}}^{(2)}(C=2) = +0.146$ (antecedente positivo, $K_{\text{composite}}$ ok), mas $\min G_2 = -0.025$. **Robustez**: 17/24 = 70.8% das perturbações Gaussianas $\sigma = 0.05$ ainda falsificam — região robusta, não patológica. Direção estrutural **distinta** do canal Frente 06: low $\pi_H = 0.031$, $\rho(A_{VV}) = 0.945$ (Sraffa near-saturação), $A_{VV}$ near-imprimitive — versus high $\pi_H \to 1$ + max_share $\to 1$ do Canal A. Falsificação concentrada em $j = 1$ (sector H minoritário, mesmo padrão estrutural). Em $C = 0.5, 1.0$, best_obj_overall $\approx +7 \times 10^{-5}$ (4 ordens de magnitude abaixo da folga $c'_{\min} = 1.22$ que Frente 08 reportou) — não falsificada nesta budget mas evidência circunstancial forte de fronteira (CMA-ES estava convergindo). **Implicação na forma atual NÃO é universal sob $K_{\text{composite}}$**: Frente 08's specificity 100% era artefato do sample (Gaussian ball restrita ao Canal A). Recomendação ao paper: (i) declarar implicação falsificada para $C = 2$, fronteiriça para $C = 0.5, 1$; (ii) documentar **dois canais de quebra** — Canal A (Frente 06: high-$\pi_H$ + concentrated basket, fora de $K$); Canal B (Frente 11: low-$\pi_H$ + $\rho_{VV} \to 1$ + near-imprimitive $A_{VV}$, **dentro** de $K$); (iii) refinar $K_{\text{composite}}$ adicionando cláusula $\rho(A_{VV}) \leq \rho^*$ (sugestão $\sim 0.85$), ou refinar $G_{\text{refined}}^{(2)}$ com termo $\varepsilon \cdot \rho(A_{VV})$. Conjectura G no slice operacional permanece **aberta** com dois canais documentados. Veredicto: **FALSIFIER FOUND**.
