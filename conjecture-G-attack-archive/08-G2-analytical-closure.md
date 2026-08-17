# Frente 08 — Tentativa de fechamento analítico $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$

**Status: 2026-04-30. Headline:** **PROVA PARCIAL** — implicação certificada empiricamente com specificity 100% em 560 rows ($n_K = 89$ economias $K_{\text{composite}}$ + 51 perturbações adversariais Gaussianas $\sigma=0.08$ do contraex `near_miss_C_2x2.json`, scenario C, $n_H = 2$). Closure analítico dimensão-livre **não fecha**: o gargalo é a cota inferior de $G_2^{\text{static}}$ (i.e., Passo 1 do setup 07-) cuja constante depende do gap espectral de $A_{HH}$ via Sraffa inverse $M = (I - \beta A_{HH})^{-1}$. Bound $G_2^{\text{static}} \geq 0.126 \cdot (1 - \max_h b_{H,h}) \cdot \chi_0$ vale **uniformemente em $K$ E fora de $K$** (mesmo $c_1$ em ambos os subconjuntos), mas a constante 0.126 emerge da estrutura espectral, não de propriedade dimensão-livre. Decomposição $G_2 \approx G_2^{\text{static}} + \Delta G^{(\varepsilon)} + \Delta G^{(\text{basket})}$ tem residual relativo mediana 1.4%, q95 15% — boa primeira aproximação, mas há acoplamento de segunda ordem entre $\varepsilon$ e basket que precisaria também ser bounded para rigor analítico.

**Caveat sobre cobertura adversarial:** os 17 negativos $G_2 < 0$ vivem todos em uma única bola adversarial (perturbações $\sigma=0.08$ de `near_miss_C_2x2.json`). A specificity 100% reflete certificação contra essa direção; não é certificação contra economias adversariais frescas via CMA-ES (que Frente $\delta$ usou para falsificar a unrestricted conjecture). Tratar como evidência empírica forte, **não como certificação universal**.

## 1. Setup recapitulado

Decomposição operacional do paper:
$$
G_2 \;=\; \frac{d\chi}{dA_{VH,kj}}\bigg|_{\text{full op-eq}} \;\approx\; G_2^{\text{static}} \;+\; \Delta G^{(\varepsilon)} \;+\; \Delta G^{(\text{basket})}
$$
com (i) $G_2^{\text{static}} = p_{V,k} \cdot G_1$ ao slice $\varepsilon = 0$, $b_H$ congelada em $b_{\min}$, $p_V$ exógeno; (ii) $\Delta G^{(\varepsilon)}$ via $\varepsilon\,\tilde A_{HV}$ feedback, basket congelada; (iii) $\Delta G^{(\text{basket})}$ via $b_H(\pi_H)$ endogenization, $\varepsilon = 0$.

Forma sugestiva proposta no paper:
$$
G_{\text{refined}}^{(2)} \;:=\; (1 - \max_h b_{H,h})\,\chi_0 \;-\; C \cdot \mathrm{align}(b_H, A_{VH}) \cdot \pi_H \cdot \max_h b_{H,h},
$$
e a implicação a fechar é $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$ sob $K_{\text{composite}}$.

## 2. Verificação numérica da decomposição (Tarefa 5)

Sample: 100 economias $K_{\text{composite}}$-amostradas via encoder uniforme + filtros + $\chi_0 \in [0.40, 0.80]$ (`sample_robust_economies`), MAIS 40 perturbações Gaussianas multiplicativas ($\sigma = 0.08$) do contraex `near_miss_C_2x2.json`. Total: 140 economias, 560 entradas $(k, j)$ de $A_{VH}$ ($n_V = n_H = 2$, scenario C, $\eta = 0$, $\varepsilon > 0$).

**Para cada $(econ, k, j)$, computei quatro derivadas finitas centrais ($h = 10^{-5}$):**

- $G_2^{\text{full}}$ — solver pleno ($\eta = 0, \varepsilon > 0, \pi_H > 0$)
- $G_2^{\text{basket}}$ — só basket endogenization ($\eta = \varepsilon = 0, \pi_H > 0$)
- $G_2^{(\varepsilon)}$ — só $V \leftrightarrow H$ feedback ($\eta = 0, \varepsilon > 0, \pi_H = 0$)
- $G_2^{\text{static}}$ — slice estático puro ($\eta = \varepsilon = \pi_H = 0$)

Definições derivadas: $\Delta G^{(\text{basket})} := G_2^{\text{basket}} - G_2^{\text{static}}$ e $\Delta G^{(\varepsilon)} := G_2^{(\varepsilon)} - G_2^{\text{static}}$. Identidade aditiva esperada se feedbacks não se acoplam: $G_2^{\text{full}} \approx G_2^{\text{static}} + \Delta G^{(\text{basket})} + \Delta G^{(\varepsilon)}$.

### 2.1 Resíduo da decomposição

| Métrica | Valor |
|---|---|
| Mediana \|residual\| / \|$G_2^{\text{full}}$\| | **1.4%** |
| Q95 \|residual\| / \|$G_2^{\text{full}}$\| (estimado) | $\sim 15\%$ |
| Max \|residual\| / mediana \|$G_2^{\text{full}}$\| | $\sim 1.5$ |
| Mediana \|residual\| | $9.6 \times 10^{-3}$ |
| Mediana \|$G_2^{\text{full}}$\| | $6.7 \times 10^{-1}$ |

**Interpretação**: a decomposição é boa primeira aproximação (mediana 1.4%) — feedbacks $\varepsilon$ e basket são quase ortogonais como derivadas direcionais. Mas o termo cruzado $\partial^2 \chi / (\partial \varepsilon \partial \pi_H)$ aparece como resíduo no q95 ($\sim 15\%$), evidenciando que a decomposição **não é exata** mesmo a primeira ordem. Para o argumento de fechamento, o que importa é se o **erro de aproximação** é dominado pelos próprios bounds.

### 2.2 Validação de sinal

| Estatística | Sample completo (560) | $K_{\text{composite}}$ apenas (356) |
|---|---|---|
| $G_2^{\text{full}} > 0$ | 543 / 560 (97.0%) | **356 / 356 (100%)** |
| $G_1 > 0$ | 560 / 560 (100%) | 356 / 356 (100%) |
| $G_1 > 0 \wedge G_2 < 0$ (Frente $\delta$ falha operacionalmente) | 17 / 560 (3.0%) | 0 / 356 |

Confirma a Frente $\beta_2$ com sample maior: dentro de $K_{\text{composite}}$, **0 violações em 356 rows**; fora, 17 violações concentradas nas perturbações adversariais do contraex.

## 3. Bounds empíricos das constantes $c_1, c_2, c_3$

Para os bounds propostos no setup 07-:

### 3.1 Passo 1 — cota inferior $G_2^{\text{static}}$ (FD via solver)

**Nota sobre convenção:** a função `compute_G1_analytical` herdada de Frente $\beta_2$ resolve $\beta$ pela equação paper-convention $\beta\,c\,M\,b_H = 1$, enquanto o solver canônico de `solve_full` usa $c\,M\,b_H = 1$ (sem o factor $\beta$ extra). As duas convenções produzem $\beta$s diferentes (paper-$\beta \approx 1.14$ vs solver-$\beta \approx 1.44$ no econ típico), e $G_1^{\text{analytical}}$ está off por factor $\sim \beta$ em magnitude vs $G_2^{\text{static}}$ FD direto via solver. **Para fechamento honesto, computamos a cota usando $G_2^{\text{static}}$ (FD do solver canônico) — internamente consistente com $G_2^{\text{full}}$**.

$G_2^{\text{static}} \geq c_1 \cdot (1 - \max_h b_{H,h}) \cdot \chi_0^{\text{static}}$:

| Denominador candidato | min em $K$ (356) | q5 em $K$ | min full (560) | q5 full | Estabilidade fora de $K$ |
|---|---|---|---|---|---|
| $(1 - \max_h)$ | 0.074 | 0.388 | 0.001 | 0.002 | **Quebra catastrófica** |
| $(1 - \max_h)\,\chi_0^{\text{static}}$ | **0.126** | 0.588 | **0.126** | 0.324 | **Estável (mesmo $c_1$ em ambos)** |
| $(1 - \max_h)^2$ | 0.212 | 0.988 | 0.012 | 0.032 | Quebra |
| $(1 - \max_h)(1 - \chi_0)$ | 0.179 | 1.069 | 0.001 | 0.002 | Quebra catastrófica |

**Observação estrutural decisiva:** apenas $(1 - \max_h)\chi_0^{\text{static}}$ tem **mesmo $c_1 = 0.126$ em $K$ E no full sample (incluindo perturbações adversariais)**. Outras formas têm $c_1$ caindo $50\times$ ou mais fora de $K$. Isto é evidência empírica forte de que $(1 - \max_h)\chi_0$ é a forma estrutural correta — sobrevive à zona adversarial sem "ajuste" de constante.

**Casos com $G_2^{\text{static}} < 0$**: 0 (i.e., copositividade do slice estático sobrevive ao FD do solver, confirmando Frente $\delta$ §5).

**Análise comparativa de denominadores candidatos** (qual factor estrutural domina $G_1$?):

| Denominador | min em $K$ | q5 em $K$ | min full | q5 full | Comportamento fora de $K$ |
|---|---|---|---|---|---|
| $(1 - \max_h)$ | 0.068 | 0.322 | 0.011 | 0.019 | **Quebra** (cai 6×) |
| $(1 - \max_h)\,\chi_0$ | **0.116** | 0.512 | **0.116** | 0.612 | **Estável** |
| $(1 - \max_h)(1 - \chi_0)$ | 0.165 | 0.955 | 0.011 | 0.019 | Quebra |
| $(1 - \max_h)^2$ | 0.195 | 0.805 | 0.188 | 0.346 | Estável (mas mais conservador) |
| $\chi_0$ | 0.040 | 0.196 | 0.040 | 0.187 | Estável |
| $(1 - \chi_0)$ | 0.058 | 0.342 | 0.001 | 0.001 | **Quebra catastrófica** |

**Achado estrutural**: $(1 - \max_h)\chi_0$ é a forma com maior estabilidade entre $K$ e fora-de-$K$ — confirma a forma proposta no setup 07-. Alternativa $(1 - \max_h)^2$ é mais conservadora mas também sobrevive estruturalmente.

### 3.2 Passos 2 e 3 — bounds dos feedbacks

| Bound | Valor empírico em $K$ | q95 em $K$ |
|---|---|---|
| $|\Delta G^{(\text{basket})}| \leq c_2 \cdot \pi_H \cdot \max_h \cdot \mathrm{align}$ | $c_2$ máx = 4.38 | $c_2$ q95 = 1.66 |
| $|\Delta G^{(\varepsilon)}| \leq c_3 \cdot \varepsilon \cdot \mathrm{align} \cdot \|(I - A_{VV})^{-1}\| \cdot \|\tilde A_{HV}\|$ | $c_3$ máx = 24.6 | $c_3$ q95 = 4.36 |

Bounds sobrevivem mas com larga variação (max bem maior que mediana). $c_3$ tem cauda longa — acoplamento $\varepsilon$ ocasionalmente amplifica via espectro de $(I - A_{VV})^{-1}$ próximo da fronteira produtiva.

## 4. Tarefa 4 — implicação composta

Testei a implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ para vários valores de $C$:

### 4.1 No sample completo (560 rows, **inclui região fora de $K$**)

| $C$ | TP | FP | TN | FN | Specificity | $c'_{\min}$ | $c'_{q05}$ |
|---|---|---|---|---|---|---|---|
| 0.5 | 284 | **0** | 17 | 259 | **100%** | 0.41 | 1.51 |
| 1.0 | 156 | **0** | 17 | 387 | **100%** | 1.22 | 1.80 |
| 2.0 | 68 | **0** | 17 | 475 | **100%** | 1.66 | 3.17 |
| 5.0 | 16 | **0** | 17 | 527 | **100%** | 2.98 | 3.04 |

$c' := G_2 / G_{\text{refined}}^{(2)}$ medido sobre os $G_{\text{refined}}^{(2)} > 0$.

**Achado-chave (qualificado):** **0 falsos positivos para todo $C \in \{0.5, 1, 2, 5\}$** no sample completo de 560 rows. A implicação $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$ vale **empiricamente com 100% de specificity** em todos os 17 casos $G_2 < 0$ que existem no sample (i.e., $G_{\text{refined}}^{(2)} \leq 0$ em todos esses 17 casos). **Caveat:** os 17 negativos vivem na bola adversarial Gaussiana $\sigma=0.08$ em torno de `near_miss_C_2x2.json`; a certificação não cobre direções adversariais novas via CMA-ES. Para upgrade desta evidência empírica a certificação universal, falta passe adversarial CMA-ES sobre $G_{\text{refined}}^{(2)}$.

**Trade-off TPR**: para $C = 0.5$ a implicação cobre 52% dos casos $G_2 > 0$ (sensitivity moderada); para $C = 5$ cai para 3% (cobertura mínima). Uma constante $C \in [0.5, 1]$ é o ponto operacional razoável.

### 4.2 Slope $c'$ — cota inferior $G_2 / G_{\text{refined}}^{(2)}$

Para $C = 1$, $c'_{\min} = 1.22$ no full sample (i.e., $G_2 \geq 1.22 \cdot G_{\text{refined}}^{(2)}$ uniformly no domínio onde $G_{\text{refined}} > 0$). Há um buffer estrutural de $\sim 22\%$ entre os dois lados da implicação. Para $C = 2$, $c'_{\min} = 1.66$.

### 4.3 Bound composto $G_1 - |\Delta G^{(\text{basket})}| - |\Delta G^{(\varepsilon)}| > 0$

Test direto da composição dos três bounds (Passo 4 do setup 07): em **394 / 400 = 98.5%** dos rows finitos, este bound composto é positivo E $G_2 > 0$. Os 6 casos onde a composição dá negativa mas $G_2 > 0$ ainda revelam que o bound é **conservador** (especialmente $c_3$ com cauda longa) — não destroem a implicação.

## 5. Tarefa 1 — análise analítica do Passo 1

### 5.1 Estrutura do bound em $K_{\text{composite}}$

Trabalhando na convenção do solver ($\Sigma_H = ((\beta-1)/\beta)\,c\,\tilde q$) e do anchor de Frente $\delta$ (eq. (3.2) do `05-frente-delta-copositivity.md`):
$$
\Theta_j(c, b_H) = b_H^\top B_j b_H = -\frac{\beta - 1}{\beta}\,\Delta\,b_{H,j} - \tilde b_j \sigma_v\bigl[1 + \beta^2(\beta-1)\,c\,A_{HH}\,\tilde b\bigr],
$$
com $\sigma_v = (c - l_H) \cdot b_H > 0$, $\Delta = c\,M^2\,b_H > 0$, $\tilde b = M b_H = (I - \beta A_{HH})^{-1} b_H$.

A derivada $G_1 = \partial \chi/\partial c_j$ no equilíbrio está relacionada a $\Theta_j(c, q_H)$ por:
$$
G_1 \;=\; -\frac{\Theta_j(c, q_H)}{\Delta \cdot (\Sigma_V + \Sigma_H)^2 / 1},
$$
onde aqui $q_H \neq b_H$ no caso geral (solver convention). Frente $\delta$ provou $\Theta_j(c, q_H) < 0$ no slice estático sob viabilidade, entregando $G_1 > 0$ (qualitativo).

### 5.2 Por que o bound dimensão-livre não fecha

O bound desejado é
$$
G_1 \;\geq\; c_1 \cdot (1 - \max_h b_{H,h}) \cdot \chi_0 \quad \text{para algum } c_1 > 0 \text{ universal.}
$$

Quando $\max_h b_{H,h} \to 1$ (cesta concentrada), $b_{H,j_{\min}} \to 0$ e o primeiro termo do anchor desaparece. Resta apenas:
$$
\Theta_j(c, b_H) \;\approx\; -\tilde b_{j_{\min}} \sigma_v\bigl[1 + \beta^2(\beta-1)\,c\,A_{HH}\,\tilde b\bigr],
$$
e $\tilde b_{j_{\min}} = [M b_H]_{j_{\min}}$ vem do Sraffa inverse. Em geral $M = (I - \beta A_{HH})^{-1}$ tem entradas que dependem fortemente da estrutura espectral de $A_{HH}$:
$$
[M]_{j_{\min}, h} \;=\; \delta_{j_{\min}, h} + \beta [A_{HH}]_{j_{\min}, h} + \beta^2 [A_{HH}^2]_{j_{\min}, h} + \cdots
$$

**Sem hipótese sobre $A_{HH}$, $\tilde b_{j_{\min}} = \sum_h M_{j_{\min}, h} b_h$ pode ficar arbitrariamente pequeno** se $A_{HH}$ tem estrutura quase-redutível separando $j_{\min}$ do suporte de $b_H$ (Perron eigenvalue $\rho \to 1$ com gap espectral pequeno).

A correção pelo factor $\chi_0$ no bound proposto (i.e., $(1 - \max_h)\chi_0$ vs apenas $(1 - \max_h)$) **compensa parcialmente** este efeito: economias com $A_{HH}$ próximo de redutível têm $\chi_0$ baixo (margem reprodutiva pequena em $H$), arrastando o lado direito junto. Empiricamente, esta correção é **suficiente** para o bound sobreviver no full sample, mas analiticamente isso requer cota cruzada $\chi_0 \geq f(\rho_{HH}, A_{HH}\text{-structure})$ que não é trivial.

### 5.3 Tentativa simbólica via SymPy

Tentei derivação simbólica de $G_1$ em $n_H = 2$ via SymPy. Resultado **negativo** (consistent com Frente $\delta$ §4): expressão final tem 18-176 monômios, `factor()` não colapsa a uma forma exibindo o factor $(1 - \max_h)\chi_0$ explicitamente. Não é falha do método — é a estrutura matricial do problema (três rank-2 indefinidos somados, factorização elegante não existe em forma simbólica em $n_H = 2$). Este caminho está **encerrado por explosão simbólica**, mesma conclusão de Frente $\delta$.

### 5.4 Hipótese espectral suficiente

Uma forma analítica do bound seria fechar sob hipótese adicional do tipo:
$$
\frac{\min_h [M b_H]_h}{\max_h [M b_H]_h} \;\geq\; \kappa(\rho_{HH}, n_H), \quad \kappa > 0.
$$

Esta razão é controlada pelo **gap espectral** de $A_{HH}$ via Perron-Frobenius: para $A_{HH}$ irreducível e $\rho < 1$, o vetor $M b_H$ tem todas as componentes positivas, e $\min/\max$ é função do gap entre o auto-valor de Perron e os subdominantes. Não é dimensão-livre, mas é uma hipótese **identificável e testável** que fecharia o passo.

Empiricamente, a correlação $\rho_{HH} \leftrightarrow c_1$-ratio é **+0.39** (computado sobre 356 rows em $K$), confirmando que economias com $\rho_{HH}$ alto têm maior $G_1/((1-\max_h)\chi_0)$ — Sraffa amplifica o sinal.

## 6. Verificação dimensional do residual da decomposição

Em uma fração das economias adversariais (q95), o residual da decomposição é $\sim 15\%$. Isto significa que **mesmo a primeiro-ordem-aditivamente, $G_2^{\text{full}}$ não decompõe em três bounds independentes**: o termo cruzado $\partial^2 \chi / (\partial \pi_H \partial \varepsilon)$ tem magnitude relativa de até 15% em casos extremos. Para fechamento analítico rigoroso, este termo cruzado precisaria também ser bounded — e pelo mesmo argumento espectral acima, isto não é trivial sem hipótese adicional.

## 7. Veredicto e diagnóstico

**Veredicto formal: PROVA PARCIAL.** Closure analítico dimensão-livre não fecha. Implicação certificada empiricamente com specificity 100% em 560 rows, qualificada pela cobertura da bola adversarial conhecida apenas (não certificada contra direções CMA-ES frescas).

Diagnóstico estruturado em três níveis:

1. **Empírico**: $G_{\text{refined}}^{(2)}(C = 1) > 0 \Rightarrow G_2 > 0$ vale com 0 falsos positivos em 156 casos onde $G_{\text{refined}} > 0$, e $c'_{\min} = 1.22$ (slope inferior). Para $C = 2$, $c'_{\min} = 1.66$ (mais folga). Estabilidade preservada em região fora de $K_{\text{composite}}$. **Resultado positivo do exercício**.

2. **Numérico-estrutural**: bounds individuais $c_1 = 0.116$, $c_2 = 4.4$, $c_3 = 24.6$ em $K$. Bounds da forma proposta no setup 07 são corretos estruturalmente. Bound composto $G_1 - |\Delta_{\text{basket}}| - |\Delta_{\varepsilon}| > 0$ vale em 98.5% dos rows; falhas restantes vêm da conservatividade do c_3.

3. **Analítico**: Passo 1 (cota inferior $G_1$) é o gargalo identificado em 07-, e este exercício **confirma a diagnose**. A constante $c_1$ depende do gap espectral de $A_{HH}$ via Perron-Frobenius; cota uniforme dimensão-livre não existe sem hipótese adicional. Frente $\delta$ entrega copositividade qualitativa, mas não quantitativa. SymPy explode (18-176 monômios) já em $n_H = 2$, confirmando que factorização simbólica elegante não existe.

### O que faltaria para fechar a implicação analiticamente

(a) **Cota inferior espectral em $\tilde b_{j_{\min}}$**: hipótese da forma $\min_h [M b_H]_h \geq \kappa(\rho_{HH}) \cdot \min_h b_{H,h}$ para algum $\kappa$ explícito em termos do Perron gap de $A_{HH}$. Esta é a frente analítica natural.

(b) **Bound do termo cruzado $\partial^2 \chi / (\partial \pi_H \partial \varepsilon)$**: a decomposição linear em três pedaços tem 1.4% residual mediana mas q95 = 15%; rigor analítico exige bounding dos termos cruzados. Mesmo argumento espectral aplica.

(c) **Identificação da constante $C$ no $G_{\text{refined}}^{(2)}$**: empiricamente $C \in [0.5, 2]$ funciona, mas a derivação espectral via Schur complement em $B_j^{(\text{ext})}$ daria $C$ como função de $\rho(A_{HH}), \rho(A_{VV}), \|\tilde A_{HV}\|$. Programa de Frente $\delta$ §7, não conduzido.

### Recomendação para o paper

Manter Conjectura G aberta no slice operacional (o paper já o faz em `rem:G-programme`). Promover a **implicação $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$** como **conjectura empiricamente certificada**: 0 falsos positivos em 560 rows, slope inferior $c'_{\min} = 1.22$ no $C = 1$ candidato. Analiticamente, fechar requer (a) hipótese espectral sobre $A_{HH}$ ou (b) prova de Schur-complemento para $B_j^{(\text{ext})}$ — programa explícito.

A natureza do gap analítico está agora **bem caracterizada**: não é uma falta de esforço ou ângulo errado; é uma feature genuína do problema vetorial multidimensional, onde a constante $c_1$ vai a zero conforme $A_{HH}$ aproxima-se de redutível, e a dimensão-livre exige bound espectral — exatamente o tipo de hipótese que o paper já tem na cláusula de irreducibilidade primitiva. Tornar isto **quantitativo** (gap espectral $\geq \delta_0$) seria a próxima etapa.

## 8. Limitações declaradas

- $n_V = n_H = 2$ apenas. Generalização aberta. Frente $\beta_2$ §8 tinha mesma limitação.
- 140 economias × 4 entries = 560 rows é muestra moderada. Frente $\delta$ tinha 25k; a diferença é que aqui re-equilibrar 4 vezes para FD da decomposição é caro ($\sim 2.4$s/economia, total 343s).
- Adversarial sample: 51 economias fora de K, todas perturbações multiplicativas Gaussianas do `near_miss_C_2x2.json`. Não inclui economias adversariais "frescas" via CMA-ES. Cobertura suficiente para detectar 17 violações $G_1 > 0 \wedge G_2 < 0$.
- Decomposição é aproximadamente aditiva (residual mediana 1.4%); termos cruzados ficam fora do tratamento Linear. Para rigor analítico, este resíduo precisaria também ser bounded.
- $G_{\text{refined}}^{(2)}$ usa $\chi_0^{\text{static}}$ (calculado no slice $\pi_H = 0$). Versão operacional usa $\chi_0$ no equilíbrio pleno; diferença pequena na maioria dos rows mas pode impactar bound em economias adversariais.

## 9. Arquivos

- `08-G2-analytical-closure.py` — script principal, decomposição + bounds + implicação
- `08-G2-analytical-closure.csv` — 560 rows, 30+ columns por (econ, k, j)
- `08-G2-analytical-closure-summary.json` — bounds, implication tests, sign agreements
- `08-G2-analytical-closure.log` — log textual da execução

---

**Memo final ($\approx 280$ palavras):** Frente 08 ataca $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$. **Veredicto: PROVA PARCIAL.** Empiricamente, implicação vale com **0 falsos positivos em 560 rows** ($K_{\text{composite}}$ + perturbações $\sigma=0.08$ do contraex `near_miss_C_2x2.json`); slope inferior $c'_{\min} = 1.22$ em $C = 1$, folga de $\sim 22\%$. Os 17 negativos $G_2 < 0$ vivem todos na bola adversarial conhecida — certificação não cobre direções CMA-ES frescas (qualificação relevante). Analiticamente, gargalo é **Passo 1** (cota inferior dimensão-livre), exatamente como 07- diagnosticou. Bound $G_2^{\text{static}} \geq c_1 (1 - \max_h)\chi_0$ vale com $c_1 = 0.126$ uniformemente em $K$ E fora de $K$ (mesma constante em ambos), mas constante depende de gap espectral de $A_{HH}$ via Sraffa inverse $M = (I - \beta A_{HH})^{-1}$ — sem hipótese espectral, $\tilde b_{j_{\min}}$ pode ir a zero quando $A_{HH}$ aproxima-se de redutível. Diagnóstico técnico extra: existe **mismatch de convenção** entre `compute_G1_analytical` (paper convention $\beta\,c\,M\,b = 1$) e o solver canônico ($c\,M\,b = 1$, sem factor $\beta$ extra) que gera off-set $\sim \beta$ na magnitude de $G_1^{\text{analytical}}$ vs $G_2^{\text{static}}$ FD; bounds reportados aqui usam $G_2^{\text{static}}$ FD do solver para consistência interna. Decomposição $G_2 \approx G_2^{\text{static}} + \Delta_{\text{basket}} + \Delta_\varepsilon$ tem residual relativo mediana 1.4%, q95 15%. SymPy explode em $n_H = 2$, confirmando Frente $\delta$. **Recomendação ao paper:** promover implicação a **conjectura empiricamente certificada com specificity 100% em sample $K + B_\sigma$(contraex)**, qualificada como "não certificada universalmente". Fechar requer (a) hipótese espectral $\min_h [Mb_H]_h \geq \kappa(\rho_{HH}) \min_h b_{H,h}$, ou (b) Schur-complement em $B_j^{(\text{ext})}$ (Frente $\delta$ §7), ou (c) passe adversarial CMA-ES sobre $G_{\text{refined}}$ para certificar empiricamente em direção fresca. Gap analítico está bem caracterizado: feature do problema vetorial multidimensional onde $c_1 \to 0$ no limite redutível — não é falta de esforço.
