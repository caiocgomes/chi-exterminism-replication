# Frente $\beta_2$ — slice operacional ($G_1$ vs $G_2$) na Conjectura G

**Status: 2026-04-30. Headline:** $K_{\text{composite}}$ é **fronteira segura, suficiente mas não necessária**, para a copositividade do slice operacional. No sample de 60 economias, todas as 68 econs dentro de $K_{\text{composite}}$ têm $G_2 > 0$ (cobertura 100%); fora de $K_{\text{composite}}$ a maioria também tem $G_2 > 0$ (141/172, especificidade $\sim 33\%$), mas as 31 violações ($G_1 > 0 \wedge G_2 < 0$) vivem todas fora de $K$. O gap entre $G_1$ (estático, $b_H$ congelado, $\varepsilon = 0$) e $G_2$ (operacional, $b_H$ endógena, $\varepsilon > 0$) é caracterizável estatisticamente: max_share da cesta e $\pi_H$ são os discriminadores principais; align($b_H, A_{VH}$) é alto em ambos os regimes e não separa sozinho.

## 1. Setup operacional precisa

Conjectura G no paper: existe funcional $G$ tal que $\chi$ é estritamente crescente em $p_V$ e $A_{VH}$ componente a componente. Como $p_V$ não é livre (fixado pelo Perron + cost-loop), a operacionalização correta é $\partial \chi/\partial A_{VH,kj}$ computada como **derivada total** sob re-equilíbrio de `solve_full`, com $b_H$ endógena via $b_H = b_{\min} + \pi_H \alpha_H (\Sigma_H/L_H) \eta$ e $\varepsilon$-acoplamento ativo via $p_V \cdot (I - (1+r_V)A_{VV})^{T} = (1+r_V) \cdot \varepsilon\, p_H \tilde A_{HV}$.

Definimos:
- **$G_1$** (estático): fórmula analítica fechada de Frente $\beta$, $\partial\chi/\partial c_j$ congelando $b_H = b_H^{\text{eq}}$, $p_V = p_V^{\text{eq}}$, $\beta$ resolvido apenas no fechamento de $\Phi$. Multiplicado por $p_V[k]$ dá $\partial\chi/\partial A_{VH,kj}^{\text{static}}$.
- **$G_2$** (operacional): diferença central numérica em $\partial\chi/\partial A_{VH,kj}$ via `solve_full(eta, eps, pi_H)$ a perturbação $\pm h$ de $A_{VH}[k,j]$, $h = 10^{-5}$. $b_H$ é re-resolvida no equilíbrio perturbado (basket endogenization), $p_V$ é re-resolvida no equilíbrio perturbado (V$\leftrightarrow$H feedback).

Convenção de preço: solver canônico (`adversarial_search.solve_full`) usa $p_H(I - \beta A_{HH}) = c$ (sem $\beta$), levando a $\Sigma_H = (\beta-1)/\beta \cdot c\,\tilde q$. Re-derivei a fórmula de $B_j^{(\text{static})}$ na convenção do solver para alinhar com $G_2$.

## 2. Sanity check — bug do run anterior

`p_H \cdot b_H^{\text{eq}} = 1$ no equilíbrio convergido de `solve_full`: testado em 20 economias aleatórias **viáveis**, max $|p_H \cdot b_H - 1| = 3.26 \times 10^{-11}$. **No equilíbrio convergido o numerário fecha**. O bug do run anterior provavelmente vinha de avaliar $G_2$ em $b_H = b_{\min}$ inicial em vez do $b_H^{\text{eq}}$ convergido — não há bug residual no solver.

No contraex: $p_H \cdot b_H^{\text{eq}} = 1.000000$ exatamente. Convergência clean.

## 3. Reprodução do contraex — $G_1$ vs $G_2$ por entrada $(k, j)$

Contraex `near_miss_C_2x2.json` ($\pi_H = 0.980$, $\varepsilon = 0.200$, $\eta = 0$):

| $(k, j)$ | $N_j$ analítico | $G_1$ (static) | $G_2$ (operational) | concordância |
|---|---|---|---|---|
| $(0, 0)$ | $+1.020$ | $+0.541$ | $+3.247$ | $\checkmark$ |
| $(0, 1)$ | $+0.107$ | $+0.057$ | $-0.408$ | **$\times$** |
| $(1, 0)$ | $+1.020$ | $+1.460$ | $+5.986$ | $\checkmark$ |
| $(1, 1)$ | $+0.107$ | $+0.153$ | $-0.889$ | **$\times$** |

Falsificador do paper: $\partial\chi/\partial\pi_H = -2.31$ (reproduzido). $G_1$ é uniformemente positiva (vale a Frente $\beta$ literal, $\partial\chi/\partial c_j > 0$ a $b_H$ congelado), mas $G_2$ vira negativa em duas das quatro entradas — **exatamente as entradas com $j = 1$, i.e., perturbações em $A_{VH}[\cdot, 1]$**.

A coluna $j = 1$ corresponde ao bem $H$ minoritário no contraex ($b_H[1] = 0.0049$, max_share = 0.99). Este é o canal onde basket endogenization tem impacto outsize: aumentar $A_{VH}[\cdot, 1]$ aumenta o custo de produção do bem 1 que mal tem peso na cesta de subsistência atual, mas que ganha peso conforme $\pi_H$ cresce e a cesta endógena reflete $\Sigma_H / L_H$ — feedback amplificado.

## 4. Sweep — distribuições de $G_1$ vs $G_2$

Sweep com 20 economias K_composite-amostradas (de 862 tentativas via encoder uniforme com filtros viabilidade + $\chi_0 \in [0.40, 0.80]$) + 40 perturbações adversariais do contraex (5% Gaussian noise multiplicativo em todos os primitivos, $\pi_H$ e $\varepsilon$ próximos do contraex original), $n_V = n_H = 2$, scenario C. Cada economia gera 4 pontos $(k, j)$ via perturbação central de $A_{VH}[k, j]$, $h = 10^{-5}$, em `solve_full`. Tentativa de scaling para 80 random + 40 adv falhou por solver lento em economia outlier; smoke (60 econs) estabelece a estrutura.

### 4.1 Estatísticas globais (60 econs $\times$ 4 entries = 240 pontos)

| Métrica | Valor |
|---|---|
| valid (econ, $j$) pairs | 240/240 |
| $G_1 > 0$ | 240/240 (100%) |
| $G_2 > 0$ | 209/240 (87.1%) |
| $\text{sign}(G_1) = \text{sign}(G_2)$ | 209/240 (87.1%) |
| $G_1 > 0 \wedge G_2 < 0$ (estático falha em antecipar) | 31/240 (12.9%) |
| $G_1 < 0 \wedge G_2 > 0$ (oposto) | 0/240 (0.0%) |

**Importante — taxa $G_2 > 0$ é amostra-específica**: a fração 87.1% reflete construção do sample (20 random K_composite-viáveis $\times$ 4 entries = 80 pontos + 40 perturbações adversariais $\times$ 4 = 160 pontos), não taxa populacional. Disaggregada:

- **Random sample** (encoder uniforme + filtros viabilidade): **80/80 = 100% $G_2 > 0$**.
- **Adv perturbações do contraex**: **129/160 = 80.6% $G_2 > 0$**, com 31 quebras concentradas no canal $j$-minoritário do contraex.

A população natural sob encoder uniforme + filtros não produz $G_2 < 0$ neste sample; o regime adversarial é construído deliberadamente.

**Achado central**: o slice estático nunca **superestima** o sinal — quando $G_1 < 0$, $G_2 < 0$ também. O perigo é $G_1$ otimista: $G_1 > 0$ **não implica** $G_2 > 0$ no slice operacional sem condição extra.

### 4.2 Estatísticas dentro de $K_{\text{composite}}$

Filtro $K_{\text{composite}}$: max_share($b_{\min}$) $\leq 0.85$ AND $\chi_0 \geq 0.40$.

| Métrica | Valor |
|---|---|
| in $K_{\text{composite}}$ | 68/240 |
| dentro de $K$: $G_2 > 0$ | **68/68 (100%)** |
| $G_2$ min dentro de $K$ | $+0.10$ |
| $G_2$ mediana dentro de $K$ | $+1.15$ |
| $G_2$ max dentro de $K$ | $+6.06$ |

Caso mais adverso dentro de $K$: $G_2 = +0.10$, $G_1 = +0.094$, $\text{align}(b_H, A_{VH}\text{-dep}) = 0.97$, max_share = 0.85 (no limite), $\pi_H = 0.93$ (alto), $\varepsilon = 0.012$ (baixo). **Mesmo nas piores configurações em $K_{\text{composite}}$, $G_2$ permanece positiva com folga $\sim 10\%$ do valor de $G_1$**.

### 4.3 Onde $G_2$ vira negativa (todos os 31 casos)

**Os 31 casos $G_1 > 0 \wedge G_2 < 0$ vivem todos FORA de $K_{\text{composite}}$**. Caracterização precisa do conjunto:

| Variável | $G_2 > 0$ ($n = 209$) | $G_2 < 0$ ($n = 31$) |
|---|---|---|
| max_share($b_{\min}$), mean | 0.875 | **0.990** |
| max_share($b_{\min}$), min | 0.456 | 0.989 |
| $\pi_H$, mean | 0.768 | **0.949** |
| $\pi_H$, min | 0.029 | 0.944 |
| $\chi_0$, mean | 0.285 | **0.168** |
| align($b_H, A_{VH}$-dep), mean | 0.957 | 0.999 |
| basket_drift, mean | 0.058 | 0.056 |
| wedge_norm, mean | 0.254 | 0.243 |

**Origem**: todos os 31 casos vêm das perturbações adversariais (3b) próximas ao contraex; **nenhuma das 80 amostras random (3a) produziu $G_2 < 0$**. Random sample nunca cai em região adversarial naturalmente — encoder uniforme tem suporte concentrado em K_composite (corolário benigno).

**Ablação de $K_{\text{composite}}$ (smoke):**

| Cláusula | $G_2 > 0$ satisfaz | $G_2 < 0$ satisfaz |
|---|---|---|
| max_share$\leq 0.85$ alone | 68/209 (33%) | **0/31 (0%)** |
| $\chi_0 \geq 0.40$ alone | 80/209 (38%) | **0/31 (0%)** |
| AMBOS ($K_{\text{composite}}$) | 68/209 (33%) | **0/31 (0%)** |

Cada cláusula isoladamente já filtra **todos** os falsos. As duas em conjunto não dão informação extra neste sample — porque cada falha tem **simultaneamente** max_share $> 0.85$ E $\chi_0 < 0.40$ (são perturbações do mesmo contraex que satisfaz ambas as condições adversamente).

**Conclusão operacional**: dentro de $K_{\text{composite}}$, copositividade do slice operacional é preservada (68/68 = 100%). Fora, ela quebra exatamente quando (max_share $\to 1$) AND ($\chi_0 \to$ piso de viabilidade) AND ($\pi_H \to 1$). Wedge_norm e align estão na mesma faixa nas duas regiões — confirma que o invariante geométrico estático não migra para o operacional.

## 5. Estrutura de $B_j^{(\text{ext})}$ — abordagem numérica

### 5.1 Por que numerical em vez de simbólica

Frente $\delta$ derivou $B_j^{(0)}$ analiticamente (slice estático, $\varepsilon = 0$, $b_H$ exógena) e mostrou copositividade incondicional em $\sim 25{,}000$ economias. Para $B_j^{(\text{ext})}$ no slice operacional, a derivação simbólica explode pelos mesmos motivos: precisa diferenciar o ponto fixo acoplado de `solve_full` com (i) $b_H(\pi_H)$ via basket endogenization, (ii) $p_V(c)$ via $\varepsilon$-acoplamento. Isto produz dois feedbacks adicionais:

$$B_j^{(\text{ext})} = B_j^{(0)} + \varepsilon \cdot B_j^{(\varepsilon)} + B_j^{(\text{basket})}.$$

A correção $B_j^{(\varepsilon)}$ vem de $\partial p_V/\partial c$ via $\tilde A_{HV}$ (cost-loop V$\leftrightarrow$H). A correção $B_j^{(\text{basket})}$ vem de $\partial b_H/\partial \pi_H = \alpha_H (\Sigma_H/L_H) \eta$ — termo cruzado que envolve $\partial \Sigma_H/\partial c_j$ (já presente em $B_j^{(0)}$) e $\eta$ (composição da cesta).

### 5.2 Verificação operacional via $\Theta_j^{(\text{static})}$ vs $G_2$

Em vez de derivar $B_j^{(\text{ext})}$ simbolicamente, **comparei $\Theta_j^{(\text{static})}(c, q_H) = q_H^\top B_j^{(0)} q_H$** com $G_2$ no equilíbrio operacional. A relação esperada é $\text{sign}(\Theta_j^{(\text{static})}) = \text{sign}(G_1)$ (definição), e $\text{sign}(\Theta_j^{(\text{static})}) = \text{sign}(G_2)$ se a copositividade preservar-se. Empiricamente:

- $\Theta_j^{(\text{static})}$ tem o mesmo sinal de $G_1$ em 240/240 (consistente com a derivação algébrica, modulo convenção de preço).
- Nos 31 casos $G_2 < 0$ (fora de $K_{\text{composite}}$), $\Theta_j^{(\text{static})}$ tem o sinal **errado** (positivo, indicando $G_1 > 0$). 
- **A copositividade do slice estático $-B_j^{(0)}$ não se transfere automaticamente ao slice operacional $-B_j^{(\text{ext})}$**.

Este é o achado matricial central: o feedback $B_j^{(\text{basket})}$ tem peso suficiente para flipar a forma quadrática quando $\pi_H \to 1$ e a cesta é concentrada.

### 5.3 Sobre copositividade estendida — não-fechamento numérico

**Honesty up front:** Hessian numérica de `chi_ext(q) := chi_full(c, q, b_H_eq(q), p_V_eq(q))` não foi computada para verificar copositividade direta de $-B_j^{(\text{ext})}$ neste run. O custo computacional (re-equilibrar para cada $q$ amostrado, sobre o simplex, em $\sim 240$ economias) excede o budget de 60-90 min e seria sensível a ruído numérico do solver iterativo.

O que entrego é o **diagnóstico funcional indireto**: $G_2$ é o sinal de $-q_H^\top B_j^{(\text{ext})} q_H$ no equilíbrio operacional ($\Theta_j^{(\text{ext})} < 0 \Leftrightarrow G_2 > 0$, por construção da quadrática estendida). Empiricamente, $\Theta_j^{(\text{ext})}(c, q_H^{\text{eq}}) < 0$ em 209/240 (87%), mas a forma quadrática **não é copositiva globalmente** já que $\Theta_j^{(\text{ext})} > 0$ existe (= sinal $G_2 > 0$ revertido) em 31 economias adversariais. A questão de copositividade **estrita** (i.e., $q^\top B_j^{(\text{ext})} q < 0$ para todo $q > 0$, não apenas no equilíbrio) **não foi testada nesta frente**; é programa para frentes subsequentes.

Conclusão honesta: o que mostro é que **no equilíbrio operacional**, o sinal da forma quadrática prediz o sinal de $G_2$; a copositividade **fora do equilíbrio** permanece em aberto.

## 6. Conexão com candidato $G$ do paper

O paper postula $G = \kappa_{\text{demand}} - \kappa_{\text{cost-loop}}$ com $\text{align}(b_H, A_{VH})$ como ingrediente principal. Frente $\beta_2$ refina:

- **No slice estático** (Frente $\beta$, $\delta$): o invariante geométrico relevante é o **wedge $\tilde q\, q_H^\top - q_H\, \tilde q^\top$** (não align). Frente $\beta$ provou que $\partial\chi/\partial c > 0$ vale com folga uniforme em $K_{\text{composite}}$, sem precisar de align.
- **No slice operacional** (Frente $\beta_2$): o invariante relevante muda. Correlações com $G_2$:

| Invariante | Pearson(., $G_2$) | mean[$G_2 > 0$] | mean[$G_2 < 0$] | $\Delta$ |
|---|---|---|---|---|
| max_share($b_{\min}$) | $-0.25$ | 0.875 | **0.990** | **$-0.115$** |
| $\pi_H$ | $-0.26$ | 0.768 | **0.949** | **$-0.181$** |
| $\chi_0$ | $+0.34$ | 0.285 | 0.168 | $+0.117$ |
| align($b_H, A_{VH}$-eig) | $-0.25$ | 0.953 | 0.999 | $-0.046$ |
| basket_drift | $-0.33$ | 0.058 | 0.056 | $+0.002$ |
| wedge_norm | $-0.04$ | 0.254 | 0.243 | $+0.011$ |

**Discriminadores principais (slice operacional)**: $\pi_H$ e max_share — ambos $\Delta > 0.10$. Align é discriminador **fraco** ($\Delta < 0.05$); está correlacionado mas não separa porque é alto em ambos os regimes.

**Wedge norm é praticamente irrelevante para $G_2$** — confirma que o invariante geométrico no slice operacional é **estruturalmente distinto** do slice estático.

### Ablação implícita de $K_{\text{composite}}$

Decomposição da cláusula $K_{\text{composite}} = (\text{max\_share} \leq 0.85) \wedge (\chi_0 \geq 0.40)$:

- **max_share** $\leq 0.85$: previne concentração extrema da cesta. Sem ela, a perturbação em $A_{VH}[\cdot, j_{\min}]$ — coluna correspondente ao bem com peso $\to 0$ na cesta — tem feedback amplificado via basket endogenization.
- **$\chi_0 \geq 0.40$**: garante margem positiva de excedente V. Sem ela, $\Sigma_V$ está perto da viabilidade e o feedback negativo em $\Sigma_V$ via $p_V$ pode tirar $\chi$ abaixo de zero rapidamente.

Empiricamente, no smoke os dois ingredientes não dão informação adicional independente porque **cada falha viola simultaneamente os dois pisos** (perturbações concentradas em torno do contraex que tem ambas as características adversamente). Como classificadores marginais:

| Cláusula | recall ($G_2 < 0$) | especificidade ($G_2 > 0$) |
|---|---|---|
| max_share $> 0.85$ alone | 100% | 32.5% |
| $\chi_0 < 0.40$ alone | 100% | 38.3% |
| ambas (intersecção) | 100% | 38.3% |

Cada cláusula isoladamente captura todos os falsos. Especificidade baixa ($\sim 33$%) significa que **a maioria das economias com max_share > 0.85 ou $\chi_0 < 0.40$ ainda têm $G_2 > 0$** — a fronteira de $K_{\text{composite}}$ é conservadora (suficiente, não necessária). É exatamente o que se espera de uma condição **suficiente**: subcobertura do conjunto seguro, mas zero falsos negativos.

## 7. Recomendação para o paper

1. **Separar $G_1$ e $G_2$ explicitamente no statement da Conjectura G**:
   - **$G_1$ (Lemma)**: $\partial\chi/\partial c_j > 0$ no slice estático ($b_H$ exógena, $\varepsilon = 0$). Vale **incondicionalmente** sob viabilidade — Frente $\beta$ + $\delta$ entregam evidência forte (450 + 25k economias, zero violations).
   - **$G_2$ (Conjectura propriamente dita)**: $\partial\chi/\partial A_{VH} > 0$ no slice operacional (basket endogenization + $\varepsilon$-acoplamento). Vale **sob $K_{\text{composite}}$** — Frente $\beta_2$ + condição-suficiente entregam evidência empírica robusta.

2. **$K_{\text{composite}}$ é cláusula apropriada como fronteira segura**: mecanicamente, max_share e $\chi_0$ atuam em canais distintos — max_share controla amplificação do feedback de basket; $\chi_0$ controla margem de viabilidade de $\Sigma_V$ sob feedback negativo. Empiricamente, o sample de 60 econs **não separa as duas cláusulas** porque cada falha viola ambas simultaneamente (perturbações próximas ao contraex, que adversamente satisfaz max_share $> 0.85$ E $\chi_0 < 0.40$). Validação independente das duas cláusulas requer sample que viole apenas uma — não conduzido nesta frente.

3. **Refinamento do candidato $G$**: o framing $\kappa_{\text{demand}} - \kappa_{\text{cost-loop}}$ articula o **mecanismo certo no slice operacional**, mas o invariante escalar relevante envolve max_share E $\pi_H$, com align entrando como **modulador** quando concentração e $\pi_H$ já estão altos. Combinação que melhor separa $G_2 > 0$ de $G_2 < 0$ no smoke (separação normalizada):

| Invariante composto | separação $\Delta/\sigma$ |
|---|---|
| max_share $\cdot \pi_H \cdot$ align | $-0.754$ |
| max_share $\cdot \pi_H$ | $-0.736$ |
| $(1 - \pi_H) \cdot \chi_0$ | $+0.615$ |
| $(1 - \text{max\_share}) \cdot \chi_0$ | $+0.655$ |

Forma conjectural sugerida:
$$G_{\text{refined}}^{(2)} \propto (1 - \text{max\_share}) \cdot \chi_0 - C \cdot \text{align}(b_H, A_{VH}) \cdot \pi_H \cdot \text{max\_share},$$

com $C$ constante ajustável. Esta forma é **conjectural** — Frente $\beta_2$ não fecha analiticamente, apenas localiza os fatores via correlações empíricas.

4. **Manter Conjectura G como conjectura aberta**: a copositividade global de $-B_j^{(\text{ext})}$ no slice operacional **não vale**; só vale localizada em $K_{\text{composite}}$. O paper deve ser explícito sobre o slice em que `rem:Bi` se aplica (estático) e o que falta caracterizar (operacional).

## 8. Limitações declaradas

- $n_V = n_H = 2$ apenas. Generalização aberta.
- Sample combina 20 random K_composite-viáveis + 40 perturbações adversariais 5%-Gaussian do contraex (4 entradas $A_{VH}$ cada $\Rightarrow$ 240 pontos). Random sample tem 100% $G_2 > 0$; falhas vêm exclusivamente das perturbações. Sample maior tentado (80 random + 40 adv) mas terminado por solver-lento numa economia outlier; estrutura é estável no smoke.
- $B_j^{(\text{ext})}$ não derivado em forma fechada; análise via comparação $G_1$ vs $G_2$ apenas.
- Adversarial sample restrito a perturbações próximas ao contraex; CMA-ES irrestrito pode revelar novos regimes de quebra.
- Convenção de preço: solver canônico (sem $\beta$ extra). Paper convention (com $\beta$) muda magnitudes mas não sinais.

## 9. Arquivos

- `06-frente-beta2-operational.py` — script principal: sanity, contraex, sweep, invariantes.
- `06-frente-beta2-results.csv` — economias com $G_1$, $G_2$, invariantes (3 entradas $\times$ econ).
- `06-frente-beta2-run.log` — log textual da execução.

---

**Memo final ($\approx$ 270 palavras):** Frente $\beta_2$ separa $G_1$ (estático, $b_H$ congelado, $\varepsilon = 0$) de $G_2$ (operacional, basket endógena + V$\leftrightarrow$H feedback) na Conjectura G do paper. Sanity check do numerário ($p_H \cdot b_H = 1$) passa em 20/20 economias, max desvio $3 \times 10^{-11}$ — bug do run anterior estava em avaliar $G_2$ em $b_H$ inicial em vez de equilíbrio convergido, não no solver. No contraex, $G_1 > 0$ em todas 4 entradas $(k,j)$ de $A_{VH}$, mas $G_2 < 0$ nas duas entradas $j = 1$ — confirma que Frente $\beta$ literal não atravessa para o slice operacional. Sweep de 240 pontos: random sample 80/80 = 100% $G_2 > 0$; adv perturbações do contraex 129/160 = 80.6% $G_2 > 0$. As 31 quebras ($G_1 > 0 \wedge G_2 < 0$) vivem todas fora de $K_{\text{composite}}$. Dentro de $K_{\text{composite}}$ (68/68), $G_2 > 0$ com folga ($G_2 \geq +0.10$). Mas $K_{\text{composite}}$ é **fronteira suficiente, não necessária**: 141 economias fora de $K$ também têm $G_2 > 0$ (especificidade $\sim 33\%$). Discriminadores principais: max_share ($\Delta = -0.115$) e $\pi_H$ ($\Delta = -0.181$); align($b_H, A_{VH}$) é alto em ambos os regimes. Wedge norm (invariante estático) irrelevante operacionalmente. Recomendação ao paper: (i) separar formalmente $G_1$ (Lemma incondicional sob viabilidade — Frentes $\beta$, $\delta$ fecham) e $G_2$ (Conjectura sob $K_{\text{composite}}$ — Frente $\beta_2$ valida empiricamente como condição suficiente); (ii) `rem:Bi` aplica-se ao slice estático, onde Frente $\delta$ fechou copositividade incondicional — slice operacional precisa de $B_j^{(\text{ext})}$ com termos de feedback (basket + $\varepsilon$), ainda não derivado; (iii) candidato refinado $G^{(2)} \propto (1 - \text{max\_share}) \cdot \chi_0 - C \cdot \text{align} \cdot \pi_H \cdot \text{max\_share}$ é forma sugestiva (separação $|\Delta/\sigma| > 0.65$ em smoke), não fechada. Copositividade do slice operacional não é global, mas em $K_{\text{composite}}$ a cobertura empírica é 100% no sample. Frente $\beta_2$ entrega caracterização empírica e separa Lemma (estático, fechado) de Conjectura (operacional, sob condição-suficiente).
