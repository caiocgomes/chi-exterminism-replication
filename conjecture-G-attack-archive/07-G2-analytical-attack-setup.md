# Ataque analítico a $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$ — setup estrutural

## Objetivo

Provar que sob $K_{\text{composite}}$ e a forma sugestiva
$$
G_{\text{refined}}^{(2)} \;:=\; (1 - \max_h b_{H,h})\,\chi_0 \;-\; C \cdot \mathrm{align}(b_H, A_{VH}) \cdot \pi_H \cdot \max_h b_{H,h} \;>\; 0,
$$
vale
$$
G_2 \;:=\; \frac{d\chi}{dA_{VH,kj}}\bigg|_{\text{full op-eq}} \;>\; 0
$$
para todo $(k, j)$, onde a derivada é total sob re-equilíbrio incluindo basket endogenization e $\varepsilon$-coupling.

## Estratégia de decomposição

A **derivada total operacional** decompõe-se em:
$$
G_2 \;=\; p_{V,k} \cdot G_1 \;+\; \Delta G^{(\varepsilon)} \;+\; \Delta G^{(\text{basket})},
$$
onde:
- $G_1 := \partial \chi/\partial c_j$ é a derivada estática (Frente $\delta$, fechada por copositividade de $-B_j^{(0)}$, sempre $> 0$)
- $\Delta G^{(\varepsilon)} := \nabla_\chi p_V \cdot \partial p_V/\partial A_{VH,kj}$ via cost-loop $\varepsilon\,\tilde A_{HV}$
- $\Delta G^{(\text{basket})} := \nabla_\chi b_H \cdot \partial b_H/\partial A_{VH,kj}$ via basket endogenization $b_H(\pi_H, \Sigma_H, \Sigma_V)$

Ideia central: usar Frente $\delta$ pra $G_1 > 0$, e bound $|\Delta G^{(\varepsilon)} + \Delta G^{(\text{basket})}|$ em termos de $\mathrm{align}, \pi_H, \max_h b_{H,h}$. Se o bound é dominado por $p_{V,k} G_1$ sob $K_{\text{composite}}$, fecha.

## Cálculo de $\Delta G^{(\text{basket})}$

A cesta operacional (eq:bH-endogenousus do paper) é
$$
b_H \;=\; b_{\min} \;+\; \pi_H \alpha_H (\Sigma_H/L_H)\eta_{\text{compose}} \;+\; \pi_V \alpha_V (\Sigma_V/L_H)\eta_{\text{compose}}.
$$

Diferenciando em $A_{VH,kj}$:
$$
\frac{db_H}{dA_{VH,kj}} \;=\; \frac{\pi_H \alpha_H \eta_{\text{compose}}}{L_H} \cdot \frac{d\Sigma_H}{dA_{VH,kj}} \;+\; \frac{\pi_V \alpha_V \eta_{\text{compose}}}{L_H} \cdot \frac{d\Sigma_V}{dA_{VH,kj}}.
$$

**Amplificador chave:** $\pi_H$ aparece linearmente como prefator. Se $\pi_H \to 0$, $\Delta G^{(\text{basket})} \to 0$ — captura porque o discriminador empírico é $\pi_H$ (Frente $\beta_2$ table: $\Delta = -0.181$).

Agora $d\Sigma_H/dA_{VH,kj}$ entra recursivamente. Definindo $\delta_h := db_{H,h}/dA_{VH,kj}$, a equação implícita acoplada é
$$
\delta_h \;=\; \frac{\pi_H \alpha_H \eta_h}{L_H} \cdot \frac{d\Sigma_H}{dA_{VH,kj}}\bigg|_{b_H,\, p_V \text{ fixos}} \;+\; \frac{\pi_H \alpha_H \eta_h}{L_H} \cdot \sum_{h'} \frac{\partial \Sigma_H}{\partial b_{H,h'}}\delta_{h'} \;+\; \mathcal{O}(\pi_V),
$$
linear em $\delta$. Resolvendo:
$$
\delta \;=\; \bigl[I - \frac{\pi_H \alpha_H}{L_H}\eta_{\text{compose}} \cdot \nabla_b \Sigma_H\bigr]^{-1} \cdot \frac{\pi_H \alpha_H \eta_{\text{compose}}}{L_H} \cdot \frac{d\Sigma_H}{dA_{VH,kj}}\bigg|_{\text{fixed}}.
$$

A inversa $[I - K_b]^{-1}$ existe sob viabilidade ($\rho(K_b) < 1$ no regime reprodutivo). Sob $K_{\text{composite}}$, $\rho(K_b)$ está bounded longe de 1.

## Bound principal — passos da prova

**Passo 1.** Frente $\delta$: $G_1 = \partial \chi/\partial c_j |_{\text{static}} > 0$ unconditional sob viabilidade. Quantitativamente, usando anchor identity $\bm{b}_\HH^\top B_j \bm{b}_\HH < 0$:
$$
G_1 \;\geq\; \frac{1}{D \cdot \chi^2} \cdot \min(b_{H,j}, \tilde b_j \sigma_v) \;\geq\; c_1 \cdot (1 - \max_h b_{H,h}) \cdot \chi_0,
$$
para alguma constante $c_1 > 0$ — isto é o que precisa ser provado pra fechar. (A intuição: quando max_share é alto, o bem dominante consume todo o peso na cesta e $b_{H,j}$ é pequeno; o outro termo $\tilde b_j \sigma_v$ pode compensar via Sraffa's inverse, mas só se $A_{HH}$ não amplifica desigualmente.)

**Passo 2.** Bound de $\Delta G^{(\text{basket})}$:
$$
|\Delta G^{(\text{basket})}| \;\leq\; \pi_H \cdot \frac{\alpha_H}{L_H} \cdot \|[I - K_b]^{-1}\| \cdot \|\eta_{\text{compose}}\| \cdot \bigl|\frac{d\Sigma_H}{dA_{VH,kj}}\big|_{\text{fixed}}\bigr| \cdot \|\nabla_b \chi\|.
$$

A dependência em $\max_h b_{H,h}$ entra via $\|\eta_{\text{compose}}\|$ ou via $\|\nabla_b \chi\|$ — quando a cesta é concentrada, a sensibilidade de $\chi$ a $b_{H,\text{max}}$ é alta (porque pequeno deslocamento em $b_H$ na coordenada dominante muda muito $r_H$).

**Passo 3.** Bound de $\Delta G^{(\varepsilon)}$: $\partial p_V/\partial A_{VH,kj}$ via $\varepsilon p_H \tilde A_{HV}$. Especificamente:
$$
|\Delta G^{(\varepsilon)}| \;\leq\; \varepsilon \cdot \|\tilde A_{HV}\| \cdot \|(I - (1+r_V)A_{VV})^{-1}\| \cdot \mathrm{align}(b_H, A_{VH}) \cdot \|\nabla_\chi p_V\|.
$$

**Passo 4.** Composição. Sob $K_{\text{composite}}$:
$$
G_2 \;=\; p_{V,k} G_1 \;+\; \Delta G^{(\text{basket})} \;+\; \Delta G^{(\varepsilon)} \;\geq\; p_{V,k} c_1 (1 - \max_h)\chi_0 \;-\; c_2 \pi_H \cdot \max_h \cdot \mathrm{align} \;-\; c_3 \varepsilon \cdot \mathrm{align}.
$$

**Passo 5.** Sob $G_{\text{refined}}^{(2)} > 0$ e $\varepsilon$ pequeno, o lado direito é positivo, fechando $G_2 > 0$.

## Onde a prova trava (Passo 1)

O bottleneck é o **bound inferior dimensão-livre** de $G_1$ em termos de $(1 - \max_h b_{H,h})\chi_0$. A Frente $\delta$ provou $G_1 > 0$ via copositividade de $-B_j$, mas **não** entregou cota inferior quantitativa em termos das quantidades empíricas $\max_h, \chi_0$.

**Tentativa via anchor identity:** $\bm{b}_\HH^\top B_j \bm{b}_\HH = -\frac{\beta-1}{\beta}\Delta b_{H,j} - \tilde b_j \sigma_v[1 + \beta^2(\beta-1)cA_{HH}\tilde b]$. Ambos os termos são negativos. O primeiro termo é proporcional a $b_{H,j}$ — pequeno quando $j$ é coordenada minoritária da cesta. O segundo termo é proporcional a $\tilde b_j$ via Sraffa inverse — pode ser pequeno ou grande.

Quando $j$ é coordenada minoritária ($b_{H,j} \to 0$, max_share$\to 1$), o primeiro termo desaparece e fica só $\tilde b_j \sigma_v$. Mas $\tilde b_j$ vem de $(I - \beta A_{HH})^{-1} b_H$ — depende da estrutura espectral de $A_{HH}$. **Não há cota dimensão-livre que dê $\tilde b_j > c \cdot (1 - \max_h)$** sem hipótese adicional sobre $A_{HH}$.

Isto é genuinamente onde travamos: a copositividade da Frente $\delta$ é qualitativa (positiva), não quantitativa (com cota inferior em termos das quantidades operacionais).

## Estratégia alternativa — perturbação de Taylor

Em vez de bound dimensão-livre sobre $G_1$, partir do **caso proporcional fechado** $q_H = \kappa b_H$ (onde a prova é fechada pela Theorem chi-vector-prop) e fazer Taylor:
$$
G_2(q_H) \;=\; G_2(\kappa b_H) \;+\; \nabla_{q_H} G_2 \cdot (q_H - \kappa b_H) \;+\; \tfrac{1}{2}(q_H - \kappa b_H)^\top H (q_H - \kappa b_H).
$$

Sob proporcionalidade, $G_2(\kappa b_H) > 0$ analiticamente. Bound do gradiente e Hessian em $K_{\text{composite}}$ poderia fechar a perturbação. **Frente $\beta$ sugeriu este caminho mas mostrou empiricamente que $\|\delta\|/\|b_H\| = O(1)$ típico, não pequeno** — Taylor a baixa ordem não fecha sem informação adicional.

## Estado da tentativa

**Não fecha sem**:
1. Cota inferior dimensão-livre de $G_1$ em termos de $(1 - \max_h)\chi_0$
2. Bound explícito sobre $K_b = (\pi_H \alpha_H/L_H)\eta_{\text{compose}} \nabla_b \Sigma_H$ na Leontief inversa
3. Determinação da constante $C$ no $G_{\text{refined}}^{(2)}$ via análise espectral

A Frente $\beta_2$ mostrou que $G_{\text{refined}}^{(2)} > 0$ correlaciona empiricamente com $G_2 > 0$ ($|\Delta/\sigma| = -0.754$), mas a implicação rigorosa requer fechamento dos três bounds acima.

## Próximos passos

(a) Agente isolado para tentar fechar Passo 1 (cota inferior de $G_1$)
(b) Verificação numérica da decomposição $G_2 = p_{V,k}G_1 + \Delta G^{(\varepsilon)} + \Delta G^{(\text{basket})}$ em economias de $K_{\text{composite}}$
(c) Schur-complement no $B_j^{(\text{ext})}$ pra estimar a constante $C$
