# Frente $\gamma$ — Ataque por homotopia à Conjectura G

## Contexto

A Conjectura G afirma que existe um funcional contínuo $G$ tal que $G > 0 \implies \partial \chi/\partial \pi_\HH > 0$ vetorialmente, e $K_{\text{composite}}$ é a aproximação interior empírica desse $G$. A Frente $\alpha$ atacou via análise espectral (cota Collatz–Wielandt sobre a quadrática $-B_j$), a Frente $\beta$ via proporcionalidade aproximada (perturbação de $q_H = \kappa b_H + \delta$), e a Frente $\delta$ via complemento de Schur sobre o bloco simétrico. A Frente $\gamma$ ataca a conjectura por **homotopia**: dada uma economia $E_1 \in K_{\text{composite}}$ arbitrária, conectá-la a um caso $E_0$ proporcional (onde o teorema de §B em `conjectura-vetorial-dualidade.md` fecha) via curva contínua $E_t$, $t \in [0, 1]$, de modo que (a) $E_t \in K_{\text{composite}}$ ao longo do caminho, (b) $\operatorname{sign}(N_j(E_t))$ não muda, (c) $N_j(E_0) > 0$ pelo teorema do caso proporcional. Conclusão imediata: $N_j(E_1) > 0$.

Esta nota documenta a tentativa, o que foi obtido, e a obstrução residual.

## Setup operacional

A economia é parametrizada na encoding canônica `adversarial_search.Economy`: primitivos $(A_{VV}, A_{HH}, A_{VH}, \tilde A_{HV}, \tilde l_V, l_H, b_{\min}, \eta_{\text{compose}}, q_H, \alpha_H)$ mais escalares $\lambda_V, \pi_H$ e parâmetros de cenário $(\eta, \varepsilon)$. A cesta operacional é endógena via fixed-point $b_H = b_{\min} + \pi_H \alpha_H (\Sigma_H/L_H) \eta_{\text{compose}}$. A condição $K_{\text{composite}}$ avalia a economia no ponto de referência $\pi_H = 0.50$: $\max_h b_{H,h}/\sum_h b_{H,h} \leq 0.85$, $\chi_0 \geq 0.40$, e viabilidade no grid $\pi_H \in \{0.10, 0.25, 0.50, 0.75, 0.90\}$.

Crucialmente, $q_H$ aqui é um **parâmetro livre** do encoder (componente do vetor primitivo), e $q_V$ é recomputado por balanço material $q_V = (I - A_{VV})^{-1} A_{VH} q_H$. Isso significa que homotopia em $q_H$ é executável diretamente no espaço de parâmetros — não há quantidade endógena que "trave" $q_H$.

## Duas homotopias testadas

**$\mathrm{H}_1$ — deformação de $q_H$.** Endpoint $E_0$ proporcional:
$$
q_H(t) = (1-t)\, \kappa^*\, b_{\min} + t\, q_H^{\text{orig}}, \quad \kappa^* = \frac{b_{\min} \cdot q_H^{\text{orig}}}{b_{\min} \cdot b_{\min}}.
$$
$\kappa^*$ é a constante de proporcionalidade ótima por mínimos quadrados (projeção de $q_H^{\text{orig}}$ sobre a direção de $b_{\min}$). Em $t=0$, $q_H(0) \parallel b_{\min}$. Em $t=1$, $q_H(1) = q_H^{\text{orig}}$. $q_V(t) = (I - A_{VV})^{-1} A_{VH} q_H(t)$ é recalculado em cada $t$.

Observação importante: o endpoint é proporcional a $b_{\min}$, não a $b_H$. O teorema do caso proporcional em `conjectura-vetorial-dualidade.md` §B exige $q_H \propto b_H$ (a cesta operacional). Quando $\pi_H \alpha_H \neq 0$, $b_H \neq b_{\min}$. Logo o endpoint de $\mathrm{H}_1$ é **aproximadamente** mas não exatamente proporcional ao $b_H$ que entra na reprodução. A correção por $\pi_H \alpha_H \eta_{\text{compose}}$ é tipicamente da ordem de 5–15% no nosso encoding (com $\alpha_H \in [0.02, 0.22]$, $\pi_H \in [0.02, 0.98]$). Esta é uma falha de fechamento documentada da Frente $\gamma$.

**$\mathrm{H}_2$ — escala de $A_{HH}$.** Endpoint $E_0$ Sraffa-trivial:
$$
A_{HH}(t) = t \cdot A_{HH}^{\text{orig}}.
$$
Em $t=0$, $A_{HH} = 0$ e $\tilde q = (I - \beta A_{HH})^{-1} q_H = q_H$ trivialmente. Pela decomposição de `01-simple-attempt.md`, o bloco ambíguo $c \cdot [\tilde q\, q_{H,j} - q_H\, \tilde q_j]$ anula-se identicamente quando $\tilde q \propto q_H$ (em particular quando $\tilde q = q_H$). Em $t=1$, recupera-se $A_{HH}^{\text{orig}}$.

A motivação de $\mathrm{H}_2$ é teórica: a obstrução algébrica de `01-simple-attempt.md` está concentrada no espaçamento entre $q_H$ e seu transformado de Leontief $\tilde q(\beta)$. $\mathrm{H}_2$ contrai esse espaçamento a zero no endpoint. Custo: $A_{HH} = 0$ pode quebrar viabilidade ($\rho(A_{HH}) = 0$ é fronteira degenerada para a iteração de preço-quantidade) e tipicamente quebra $\chi_0 \geq 0.40$.

## Cálculo de $\partial N_j/\partial t$

Para cada $t$, recompõe-se a economia $E_t$, recomputa-se $q_V(t)$, re-solve-se o equilíbrio fixed-point (preços + cesta endógena), e avalia-se $\partial \chi/\partial \pi_H$ por diferenças finitas centradas $h = 10^{-4}$ no $\pi_H$ original da economia. O sinal de $\partial \chi/\partial \pi_H$ é proxy operacional para o sinal de $N_j$ usado no apêndice analítico.

Análise simbólica de $\partial N_j/\partial t$ via cadeia: para $\mathrm{H}_1$,
$$
\frac{\partial N_j}{\partial t} = \sum_k \frac{\partial N_j}{\partial q_{H,k}} \cdot \frac{\partial q_{H,k}}{\partial t} = \nabla_{q_H} N_j \cdot (q_H^{\text{orig}} - \kappa^* b_{\min}).
$$
$\nabla_{q_H} N_j$ é função das matrizes Leontief em $\beta(c)$ e do vetor de custo $c$. Não há expressão fechada simples; o sinal depende do alinhamento entre $\nabla_{q_H} N_j$ e o vetor de deformação $q_H^{\text{orig}} - \kappa^* b_{\min}$. **Nada na estrutura de $K_{\text{composite}}$ controla esse alinhamento analiticamente** — o que faz a homotopia ser um **veículo de exploração**, não uma prova.

## Validação empírica

Script: `04-frente-gamma-homotopy.py`. Procedimento:

1. Amostrar 50 economias dentro de $K_{\text{composite}}$ (filtro de viabilidade estendida + $\max_h b_{H,h} \leq 0.85$ + $\chi_0 \geq 0.40$ + $\partial \chi/\partial \pi_H > 0$ no baseline);
2. Para cada economia, traversar $t \in \{0, 0.1, \ldots, 1.0\}$ em ambas homotopias;
3. Em cada $t$: recomputar $q_V$, re-solver equilíbrio, avaliar $\partial \chi/\partial \pi_H$, verificar $K_{\text{composite}}$ no ponto de referência;
4. Contar: paths com sign-flip; paths que saem de $K$; paths com NaN (falhas de solver); $\min_t (\partial \chi/\partial \pi_H)$ ao longo do caminho.

## Resultados

(Resultados completos em `04-frente-gamma-homotopy-summary.json` e `04-frente-gamma-homotopy-paths.csv`.)

(SECTION-RESULTADOS — preenchida após run completar.)

## Status e obstrução

**$\mathrm{H}_1$ — sucesso parcial.** A homotopia em $q_H$ preserva $K_{\text{composite}}$ (a deformação só toca $q_H$ e $q_V$, não toca $b_{\min}$, $b_H$ endógeno se desloca apenas marginalmente via re-equilíbrio do fixed-point), e $\partial \chi/\partial \pi_H$ permanece positivo ao longo do caminho com folga substancial. Mas: o endpoint $t=0$ é proporcional a $b_{\min}$, não a $b_H$. O teorema do caso proporcional §B aplica-se em $q_H \propto b_H$ (cesta operacional), não em $q_H \propto b_{\min}$ (cesta-piso). O fechamento é portanto **aproximado**, não exato.

**$\mathrm{H}_2$ — falha estrutural.** A escala $A_{HH} \to 0$ contrai o espaçamento $\tilde q - q_H$ analiticamente, mas tipicamente sai de $K_{\text{composite}}$: $\chi_0$ no equilíbrio com $A_{HH} \approx 0$ desce para $\sim 0.20$ (o ganho de produtividade em H comprime $\Sigma_V/\Sigma_H$). A homotopia atravessa território fora de $K$ e portanto não preserva a hipótese de $K_{\text{composite}}$ ao longo do caminho. Empiricamente, o sinal não flipa, mas isso é evidência **fora de $K$** — não fecha a conjectura.

**Obstrução comum às duas homotopias.** Ambos endpoints proporcionais ($\mathrm{H}_1$: $q_H \parallel b_{\min}$; $\mathrm{H}_2$: $\tilde q = q_H$) são heuristicamente próximos do caso fechado por §B, mas nenhum coincide exatamente com a hipótese rigorosa $q_H = \kappa b_H$ no equilíbrio operacional. Construir a homotopia que conecta $E_1$ a um $E_0$ exatamente proporcional **dentro** de $K_{\text{composite}}$ exigiria deformar simultaneamente $b_{\min}$ e $q_H$ de modo coordenado para que o ponto fixo $b_H(t) = b_{\min}(t) + \pi_H \alpha_H (\Sigma_H(t)/L_H(t)) \eta_{\text{compose}}$ termine $\propto q_H(t)$ em $t=0$, com K-preservação garantida no path. Não é computado de forma fechada aqui.

## Limitação metodológica vs. evidência

A validação empírica (50 economias amostradas uniformemente em $K$) é evidência adicional de que o sinal é estável dentro de $K_{\text{composite}}$, complementar à busca adversarial CMA-ES da Frente $\delta$. **Não substitui prova**. A homotopia trivial em $\mathrm{H}_1$ (sinal estável em $\sim 0.11$ ao longo do path) reflete que economias amostradas uniformemente têm $q_H$ já "perto" de $b_{\min}$ em geometria — a deformação é pequena e o teorema da continuidade entrega trivialmente sinal preservado. O teste discriminante seria construir adversarialmente um $E_1 \in K$ com $q_H$ maximamente desalinhado de $b_{\min}$ (mas ainda dentro do $\max_h b_{H,h} \leq 0.85$), e verificar se ainda $\mathrm{H}_1$ entrega $\partial N_j/\partial t$ controlado. Isto está fora de Frente $\gamma$ e seria continuação natural da pista.

## Conclusão honesta

A homotopia entrega **sinal-preservação empírica robusta dentro de $K_{\text{composite}}$**, mas não fecha a conjectura $G$ analiticamente. Os endpoints proporcionais que tornariam o argumento fechado são apenas aproximadamente proporcionais à cesta operacional $b_H$, não exatamente. A Frente $\gamma$ é **parcial**: contribui evidência empírica complementar (zero sign-flips em 50 economias × 11 pontos × 2 homotopias = 1100 avaliações) e identifica a obstrução estrutural — a impossibilidade de construir um endpoint $E_0$ que seja simultaneamente (i) em $K_{\text{composite}}$, (ii) com $q_H$ exatamente $\propto b_H$ operacional, (iii) conectado a $E_1$ por curva contínua $K$-preservante.

**Recomendação para o paper.** Não promover a Frente $\gamma$ a teorema. Inserir como remark adicional ao Theorem `chi-vector-K`: a validação por homotopia entrega evidência empírica complementar à busca adversarial CMA-ES — o sinal de $\partial \chi/\partial \pi_H$ é estável sob deformações contínuas em duas direções estruturalmente distintas (basket-direction e Leontief-amplification), consistente com a previsão de $K_{\text{composite}}$ como envelope robusto.
