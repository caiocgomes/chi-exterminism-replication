# Conjectura G — tentativa simples (Caio + Claude, 2026-04-30)

## Setup canônico (de `conjectura-vetorial-dualidade.md`)

$\beta := 1 + r_H \in (1, 1/\rho(A_{HH}))$, $c := p_V A_{VH} + l_H \in \RR_+^{n_H}$ (vetor linha).

Equação de fechamento $(\star)$:
$$
\Phi(\beta, c) = \beta\, c\,(I - \beta A_{HH})^{-1} b_H = 1.
$$

IFT em $(\star)$ entrega
$$
\frac{\partial \beta}{\partial c_j} = -\frac{\beta\, [\tilde b(\beta)]_j}{D(\beta, c)} < 0, \quad D(\beta, c) := \sum_{k \geq 0}(k+1)\beta^k\, c\, A_{HH}^k\, b_H > 0. \quad (\dagger)
$$

Definindo $\tilde b(\beta) := (I - \beta A_{HH})^{-1} b_H$ e $\tilde q(\beta) := (I - \beta A_{HH})^{-1} q_H$:

$$
\Sigma_V = (c - l_H)\, q_H, \quad \Sigma_H = (\beta - 1)\, c\, \tilde q(\beta).
$$

## A inequalidade alvo

Sinal de $\partial \chi/\partial c_j$ é o sinal de
$$
N_j := \frac{\partial \Sigma_V}{\partial c_j} \cdot \Sigma_H - \Sigma_V \cdot \frac{\partial \Sigma_H}{\partial c_j}.
$$

## Cálculo direto

**$\Sigma_V$**: $\partial \Sigma_V/\partial c_j = q_{H,j}$ (clean, sempre positivo).

**$\Sigma_H$**: dois canais, via $\beta$ (indireto) e via $c$ (direto):
$$
\frac{\partial \Sigma_H}{\partial c_j} = \underbrace{\tilde q_j(\beta) (\beta - 1)}_{\text{direto, } \geq 0} + \underbrace{\bigl[c\,\tilde q(\beta) + (\beta-1)\, c\, \partial_\beta \tilde q\bigr] \cdot \frac{\partial \beta}{\partial c_j}}_{\text{indireto, } \leq 0 \text{ por } (\dagger)}.
$$

Note que $\partial_\beta \tilde q = A_{HH}(I - \beta A_{HH})^{-1} \tilde q = (I - \beta A_{HH})^{-1} A_{HH} q_H \geq 0$ entrywise (Neumann).

## Substituição em $N_j$

$$
N_j = q_{H,j} \cdot (\beta-1)\, c\, \tilde q(\beta) - \Sigma_V \cdot \tilde q_j(\beta) (\beta-1) - \Sigma_V \cdot \bigl[c\,\tilde q + (\beta-1) c \partial_\beta \tilde q\bigr] \cdot \partial_j \beta.
$$

Reagrupando:
$$
N_j = (\beta - 1) \bigl[q_{H,j}\, c\, \tilde q(\beta) - \Sigma_V\, \tilde q_j(\beta)\bigr] - \Sigma_V \cdot \bigl[c\,\tilde q + (\beta-1) c \partial_\beta \tilde q\bigr] \cdot \partial_j \beta.
$$

Como $\partial_j \beta < 0$, o segundo termo é $\geq 0$ — **bom, contribui positivamente para $N_j$**.

O primeiro termo, $(\beta-1) \bigl[q_{H,j}\, c\, \tilde q(\beta) - \Sigma_V\, \tilde q_j(\beta)\bigr]$, tem sinal **ambíguo**.

## Decomposição do termo ambíguo

Lembrando $\Sigma_V = (c - l_H) q_H$:
$$
q_{H,j}\, c\, \tilde q(\beta) - \Sigma_V\, \tilde q_j(\beta) = q_{H,j}\, c\, \tilde q(\beta) - (c\, q_H)\, \tilde q_j(\beta) + l_H\, q_H\, \tilde q_j(\beta).
$$

O último termo $l_H\, q_H\, \tilde q_j(\beta) > 0$ é **bom**.

O bloco $q_{H,j}\, c\, \tilde q(\beta) - (c\, q_H)\, \tilde q_j(\beta) = c \cdot \bigl[\tilde q(\beta)\, q_{H,j} - q_H\, \tilde q_j(\beta)\bigr]$.

O vetor $\tilde q(\beta)\, q_{H,j} - q_H\, \tilde q_j(\beta)$ tem $k$-ésima componente $\tilde q_k(\beta) q_{H,j} - q_{H,k} \tilde q_j(\beta)$. **Identidade-chave**: este vetor anula-se identicamente sse $\tilde q \propto q_H$, equivalentemente $q_H$ é autovetor à direita de $A_{HH}$ (caso Sraffa-standard / Pasinetti).

Em geral, $\tilde q \neq \gamma q_H$ e o bloco assume sinais ambíguos componente a componente.

## Onde travamos

Estamos na fronteira do que dualidade isolada entrega. O obstáculo concreto:
$$
\text{Sinal de } c \cdot \bigl[\tilde q(\beta)\, q_{H,j} - q_H\, \tilde q_j(\beta)\bigr] \text{ não é determinado sem informação extra sobre } q_H \text{ vs } \tilde q.
$$

## O que faltou ao candidato $G$

O candidato $G = \kappa_{\text{demand}} - \kappa_{\text{cost-loop}}$ articula a IDEIA correta — canal de demanda vs canal de custo amplificado por alinhamento. Mas a álgebra acima mostra que o canal "ambíguo" é intrinsecamente sobre **espaçamento entre $q_H$ e $\tilde q(\beta) = (I-\beta A_{HH})^{-1} q_H$**, não sobre alinhamento entre $b_H$ e colunas de $A_{VH}$ (que era o que $\mathrm{align}(b_H, A_{VH})$ media).

Isto é diagnóstico importante: o candidato $G$ pode estar **medindo a coisa errada**, ou pelo menos estar incompleto. A geometria adversarial relevante é entre $q_H$ e seu transformado de Leontief $\tilde q(\beta)$, não entre cesta e colunas.

## Frentes para o agent team

Quatro ângulos que parecem promissores:

**Frente α (espectral):** O bloco $c\cdot[\tilde q(\beta)\, q_{H,j} - q_H\, \tilde q_j(\beta)]$ pode ser dominado por $\Sigma_V \cdot c \tilde q \cdot |\partial_j\beta|$ usando bound de Collatz-Wielandt sobre $(I - \beta A_{HH})^{-1}$. Tentar fechar a quadrática $-B_j$ via análise espectral.

**Frente β (proporcionalidade aproximada):** Mostrar que se $q_H = \kappa b_H + \delta$ com $\|\delta\|/\|b_H\|$ pequeno, então $N_j > 0$ uniformemente. Isto liga $K_{\text{composite}}$ (max_share ≤ 0.85) a uma cota de "quase-proporcionalidade".

**Frente γ (homotopia):** Conectar economias em $K_{\text{composite}}$ ao caso $q_H \propto b_H$ via deformação contínua que preserva $K_{\text{composite}}$. Se $N_j > 0$ ao longo do caminho, holds at endpoint.

**Frente δ (Schur/copositivity):** A quadrática $\Theta_j(c, q_H) = q_H^\top B_j(c) q_H$ de `rem:Bi`. Bordered matrix / Schur complement do bloco simétrico $B_j$ pode dar caracterização operacional da copositividade.

**Refinamento do candidato $G$:** o candidato atual é **provavelmente incompleto**. Um candidato refinado precisa medir o gap $\tilde q - \kappa^* q_H$ onde $\kappa^*$ minimiza $\|\tilde q - \kappa q_H\|$ (proporcionalidade ótima). Algo como:
$$
G_{\text{refined}} = (\beta-1)\, l_H\, q_H\, \tilde q_{\min} - (\beta-1)\, c \cdot |\tilde q\, q_{H,j} - q_H\, \tilde q_j|_{\max} + \text{indirect} > 0
$$
mas ainda precisa de fechamento analítico.
