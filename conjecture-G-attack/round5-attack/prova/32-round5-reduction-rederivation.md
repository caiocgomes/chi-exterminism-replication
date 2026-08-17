# Round 5, atk-prova — Re-derivação passo a passo da redução exata de Lemma B(ε)

Data: 2026-08-16. Alvo 2 da missão: refazer a derivação de `29-round4-F3-lemmaB.md`
à mão e caçar buracos. Convenção: F0 canônica (WA, Convention B, η=0).

**Status: CONFIRMADA — a redução é exata sob {η=0, WA, w=1, cesta linear, D₂≠0}.
Nenhum termo esquecido, nenhuma hipótese implícita além de D₁+D₂ e álgebra de
resolventes. A dependência de convenção é real e precisa (ver §4).**

## 0. Objetos e sistema

η=0, ε fixo na banda. R_V=(I−(1+r_V)A_VV)^{−1}, W_V=(I−A_VV)^{−1},
\hat B=A_HH+ε\tilde A_HV R_V A_VH, \tilde B=A_HH+ε\tilde A_HV W_V A_VH,
W=\hat B−\tilde B, S_B=(I−(1+r_H)\hat B)^{−1}, \tilde M=(I−\tilde B)^{−1}.

F1 → D1: p_V = ε p_H \tilde A_HV R_V (η=0). F2(WA): p_H(I−(1+r_H)A_HH)=(1+r_H)(p_V A_VH + l_H).
Substituindo D1 em F2: p_H(I−(1+r_H)\hat B)=(1+r_H)l_H, i.e. p_H=(1+r_H)l_H S_B.  [D2]
F3: p_H b=1, b=b_min+c·η_c (cesta linear, c:=π_H α_H). F4: p_V·e=1.
F5+F6: q_H=\tilde M b L_H (e q_V=W_V A_VH q_H); \tilde B independe de preços.
Σ_H=δ p_H q_H, δ=r_H/(1+r_H).

## 1. Preços: L4 (reproduzido)

Diferencia F2: ṗ_H M_H − ṙ_H p_H A_HH = ṙ_H(p_V A_VH+l_H) + (1+r_H)ṗ_V A_VH,
M_H:=I−(1+r_H)A_HH. Usa F2 puro para substituir p_V A_VH+l_H = p_H M_H/(1+r_H):

ṗ_H M_H = ṙ_H p_H[A_HH + M_H/(1+r_H)] + (1+r_H)ṗ_V A_VH.

**Cancelamento WA** (verificado em sympy em F1): A_HH + (I−(1+r_H)A_HH)/(1+r_H) = I/(1+r_H).
Logo ṗ_H M_H = ṙ_H p_H/(1+r_H) + (1+r_H)ṗ_V A_VH, e com
ṗ_V = ε ṗ_H \tilde A_HV R_V + ṙ_V g (g:=p_V A_VV R_V, pois dR_V/dr_V=R_V A_VV R_V):

ṗ_H[I − (1+r_H)(\hat B−A_HH)S_H] = ṙ_H p_H S_H/(1+r_H) + (1+r_H)ṙ_V (g A_VH)S_H,
S_H:=(I−(1+r_H)A_HH)^{−1}. Agora o colchete: I−(1+r_H)(\hat B−A_HH)S_H =
[S_H^{−1}−(1+r_H)(\hat B−A_HH)]S_H = [I−(1+r_H)\hat B]S_H = S_B^{−1}S_H.
Invertendo (à direita): ṗ_H = (ṙ_H/(1+r_H)) p_H S_B + (1+r_H)ṙ_V (g A_VH) S_B.  [L4]

F3-dot: ṗ_H b = −v (v:=p_H η_c). F4-dot: ε ṗ_H m + ṙ_V(g·e)=0 (m:=\tilde A_HV R_V e).
Projetando L4 em b e m:

[ u_1      (1+r_H)u_2 ] [ṙ_H/(1+r_H)]   [ −v ]
[ ε·phm    κ          ] [ṙ_V        ] = [  0 ]

u_1=p_H S_B b, u_2=g A_VH S_B b, phm=p_H S_B m, κ=ε(1+r_H)(g A_VH S_B m)+(g·e).
D₂:=u_1κ−(1+r_H)u_2ε·phm. Cramer:
ṙ_V = v ε phm/D₂,  ṙ_H = −(1+r_H)v κ/D₂.  [L4-fechado]

## 2. Identidades I-1/I-2/I-3 (todas reproduzidas à mão)

**I-1 (série mista)**: r_H S_B \tilde M = (1+r_H)S_B − \tilde M − (1+r_H)S_B W \tilde M.
Prova: S_B[r_H I+(1+r_H)W]\tilde M = S_B[(1+r_H)\hat B−I + (1+r_H)I−... ]; direto:
S_B[r_H I+(1+r_H)\hat B] = −I+(1+r_H)S_B  (pois S_B[(1+r_H)\hat B−I]=−I).
LHS = [−I+(1+r_H)S_B]\tilde M − (1+r_H)S_B B̃ \tilde M = −\tilde M+(1+r_H)S_B\tilde M−(1+r_H)S_B(\tilde M−I)
= (1+r_H)S_B − \tilde M.  (usa B̃ \tilde M = \tilde M − I; álgebra pura, valida p/ quaisquer matrizes)

**I-2 (δσ misto)**: δ p_H \tilde M η_c = v − \tilde T − Ω_η  (\tilde T:=l_H \tilde M η_c, Ω_η:=p_H W \tilde M η_c).
Prova: v−\tilde T−Ω_η = [p_H(I−W \tilde M) − l_H]\tilde M η_c.
I−W\tilde M = I−(\hat B−\tilde B)\tilde M = I−\hat B \tilde M + (\tilde M−I) = (I−\hat B)\tilde M.
p_H(I−\hat B) − l_H = p_H(I−\hat B) − p_H(I−(1+r_H)\hat B)/(1+r_H)   [de D2: l_H=p_H S_B^{−1}/(1+r_H)]
= p_H[(1+r_H)(I−\hat B)−(I−(1+r_H)\hat B)]/(1+r_H) = δ p_H.  QED.
**Hipóteses: D1+D2 (η=0) + álgebra. Nada mais.**

**I-3 (colapso do bracket)**: p_H \tilde M b/(1+r_H) + δ p_H S_B \tilde M b = u_1 − Ω_b.
Prova: I/(1+r_H)+δ S_B = [I+r_H S_B]/(1+r_H) = S_B[S_B^{−1}+r_H I]/(1+r_H) = S_B(I−\hat B).
LHS = p_H S_B(I−\hat B)\tilde M b = p_H S_B(I−W\tilde M)b = u_1 − Ω_b.  QED (mesma álgebra).

## 3. A redução principal (reproduzida)

d/dc(Σ_H/L_H) = [δ̇ p_H q_H + δ ṗ_H q_H]/L_H + δ p_H q̇_H/L_H,  q̇_H = \tilde M η_c L_H.

Usando L4 projetado em \tilde M b e I-3:
[δ̇ p_H q_H + δ ṗ_H q_H]/L_H = (ṙ_H/(1+r_H))(u_1−Ω_b) + r_H ṙ_V (g A_VH)S_B \tilde M b.

Plug L4-fechado:
= (v/D₂)[−κ(u_1−Ω_b) + r_H ε phm (g A_VH)S_B \tilde M b].

**Claim central**: −κ(u_1−Ω_b) + r_H ε phm (g A_VH)S_B \tilde M b = −(D₂+Δ), com Δ como em F3.
Verificação (à mão, agrupando):

Soma = κΩ_b − εphm(1+r_H)(g A_VH S_B b) + r_H ε phm (g A_VH)S_B \tilde M b + Δ
     = Ω_b ε(1+r_H)(g A_VH S_B m)                       [κ−(g·e)=ε(1+r_H)(g A_VH S_B m)]
       + ε phm·X·[r_H S_B \tilde M − (1+r_H)S_B + \tilde M + (1+r_H)S_B W \tilde M]·b
       + ε(1+r_H)[phm(X S_B W \tilde M b) − (X S_B m)Ω_b]   [X:=g A_VH]
     = ε(1+r_H)(X S_B m)[Ω_b − p_H S_B W \tilde M b]   [bracket de phm anula por I-1]
     = 0.   [definição de Ω_b]

**QED: [δ̇ p_H q_H + δ ṗ_H q_H]/L_H = −v(D₂+Δ)/D₂, e portanto**

  d/dc(Σ_H/L_H) = −v − vΔ/D₂ + δ p_H \tilde M η_c = −(\tilde T+Ω_η) − vΔ/D₂   [I-2]

que é exatamente a caixa de `29-round4-F3-lemmaB.md`. A verificação numérica a
3.9×10^{−15} do round 4 é consistente: é uma identidade algébrica.

## 4. Hipóteses e limites da redução (achados)

1. **η=0 é load-bearing**: D1 (p_V fechado) entra em D2, ṗ_V e em I-2/I-3.
   Com η>0: p_V = εp_H\tilde A_HV R_V + η l̃_V R_V; D2 ganha (1+r_H)η l̃_V R_V A_VH no RHS;
   Σ_V ganha η l̃_V(R_V−W_V)A_VH q_H ≥ 0 (ver memo do dicionário). A redução de Lemma B
   NÃO vale verbatim com η>0. No censo η=0 — consistente; a perturbação l_V=η do
   paper (memória Q8-perturbation) está fora do alcance da prova atual.
2. **Cesta linear é load-bearing**: q̇_H = \tilde M η_c L_H usa ḃ=η_c e \tilde B
   c-independente. O caso operacional é coberto pelo multiplicador rank-um de F2,
   que re-derivei e é EXATO: toda resposta (preços e quantidades) escala pela
   magnitude comum α_H(f+π_H f'), f:=Σ_H/L_H, pois a direção de perturbação é a
   mesma (η_c). Logo f' = α_H f D_c f/(1−λ_b), λ_b=π_H α_H D_c f <0 por Lemma B —
   denominador >1, sem pólo. Mesmo multiplicador vale para χ, Σ_V, q_H.
3. **D₂≠0 é necessário** (inversão do sistema L4). D₂=0 ⇒ comparativa estática
   singular (bifurcação) — a fórmula quebra não por termo esquecido, mas por
   inexistência de derivadas. Por isso o alvo D₂≤0 é o ponto de pressão correto.
4. **Nenhuma hipótese de positividade/espectralidade** além de existência dos
   resolventes: I-1/I-2/I-3 e a redução valem para A_HH imprimitivo, A_VV cíclico,
   W com zeros etc. (L1 do F1 "entrywise >0 sob primitividade" é mais forte que o
   necessário para a redução).

## 5. Veredito

- Redução exata: **CONFIRMADA** (sem buracos).
- Multiplicador operacional rank-um: **CONFIRMADO** por derivação (linearidade da
  resposta em L4 + q̇; verificado numericamente em F2 a 3.4e-9).
- Pontos de pressão reais: D₂≤0 (alvo 1, busca em curso) e Δ<0 em n_V≥2 (alvo 3).
