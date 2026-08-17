# Round 5, atk-prova — Onde o dicionário D1-D7 deixa de ser exato

Data: 2026-08-16. Alvo 4 da missão: limites do dicionário efetivo
(`25-round4-F0-conventions.md` §3) sob ε→0, ρ(A_VV)→1, A_HH imprimitivo e
π_V>0. Convenção F0 canônica (WA, Convention B, η=0 na banda).

Resumo: o dicionário é exato por álgebra em TODO ε>0 e para quaisquer
matrizes; as quebras são (i) η>0 — correções computáveis não-negativas;
(ii) ε=0 exato — descontinuidade real, reorganizada pelo limite de Perron;
(iii) ρ(A_VV)→1 — NÃO quebra (r_V se ajusta); (iv) imprimitividade e π_V
lado-cesta — não quebram.

## 1. η > 0 (perturbação l_V = η do paper) — QUEBRA COM CORREÇÃO CONHECIDA

F1 com η>0: p_V = η l̃_V R_V + ε p_H \tilde A_HV R_V. Então:

- **D1 falha**: p_V = ε p_H \tilde A_HV R_V + η l̃_V R_V (termo extra ≥ 0).
- **D2 falha**: p_H(I−(1+r_H)\hat B) = (1+r_H)(l_H + η l̃_V R_V A_VH).
- **D5 falha**: p_V A_VH q_H = p_H(\hat B−A_HH)q_H + η l̃_V R_V A_VH q_H.
- **D6 falha**: Σ_V(net) = p_H W q_H + η l̃_V(R_V−W_V)A_VH q_H.
  Prova: Σ_V = p_V A_VH q_H − η l̃_V q_V − ε p_H \tilde A_HV q_V, q_V = W_V A_VH q_H,
  e R_V − W_V = r_V W_V A_VV R_V ≥ 0. Correção = η r_V l̃_V W_V A_VV R_V A_VH q_H ≥ 0
  entrywise — o wedge bilinear **subestima** Σ_V na presença de trabalho em V.
- **D7 não falha** (identidade dual WA não envolve η — deriva só de F2).
- **D3/D4 não falham** (álgebra pura, sem p_V).

Consequência: a redução de Lemma B (`32-round5-reduction-rederivation.md`) usa
D1+D2 em I-2/I-3 e em ṗ_V — **vale só em η=0**. A reivindicação de robustez
"Q8 com l_V = η" do paper (memória q8-perturbacao-robusta) NÃO é coberta pelo
teorema do round 4; ela depende de outra maquinaria (ε=0). No censo η=0 —
consistente.

## 2. ε → 0 — DESCONTINUIDADE REAL EM ε=0 (limite singular de Perron)

Em todo ε>0 as identidades D1-D7 são exatas (álgebra; W = ε\tilde A_HV(R_V−W_V)A_VH).
Em ε=0 exato, o sistema F1 muda de caráter (RHS = 0): p_V = autovetor de
Perron à esquerda, r_V = r_Vmin = 1/ρ(A_VV) − 1 exato. Nesse ponto:

- **D1 falha**: ε·(·) = 0 ≠ Perron.
- **D6 falha**: W = \hat B − \tilde B = 0 ⇒ p_H W q_H = 0, mas Σ_V = p_V A_VH q_H > 0
  (V vende a H sem custos de H). A identidade é **descontínua em ε=0**:
  o limite ε→0 do lado direito NÃO é o valor em ε=0.

O que salva a continuidade: pela normalização F4 (p_V·e=1), o equilíbrio força
(1+r_V)ρ(A_VV) = 1 − s_0 com s_0 = ε·(p_H \tilde A_HV u_P)(w_P e)/(w_P u_P) + o(1)
(overlap de Perron) — finito, O(ε). Logo εR_V → (projetor de Perron)·(fator),
p_V(ε) → múltiplo do autovetor de Perron, e ε(R_V−W_V)A_VH q_H → limite finito
que coincide com a contabilidade direta em ε=0: Σ_V(ε→0) = p_V(0)A_VH q_H.
A "reorganização exata da geometria singular" citada em F0 é essa: o dicionário
vale no limite, não no ponto. A maquinaria de ε=0 (thm:lambdaH-eps0) é separada
e não usa o dicionário. Nada a corrigir na banda [0.1, 0.2]; alerta para quem
extrapolar o dicionário até ε=0.

## 3. ρ(A_VV) → 1 (corner Canal B) — NÃO QUEBRA

Por F4, r_V se auto-ajusta: (1+r_V)ρ = 1 − s_0 com s_0 = O(ε) (ver §2), de modo
que R_V ~ O(1/ε) — **limitado**, independente de ρ. As identidades continuam
exatas; o condicionamento dos resolventes fica ~1/s_0, mas na banda s_0 ≥ 0.1·(overlap).
O corner ρ=0.99 do censo F2b é exatamente este regime — coerente com zero
violações. A única degradação é numérica (resolvente ~ 1/ε), não estrutural.
(Observação: a leitura ingênua "ρ→1 ⇒ R_V→∞" é falsa no sistema canônico
porque F4 amarra (1+r_V)ρ a 1−O(ε).)

## 4. A_HH imprimitivo — NÃO QUEBRA

Todas as identidades D1-D7 e a redução de Lemma B são algébricas (ver memo 32):
valem para A_HH cíclico, bloco-triangular etc., desde que os resolventes
existam (ρ((1+r_H)\hat B)<1, ρ(\tilde B)<1 — garantidos por soluções positivas
via Hawkins-Simon). O que a imprimitividade mata é a versão forte de L1
("S_B, \tilde M entrywise > 0 sob primitividade") — mas a redução só usa
semi-positividade (u_1 = p_H S_B b > 0 segue de p_H ≥ 0, S_B ≥ 0, b ≥ 0 com
p_H b = 1). Não load-bearing. (S_B ≥ 0 entrywise vale sempre: série de Neumann
de (1+r_H)\hat B ≥ 0.)

## 5. π_V > 0 — NÃO QUEBRA (no papel de parâmetro de cesta)

O dicionário D1-D7 é param-free: identidades no equilíbrio, válidas para
qualquer (π_H, π_V) que não altere F1-F6. Um π_V que entre só na cesta (lado
de quantidades/numéraire de V, análogo do π_H) não toca nenhuma identidade;
entra apenas nas derivadas (L4 via F3-dot). Um π_V que entre em F1 (markup ou
preço de V) tem a mesma estrutura de correção do η (§1) — e a redução de
Lemma B deixa de valer verbatim. No sistema canônico do round 4 não existe π_V
no preço — consistente.

## 6. Tabela de veredito

| Regime | D1-D7 exatos? | Redução Lemma B? | Severidade |
|---|---|---|---|
| banda ε∈[0.1,0.2], η=0 | SIM (≤5.5e-13) | SIM (3.9e-15) | — |
| η>0 (l_V=η) | NÃO (correções ≥0 computáveis, §1) | NÃO verbatim | média (fora do censo) |
| ε=0 exato | NÃO (D1, D6; §2) | NÃO (L4 degenera) | baixa (maquinaria própria ε=0) |
| ε→0 limite | SIM (via Perron) | SIM (no limite) | baixa |
| ρ(A_VV)→1 | SIM (r_V se ajusta) | SIM | baixa (condicionamento 1/ε) |
| A_HH imprimitivo | SIM | SIM | nula |
| π_V cesta | SIM | SIM (L4 adapta) | nula |
| π_V preço (F1) | NÃO (como η) | NÃO verbatim | média (fora do sistema) |
