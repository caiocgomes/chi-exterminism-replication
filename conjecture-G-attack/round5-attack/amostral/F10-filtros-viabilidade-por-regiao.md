# F10 — T1: viabilidade por região e a pergunta "violação atrás do filtro?"

**Claim auditado (coord T1):** o filtro de viabilidade do solver
(0 < chi < 1, resolventes positivos, rho(Btil) < 1, resíduo $\leq$ 1e-10) pode
excluir sistematicamente a região de violação. Quantificar viáveis vs
inviáveis por região; existe economia inviável arbitrariamente perto de
viável com chidot $\leq$ 0?

**Resultado: o filtro é condição de existência, não truncador de fronteira;
não há evidência de região de violação escondida atrás da viabilidade.**

## Viáveis vs inviáveis por região (taxa por tentativa (economia, eps))

| Região | Tentativas | Viáveis | Taxa | Morte dominante |
|---|---|---|---|---|
| Prior do censo (27/01) | 9.000 | 1.264 | 14.0% | D_HB_LO 6.750 (87%) — r_H* < 0 |
| Região C2 (04/09) | 6.000 | 101 | 1.7% | D_VB_LO 5.462 (91%) — r_V* < 0 |
| Família tripla (07) | 25.000 | 55 | 0.22% | D_VB_LO + D_HB_LO |
| n=3 cíclico (09) | ~2.000 | ~28 | 1.4% | D_VB_LO |

As duas mortes dominantes são condições de não-existência do equilíbrio:
D_HB_LO = f(r_H $\rightarrow$ 0+) > 0 (a taxa de lucro de H não existe em nenhum
r_H > 0); D_VB_LO = p_V(0) soma > 1 (nenhum r_V resolve F1-F4). Não é o
solver recusando pontos válidos — é o sistema sem solução naquele ponto.

## "Inviável arbitrariamente perto de viável com chidot $\leq$ 0?"

Três evidências contra:

1. **Relaxar o filtro não admite nada:** r_H floor 1e-9 $\rightarrow$ 1e-16: 0 novos
   equilíbrios (03). As 6.750 mortes D_HB_LO são estruturais (r_H* < 0
   genuinamente), não pontos de fronteira.
2. **As mortes D_VB_LO são longe da fronteira:** das 986, apenas 45 têm
   margem f(0) \in [-0.01, 0.05]; mesmo essas não são admitidas com gates
   relaxados — o equilíbrio falha em outro gate (chi, resíduo). A fronteira
   r_V $\rightarrow$ 0 tem densidade zero no prior do censo (100.000 tentativas
   direcionadas, 0 viáveis — 03 parte C).
3. **As violações encontradas são VIÁVEIS e interiores:** os dois
   violadores verificados (F07: residual 6.7e-16, chi0 0.0248; F09:
   residual 1.3e-15, chi0 0.0017) passam por TODOS os gates do censo e têm
   vizinhança 100% viável (F07: 600/600 em sigma 0.005). A região de
   violação não está do outro lado do filtro — está no lado viável, apenas
   fora do suporte amostrado (F02/F04/F09).

## Conclusão para o veredito

O filtro não explica o "0 violações": ele não separa a região de violação
da região amostrada (a violação é viável). O que separa é a COBERTURA: o
prior do censo (rho $\leq$ 0.6, A_VH $\leq$ 0.5, alpha_H $\geq$ 0.2, pi_H $\geq$ 0.05) e o
sampler adversarial (pi_H $\geq$ 0.3, alpha_H $\geq$ 0.2, A_VH $\leq$ 0.6) não geram os
pontos onde chidot vira negativo (F02, F04, F07, F09). A frase do round 4
"0 violações" vale para o suporte amostrado, não como teorema — e o
suporte amostrado exclui exatamente as regiões onde as duas violações
verificadas vivem.

**Arquivos:** `01-census-coverage-results.json`, `03-relaxed-filters-results.json`,
`09-c2-eps-bands-results.json`, `07-tripla-chidot-results.json`.
