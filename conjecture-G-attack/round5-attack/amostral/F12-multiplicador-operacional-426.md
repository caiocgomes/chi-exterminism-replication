# F12 — T17: multiplicador operacional rank-um com 426 checagens

**Claim auditado (coord T17):** o multiplicador operacional rank-um (mesmo
sinal cesta linear vs operacional) foi verificado em 40 checks; ampliar
para $\geq$ 200 incluindo corners — é a ponte entre a prova da cesta linear e a
cesta operacional do paper.

**Resultado: CONFIRMADO com 426 checagens, 0 falhas.**

## Protocolo (10b-multiplier-full.py, seed 7171)

Para cada ponto: resolve o sistema na cesta OPERACIONAL, computa a predição
rank-um `pred = [alpha_H·Sigma_H/L_H/(1-\lambda_b)]·(chidot_lin/alpha_H)` com
`\lambda_b = pi_H·alpha_H/L_H·D_cSigma_H`, e compara com FD end-to-end na cesta
operacional (f2.fd_dots, basket="operational").

## Resultados

| Fonte | Tentativas | Checks | Mortes da cesta op |
|---|---|---|---|
| Prior do censo | 700 | 187 | D_HB_LO 407, D_VB_LO 103, D_OUTER 3 |
| Região C2 | 700 | 13 | D_VB_LO 633 (90%) |
| **Corners reais do 28** | 900 | **146** | D_VB_LO 404, D_HB_LO 336 |
| Vizinhança do violador F07 | 80 | **80 (100%)** | — |
| Violador F07 | 1 | 1 | — |
| **Total** | | **426** | |

| Métrica | Valor |
|---|---|
| n com 1 - \lambda_b $\leq$ 0 | **0** |
| n com sign(pred) $\neq$ sign(FD) | **0** |
| worst relerr (pred vs FD) | 9.6e-4 (na vizinhança do violador) |
| mediana relerr | 1.7e-9 |
| **Violador F07** | pred -7.010e-7 vs FD -7.011e-7 (relerr 4.2e-5), 1 - \lambda_b = **+1.00001** |

## Leitura

1. **A ponte linear $\rightarrow$ operacional vale em 426 pontos** incluindo os corners
   reais do 28 (146 checks; o 10 preliminar usou um sampler de corner
   próprio que não resolveu na cesta op — os corners REAIS resolvem em 16%
   das tentativas) e a região C2 (13/700 — a cesta operacional é ainda mais
   seletiva lá, D_VB_LO 90%).
2. **O ponto load-bearing é o violador F07:** 1 - \lambda_b = +1.00001 > 0 e a
   predição bate com FD a 4.2e-5 — **a violação de Lemma A/Q8 da cesta
   linear transfere para a cesta operacional do paper**. A vizinhança
   inteira (80/80) preserva a ponte.
3. A mediana 1.7e-9 e o pior caso 9.6e-4 mantêm o gate do round 4
   (worst 3.4e-9 em 40 checks) qualitativamente, com 10x mais cobertura e
   agora incluindo corners e a região de violação. O multiplicador é a
   peça mais bem verificada da cadeia Q8.

**Arquivos:** `10-multiplier-200.py`, `10b-multiplier-full.py`,
`10b-multiplier-full-results.json`.
