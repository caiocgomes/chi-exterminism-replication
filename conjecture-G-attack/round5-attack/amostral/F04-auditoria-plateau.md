# F04 — Auditoria do plateau +1.1e-6 e cobertura da sonda adversarial

**Claim auditado:** "o refinamento adversarial estaciona em chidot = +1.1e-6"
(implicação: a fronteira $\dot\chi = 0$ não é alcançável; a violação não existe
no sistema canônico) e "30.000 amostras adversariais $\rightarrow$ 2.535 equilíbrios
viáveis" como cobertura do espaço perigoso.

**Método:** `02-sharpness-audit.py` (seed 31415) — (a) estatísticas de cobertura
dos 2.535 viáveis em (rho(A_VV), pi_H, alpha_H, A_VH, max_share, chi0);
(b) re-execução da descida do 28 com múltiplos seeds/sigmas a partir dos
mesmos pré-amostrados; (c) minimização DIRETA de Sdot_V (não de chidot) por
descida; (d) sonda de vizinhança do recorde do round 4 (4.000 vizinhos por
sigma, 16.000 no total).

**Resultado:**

1. **O plateau é CONTESTADO como "estaciona".** Com o mesmo sigma=0.08 da
   descida do round 4 e seeds novos (7, 31415), o mínimo final cai para
   3.5e-8 e 7.1e-8 — **~30x abaixo do +1.1e-6 do round 4**. O +1.1e-6 era
   artefato de seed do walk único do round 4 (a descida com o seed original
   não estava estagnada em um mínimo estrutural; havia espaço para mais 1.5
   ordem de magnitude). A leitura correta: a descida do round 4 "chegou
   perto de 0 mas não provou que não há negativo", e o recorde dela não era
   um teto.
2. **Mas a vizinhança do recorde é limpa:** 16.000 vizinhos (sigmas 0.001 a
   0.08) do ponto com chidot 1.1e-6: 0 com chidot < 0, 0 com Sdot_V < 0.
   Não há um "buraco" negativo em volta do recorde do round 4.
3. **Minimização direta de Sdot_V:** as descidas empurram Sdot_V até
   1.8e-9 (sigma 0.08) sem nunca cruzar 0 (n_neg_SV_visited = 0 em todas as
   sigmas). Confirma o mecanismo do F07-adjacente já descrito na
   caracterização: chidot $\rightarrow$ 0 pela aniquilação do wedge
   ($\Sigma_V = p_H W q_H \rightarrow 0$), não por Canal B. A fronteira
   Sdot_V = 0 é alcançável assintoticamente mas não é cruzada a partir
   destes pontos de partida.
4. **Cobertura dos 2.535 viáveis (a lacuna):**

   | Variável | Suporte amostrado (28) | Viáveis | Observação |
   |---|---|---|---|
   | pi_H | [0.3, 0.95] | min 0.3001 | **0 viáveis com pi_H < 0.3** |
   | alpha_H | [0.2, 1.5] | min 0.2001 | **0 viáveis com alpha_H < 0.2** |
   | A_VH | [0.01, 0.6] | max 0.5998 | **0 viáveis com A_VH > 0.6** |
   | rho(A_VV) | corners | 0 em [0.85, 0.90) e [0.95, 0.99); 9 em [0.90, 0.95) | densidade esparsa no Canal B |
   | max_share(b_H) | até 0.999 | 593 $\geq$ 0.9; 106 $\geq$ 0.98 | cobertura boa |
   | **n_C2_joint** (rho $\geq$ 0.79 E pi_H $\leq$ 0.2 E alpha_H $\leq$ 0.2) | — | **0** | **a região do falsificador histórico não é amostrada** |

**Tamanho do efeito:** (a) o "plateau" cai 30x com seeds novos — não é
estrutural; (b) a sonda adversarial do round 4 tem cobertura ZERO na
conjunção que define a região do falsificador histórico (pi_H < 0.3,
alpha_H < 0.2, A_VH > 0.6); todo o "0 violações" da sonda vale num
subespaço que exclui a região perigosa. Combinado com F07 (violação
verificada em pi_H 0.079, alpha_H 0.011, A_VH 0.70), a explicação é direta:
**o round 4 não encontrou a violação porque o sampler dela nunca amostrou o
espaço onde ela mora**.

**Arquivos:** `02-sharpness-audit.py`, `02-sharpness-audit-results.json`.
