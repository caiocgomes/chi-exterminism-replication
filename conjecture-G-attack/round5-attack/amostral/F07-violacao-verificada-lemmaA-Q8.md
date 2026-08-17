# F07 — VIOLAÇÃO VERIFICADA de Lemma A e Q8 no sistema canônico WA (fora de K)

**Claim auditado:** round 4 — "0 violações de Lemma A, Lemma B e Q8 no
sistema canônico WA (dentro e fora de K, na banda $\varepsilon \in [0.1,
0.2]$)" como afirmação exaustiva.

**Veredito: CONTESTADO.** Existe um equilíbrio exato do sistema canônico
(convenção B, solver de referência `f0.solve_wa_convB`, o MESMO do censo do
round 4) em que **Lemma A falha (Sdot_V < 0) e Q8 falha (chidot < 0)**.
O ponto está fora de K; o teorema K-condicional e o Lemma A algébrico em
$\varepsilon = 0$ não são tocados.

## A economia violadora (seed quente para atk-busca)

```
n = 2, eps = 0.1 (borda da banda), L_H = 1.0
A_VV     = [[0.1807, 0.0002], [0.0033, 0.0586]]        rho = 0.181 (regular, NÃO Canal B)
A_HH     = [[0.0625, 0.0290], [0.3803, 0.0129]]
A_VH     = [[0.0065, 0.0057], [0.1440, 0.6969]]        max = 0.697 (acima do cap 0.6 do 28)
Ã_HV     = [[0.0849, 0.1205], [0.3067, 0.3970]]
l_H      = [0.0535, 0.0660]
b_min    = [0.0722, 0.8311]                             max_share(b_H) = 0.920 (cesta concentrada)
eta_compose = [0.0720, 0.0749]                          (quase uniforme)
alpha_H  = 0.0112      pi_H = 0.0785
```

## O equilíbrio e as derivadas

| Grandeza | Valor |
|---|---|
| Residual do sistema | 6.66e-16 (equilíbrio exato) |
| r_V / r_H | 4.20 / 3.25 (interiores, sem degenerescência) |
| chi0 | 0.0248 |
| **Sdot_V (forma fechada)** | **-3.953e-6 < 0 $\rightarrow$ Lemma A violado** |
| **chidot (forma fechada)** | **-7.692e-7 < 0 $\rightarrow$ Q8 violado** |
| Sdot_H | -1.264e-4 < 0 (Lemma B VALE no ponto) |
| FD (h = 1e-6) | Sdot_V -3.953e-6, chidot -7.693e-7 (concorda) |
| FD h-sweep (1e-3 a 1e-9) | chidot -7.692e-7 a -7.615e-7; Sdot_V -3.953e-6 a -3.952e-6 — sinal estável em 7 ordens de h |
| Multiplicador operacional | \lambda_b = -9.9e-6, 1 - \lambda_b = +1.0000 $\rightarrow$ **sinal preservado na cesta operacional** |
| Degenerescências | nenhuma (b_min sem zeros; pi_H e alpha_H fora dos clips; chi longe de 0/1; rho(A_VV) = 0.181) |

## A violação é uma região gorda, não um ponto de faca

Vizinhança multiplicativa do ponto verificado (1.200 vizinhos viáveis):

| sigma | viáveis | chidot < 0 | Sdot_V < 0 | min chidot | min Sdot_V |
|---|---|---|---|---|---|
| 0.005 | 600 | 600 (100%) | 600 (100%) | -1.48e-6 | -4.65e-6 |
| 0.02 | 600 | 490 (82%) | 600 (100%) | -3.84e-6 | -7.03e-6 |

O ponto encontrado nem é o mais profundo da vizinhança — vizinhos chegam a
chidot -3.8e-6. A fronteira não é cruzada de leve; há uma bola de violação
em torno do ponto.

## Por que o round 4 não encontrou (a explicação é cobertura, não sorte)

| Variável | Suporte do round 4 (28) | Violador | Fator |
|---|---|---|---|
| pi_H | [0.3, 0.95] | 0.0785 | 3.8x abaixo do piso |
| alpha_H | [0.2, 1.5] | 0.0112 | 18x abaixo do piso |
| A_VH | [0.01, 0.6] | 0.697 | acima do teto |
| rho(A_VV) | corners p/ rho alto | 0.181 | regular (fora do Canal B, mas dentro da caixa) |

A conjunção pi_H $\leq$ 0.2 E alpha_H $\leq$ 0.2 E rho $\geq$ 0.79 tem **0 amostras** nos
2.535 viáveis (F04). O censo 27 tem alpha_H $\geq$ 0.2, A_VH $\leq$ 0.5, rho $\leq$ 0.6.
A região violadora está inteiramente fora do suporte de TODOS os samplers do
round 4 — os "zeros" do round 4 não carregam informação sobre ela (F02, F08).

## O que NÃO é tocado

1. **Teorema K-condicional** (max_share(b_H) $\leq$ 0.85 E chi0 $\geq$ 0.40): o
   violador tem max_share 0.92 e chi0 0.025 — longe de K. Q8 como
   Proposição condicional permanece de pé.
2. **Lemma A em \epsilon = 0** (identidade algébrica C/D): o ponto tem eps = 0.1.
3. **Lemma B**: vale no violador (Sdot_H = -1.26e-4 < 0).
4. **Teorema static-slice copositivity**: objeto diferente, não amostrado aqui.

## O que É tocado

A afirmação empírica exaustiva do round 4 ("0 violações dentro E fora de K
no sistema canônico") está falsificada: existe equilíbrio canônico fora de K
com Lemma A e Q8 negativos. As cláusulas de K não são dispensáveis para o
sistema canônico — a cesta concentrada (max_share 0.92) com pi_H baixo e
alpha_H baixo basta para virar o sinal, mesmo com rho(A_VV) regular e eps na
borda. A Conjectura G fora de K fica mais fraca do que o round 4 reportou:
a região de violação é alcançável por descida a partir da região do
falsificador histórico C2 (sonda 04 $\rightarrow$ descida 05 sigma 0.08, walk seed 1577,
reproduzida pelo protocolo 06).

**Tamanho do efeito:** primeira violação verificada de Lemma A + Q8 no
sistema canônico WA; magnitude pequena (chidot ~ -8e-7 vs margem do censo
0.078 e da região C2 0.0058) mas robusta (FD em 7 h's, vizinhança 100%
violadora, transferência operacional preservada).

**Arquivos:** `04-c2-region-probe.py` (semente 4242), `05-refine-c2.py`
(descida, sigma 0.08, walk seed 1577), `06-verify-negative.py` (protocolo),
`06-negative-verification.json` (economia completa serializada).
