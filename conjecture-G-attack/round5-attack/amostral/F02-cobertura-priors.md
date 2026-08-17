# F02 — Cobertura dos priors vs geometria dos falsificadores: CONTESTADO

**Claim auditado:** "Censo (3.000 economias): zero violações de Lemma A,
Lemma B, Q8 — dentro E fora de K" — implicitamente lido como cobertura ampla
do espaço de economias. "Sonda adversarial nos corners: cesta concentrada até
max_share 0.9989; chi0 até 0.006; rho(A_VV) até 0.99 (= corner Canal B); pi_H
até 0.95".

**Método:** censo re-rodado com o solver instrumentado (`lib_instrument.py`,
idêntico ao de referência — teste diferencial 2000 economias, 0 mismatches),
registrando a geometria de cada um dos 1264 equilíbrios aceitos
(`01-census-coverage.py`, seed 2026). Comparação com a geometria dos
falsificadores históricos: Canal A (cesta concentrada, max_share$\rightarrow$1) e
Canal B / counterex C2 (rho(A_VV)=0.945 dominante-diagonal, pi_H=0.031,
alpha_H=0.047, A_VH até 0.90, eps=0.103 — `11-counterex-C2.0.json`, arquivado).

**Resultado — o censo cobre uma caixa regular e NÃO toca nenhuma região de
falsificador histórico.** Sobre os 1264 equilíbrios aceitos:

| Variável | Min aceito | p10 | mediana | p90 | Max aceito | Região do falsificador |
|---|---|---|---|---|---|---|
| rho(A_VV) | 0.050 | 0.095 | 0.265 | 0.508 | **0.599** | Canal B: 0.79–0.99 $\rightarrow$ **0 amostras** |
| A_VH max | 0.141 | 0.288 | 0.420 | 0.482 | **0.500** | C2: 0.90 $\rightarrow$ **0 amostras ($\geq$0.6)** |
| max_share(b_H) | 0.334 | 0.509 | 0.597 | 0.748 | **0.869** | Canal A: $\geq$0.9 $\rightarrow$ **0 amostras** |
| pi_H | 0.051 | 0.077 | 0.254 | 0.662 | 0.899 | C2: 0.031 $\rightarrow$ **0 amostras (<0.05)** |
| alpha_H | 0.200 | 0.250 | 0.628 | 1.242 | 1.492 | C2: 0.047 $\rightarrow$ **0 amostras (<0.2)** |
| chi0 | 0.0246 | 0.151 | 0.427 | 0.851 | 0.998 | -4.5e-5: ~0.01 $\rightarrow$ **12 amostras** |
| r_H | 4.1e-4 | 0.023 | 0.157 | 0.498 | 1.44 | r_H $\rightarrow$ 0 excluído pelo filtro |
| r_V | 0.071 | 0.475 | 1.73 | 6.40 | 17.6 | r_V $\rightarrow$ 0 \approx Canal B (rho $\rightarrow$ 1) |

Contagens de região (definições em `01-census-coverage.py`):
- R1 (rho $\geq$ 0.79), R2 (rho $\geq$ 0.79 e pi_H $\leq$ 0.2), R3 (núcleo C2), R4
  (A_VH $\geq$ 0.6), R5 (max_share $\geq$ 0.9), R7 (C2 conjunta), R8 (max_share $\geq$
  0.98): **todas com 0 amostras viáveis**.
- R6 (chi0 $\leq$ 0.05): 12 amostras, min chidot = 0.078, min Sdot_V = 0.063.

**A sonda 28 cobre os corners que o censo não alcança, mas com buracos
próprios** (auditoria completa em F04; preliminar): pi_H \in [0.3, 0.95] —
o C2 tem pi_H = 0.031, **fora do suporte**; alpha_H \in [0.2, 1.5] — C2 tem
0.047, fora; A_VH $\leq$ 0.6 — C2 tem 0.90, fora; l_H $\geq$ 0.2 — C2 tem 0.17, fora;
n = 2 somente. O corner "Canal B" da sonda (1/4 das amostras) usa estrutura
dominante-diagonal — geométrica e quantitativamente parecida com a do C2 —
mas sempre com pi_H $\geq$ 0.3.

**Região conjunta do falsificador histórico (rho $\geq$ 0.79 E pi_H $\leq$ 0.2 E
alpha_H $\leq$ 0.2 E A_VH $\geq$ 0.6): 0 amostras no censo + 0 na sonda.** Nenhum dos
dois instrumentos do round 4 amostra o ponto em que o C2 vive. A sonda
direcionada dessa região é o `04-c2-region-probe.py` (resultado em F06).

**Margens dentro da caixa amostrada:** min chidot = 0.078 (nonK) / 0.262 (K);
min Sdot_V = 0.046. Ou seja: na caixa regular, a ausência de violação é
folgada (margens $\geq$ 0.046, ordens de grandeza acima do plateau 1e-6) — mas a
folga é uma propriedade da região regular, não uma certificação global.

**Tamanho do efeito:** 0/1264 amostras em 7 de 8 regiões de perigo
(definições conservadoras, alargadas em relação ao C2 exato); 12/1264 em
chi0 $\leq$ 0.05. A evidência de "0 violações" do censo cobre a caixa
[rho $\leq$ 0.6, A_VH $\leq$ 0.5, max_share $\leq$ 0.87, pi_H \in [0.05, 0.9], alpha_H $\geq$ 0.2,
r_H $\geq$ 4e-4, r_V $\geq$ 0.07] — e nada além dela.

**Arquivos:** `01-census-coverage.py`, `01-census-coverage-results.json`,
`lib_instrument.py`, `backup/11-counterex-C2.0.json` (geometria histórica),
`04-c2-region-probe.py`.
