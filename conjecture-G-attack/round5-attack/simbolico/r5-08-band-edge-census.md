# r5-08 — Censo de borda da banda $\varepsilon \in [0.1, 0.2]$ (T8)

Data: 2026-08-16 (frente atk-simbolico, round 5). Script: `r5-08-band-edge-census.py`; dados: `r5-08-band-edge-results.json`.

## Claim verificado

O claim do round 4 (Q8 na banda $\varepsilon \in [0.1, 0.2]$) se apoia em duas camadas com comportamentos de borda **distintos**:

1. **Identidades do dicionário (D1-D7): exatas em qualquer equilíbrio.** Pior residual sobre todas as células ($n \in \{2,3\}$, $\varepsilon \in \{0.1, 0.2, 0.21, 0.25, 0.3, 0.5, 0.9\}$, até 400 viajáveis por célula): **$5.6 \times 10^{-15}$** (D1 em $n=2, \varepsilon=0.21$). Não há degeneração algébrica para $\varepsilon > 0$: onde o equilíbrio existe, D1-D7 são teoremas de F1-F6 (r5-06) e fecham na precisão da máquina.
2. **Viabilidade: colapsa com $\varepsilon$ por dois canais.** A taxa de economias viajáveis cai monotonicamente e o canal dominante de rejeição troca de lado dentro da própria banda:

| $\varepsilon$ | 0.10 | 0.2 (borda) | 0.21 | 0.25 | 0.3 | 0.5 | 0.9 |
|---|---|---|---|---|---|---|---|
| viab. $n=2$ | 0.312 | 0.215 | 0.199 | 0.165 | 0.128 | 0.028 | 0.003 |
| viab. $n=3$ | 0.096 | 0.036 | 0.023 | 0.013 | 0.006 | 0.000 | 0.000 |

**GATE: PASS** — hipóteses H1/H2/H3 confirmadas (ver abaixo), 0 resíduos fora da precisão da máquina.

## Metodologia

Censo por célula: `diag_solve` replica o `solve_wa_conv` canônico (F1-F6, convenção B, wage-advanced) e registra o **primeiro gate que rejeita** cada economia amostrada ($n=2,3$; sampler `r5_common.sample_economy`; até 4000 tentativas ou 400 viajáveis por célula; semente 20260816). Canais de viabilidade medidos no ponto de falha:

- **canal V**: $\varepsilon \cdot p_H \tilde A_{HV} W_V e \le 1$ (viabilidade do bloco V em $r_V = 0$: $p_V(0)e - 1 \le 0$);
- **canal H**: $(p_V A_{VH} + l_H) M_H b \le 1$ (idem para o bloco H).

Nas viajáveis, D1-D7 via `dictionary_residuals` de `r5_common`, mais wedge $W$ e $\chi$ para contexto.

## Resultados

### H1 — Identidades exatas onde o equilíbrio existe (confirmada)

Pior residual por identidade sobre todas as células: D1 $5.6\times10^{-15}$, D2 $3.6\times10^{-15}$, D3 $6.7\times10^{-16}$, D4 $1.2\times10^{-16}$, D5 $4.7\times10^{-15}$, D6 $4.7\times10^{-15}$, D7 $2.0\times10^{-15}$; pior resíduo de sistema $4.0\times10^{-15}$. Nenhuma identidade degenera com $\varepsilon$ — consistente com r5-06 (teoremas de F1-F6 como álgebra livre, sem $\varepsilon$ no enunciado).

### H2 — Colapso de viabilidade por dois canais, com troca de dominância (confirmada)

Rejeições por gate nas células-chave:

| Célula | viab. | V_no_root | H_no_root | Btil_spectral | qH_neg / sigma |
|---|---|---|---|---|---|
| $n=2, \varepsilon=0.1$ | 0.312 | 24 | 857 | 0 | 0 |
| $n=2, \varepsilon=0.2$ | 0.215 | 349 | 1113 | 0 | 0 |
| $n=2, \varepsilon=0.9$ | 0.003 | 3839 | 151 | 0 | 0 |
| $n=3, \varepsilon=0.1$ | 0.096 | 179 | 3438 | 0 | 0 |
| $n=3, \varepsilon=0.3$ | 0.006 | 2942 | 1033 | 0 | 0 |
| $n=3, \varepsilon=0.5$ | 0.000 | 3971 | 29 | 0 | 0 |

- **Baixo $\varepsilon$**: o canal **H** domina (86% das rejeições em $n=3, \varepsilon=0.1$). O bloco H é o gargalo na base da banda — coerente com a estrutura: $l_H M_H b > 1$ para a maioria das economias amostradas quando $\varepsilon$ ainda não tensiona o bloco V.
- **Alto $\varepsilon$**: o canal **V** domina (99%+ em $\varepsilon \ge 0.5$). O canal V cresce **linearmente em $\varepsilon$** ($\varepsilon \cdot p_H \tilde A_{HV} W_V e$), o que explica a transição.
- **Dentro da banda** ($\varepsilon \in [0.1, 0.2]$) a viabilidade ainda é operacional ($0.215$-$0.312$ em $n=2$; $0.036$-$0.096$ em $n=3$); em $\varepsilon = 0.21$ (1% acima da borda) a queda é pequena, mas a partir de $\varepsilon \approx 0.25$-$0.3$ o censo vira deserto.
- **Sem terceiros canais**: `Btil_spectral` ocorre 1 vez em 44.685 tentativas; `qH_negative` e `sigma_le_0` nunca. Os dois canais explicam ~100% da inviabilidade amostral.
- Canais máximos entre viajáveis: canal V até 0.98, canal H até 0.98 — ambos se aproximam de 1 à medida que $\varepsilon$ sobe, mas nunca o ultrapassam no conjunto viajável (por construção).

### H3 — Degeneração em $\varepsilon = 0$ exato (confirmada por r5-03, já documentada)

Em $\varepsilon = 0$: $R_V$ singular, D1 força $p_V = 0$ e contradiz F4. O fechamento $\varepsilon \to 0^+$ é suave (r5-03: 785 economias, erro $\le 1.3\times10^{-14}$; $p_V \to$ autovetor de Perron de $A_{VV}$). Ou seja: a identidade-degeneração vive **somente no ponto exato** $\varepsilon = 0$, não na vizinhança.

### Contexto secundário

- **Wedge** (Canal B): máximo 0.33 em $\varepsilon = 0.1$, decaindo com $\varepsilon$; $r_V$ mínimo 0.045 entre viajáveis — o Canal B (divergência por $\rho(A_{VV}) \to 1$) nunca se realiza na banda (coerente com r5-03 e com o cancelamento espectral em $\varepsilon = 0$ de `canal_b_cancelamento_espectral_epsilon0`).
- **$\chi$**: mediana 0.34-0.51 nas células com amostra; máximos até 0.999 ($n=3, \varepsilon=0.25$) — o setor V pode dominar o excedente mesmo com viabilidade apertada.

## Delimitação da banda

O claim (Q8 na banda $\varepsilon \in [0.1, 0.2]$) fica delimitado dos dois lados:

- **Abaixo de 0.1**: as identidades seguem exatas até $\varepsilon \to 0^+$; o ponto $\varepsilon = 0$ é o único lugar de degeneração, e é um ponto de medida zero fora da banda (r5-03).
- **Acima de 0.2**: as identidades **continuam exatas** (não há degeneração algébrica), mas a viabilidade vira o fator limitante — a partir de $\varepsilon \approx 0.3$ o censo amostral quase não encontra economias viajáveis em $n=3$. A escolha da banda [0.1, 0.2] é, portanto, um **compromisso de viabilidade**, não uma fronteira algébrica: o teorema D2 > 0 (r5-07) vale em qualquer $\varepsilon > 0$ onde o equilíbrio existir.

## Conclusão

T8 fechado. A borda superior da banda é delimitada por **viabilidade (canais V/H)**, não por degeneração das identidades; a borda inferior é delimitada pelo **ponto exato $\varepsilon = 0$** (degeneração singular, fechamento suave por r5-03). Nenhum resíduo D1-D7 acima da precisão da máquina em 2.816 amostras viajáveis somadas.
