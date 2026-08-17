# r5-04 — Gate de credibilidade: artefatos históricos $-$2.31 e $+2.67` desaparecem no sistema canônico

**Frente:** atk-simbolico (round 5 do ataque à Conjectura G / Q8 operacional)
**Script:** `r5-04-credibility-gate.py` (+ solver congelado `adversarial_search_original_b2b6937.py`, git HEAD `b2b6937`)
**Resultado:** **GATE PASS** (GATE_A e GATE_B verdadeiros; `GATE_PASS: true` no JSON)
**Convenção:** sistema canônico round-4 (F0) — F1 sem o fator $(1+r_V)$ no RHS, F2 wage-advanced com $w=1$ no solver canônico, F5 Convention B com $L_H$ exógeno, numeraire $p_V \cdot e = 1$.

---

## Claim testado

Os dois contraexemplos históricos da certificação são artefatos de convenção e
desaparecem quando o sistema canônico round-4 é resolvido consistentemente:

1. **Artefato A (solvers originais):** $d\chi/d\pi_H = -2.31$ no near-miss
   `near_miss_C_2x2.json` (busca CMA-ES adversarial que derrubou o Q8 vetorial em
   2026-05-02). Reproduz-se o $-$2.31 **apenas** com o solver original (F1 com
   fator extra $(1+r_V)$, normalização de $\lambda_V$ própria do solver,
   Convention A com $q_H$ exógeno, F2 não-WA com contabilidade WA de
   $\Sigma_H$). No sistema canônico o mesmo ponto tem $d\chi/d\pi_H > 0$.
2. **Artefato B (fechamento $\epsilon=0$):** $+2.67$ para $\lambda_H$ sob a
   convenção errada $q = M \cdot b$ (cesta sem o fator $L_H$ no F5). Com o F5
   canônico, $\lambda_H < 0$ incondicional (Teorema 3 de
   `eps0-lambdaH-proof.md`).

## Método

- **Test A** (numérico, 1 economia — o near-miss): o solver original congelado
  reproduz `best_obj = -2.3081101131455783` com 12 dígitos
  (`A1_orig_dchi = -2.308110113145301`, `A1_reproduces_best_obj: true`). O mesmo
  ponto, resolvido pelo solver corrigido (mesma estrutura, F1 sem o fator
  extra), dá `+0.00025579`; pelo solver canônico WA, `+0.0007054` com resíduos
  do dicionário D1-D7 iguais a `3.3e-16` (todos $\leq 10^{-9}$). O equilíbrio do
  solver original viola o dicionário canônico: D1 $= 0.729$, D2 $= 1.810$,
  D3 $= 0.350$, D5/D6 $= 0.583$, D7 $= 1.677$ — não é um equilíbrio do sistema
  canônico, logo o $-$2.31 mede um outro sistema.
- **Fingerprints de detecção:** num solver com o F1 errado (fator extra
  $(1+r_V)$), exatamente D1/D2/D5/D6 falham (D1 $= 0.664$, D2 $= 0.0679$,
  D5/D6 $= 0.0596$, D3/D4/D7 $\approx 0$). Num solver com F5 errado (sem
  $L_H$), só D3 falha ($0.590$ vs fórmula $(1-L_H)\cdot b_H = 0.5676$). As
  duas assinaturas são disjuntas — o diagnóstico é robusto.
- **Test B** (numérico, 785 economias com $n \in \{2,3\}$, $r$ livre,
  $w$ endógeno): identidades do fechamento corrigido —
  - $C/D = L_H\left[1 + \dfrac{w}{(1+r)D}\right]$ (Teorema 1): erro máx.
    $2.2 \times 10^{-15}$;
  - $\delta\sigma_0 = v - wT$ (Teorema 2): erro máx. $1.3 \times 10^{-14}$;
  - cancelamento $\lambda_H = -(C/D)v/L_H + \delta\sigma_0 = -w\left[\dfrac{v}{(1+r)D} + T\right]$
    (Teorema 3): erro máx. $5.8 \times 10^{-15}$;
  - **resíduo da convenção errada:** $\lambda_w - \lambda_{closed} =
    v\left(1 + \dfrac{w}{(1+r)D}\right)\left(1 - \dfrac{1}{L_H}\right)$,
    erro máx. $7.1 \times 10^{-15}$;
  - flip de sinal: 320/785 economias com $q = M \cdot b$ (convenção errada)
    dão $\lambda_H > 0$; com o denominador $L_H^{h} = 2L^{*}$ ($L^{*} = v(1+x)/(v-wT)$,
    flip garantido), **785/785** viram — o mecanismo do artefato
    ($L_H > L^{*} \iff \lambda > 0$, com $\delta\sigma_0 = v - wT > 0$) é
    verificado em toda a amostra.
- **Test B simbólico** (sympy, $n=2$ com coeficientes literais): as quatro
  identidades do fechamento são **exatas** (diferença simbolicamente nula;
  `sp.cancel` retorna 0), incluindo a fórmula do resíduo da convenção errada.

## Expressões de resíduo (TERMO-DE-ERRO)

1. **F1 errado (artefato $-$2.31):** a identidade D1-D2-D5-D6 canônica deixa
   resíduo
   $$ \text{D2} = (1+r_H)\,\eta\, \tilde l_V R_V A_{VH} $$
   em geral, mas com o fator extra no RHS o resíduo passa a ser
   $$ \text{D1} = \| p_V - (1+r_V)(\eta \tilde l_V + \varepsilon p_H \tilde A_{HV}) R_V \| . $$
2. **F5 errado (artefato $+2.67$):** com $q = M \cdot b$ em vez de
   $q = M \cdot L_H b$,
   $$ \lambda_w - \lambda_{closed} = v\left(1 + \frac{w}{(1+r)D}\right)\left(1 - \frac{1}{L_H}\right), \qquad L^{*} = \frac{v(1+x)}{v - wT}, \quad x = \frac{w}{(1+r)D}, $$
   flip $\iff L_H > L^{*}$; o resíduo **não** é $v[1 - (1+x)/L_H]$ (primeira
   tentativa, refutada numericamente com erro 5.53) — o termo $+vx$ vem da
   expansão de $-\lambda_{closed} = -(v - wT) - vx$.

## Convenção e escopo

Round-4 canônico (F1-F6, $\eta=0$ na banda $\varepsilon \in [0.1, 0.2]$);
Test B usa o fechamento corrigido de `eps0-lambdaH-proof.md` ($p = (1+r) w l S$,
cesta $l M b = 1$, $w$ endógeno, $r$ livre). Fora de escopo: $L_H$ exógeno
(fixo por economia), $n \in \{2, 3\}$, basket linear.

## Veredito

**PASS.** Os dois artefatos históricos são reproduzidos e explicados: o $-$2.31
é um equilíbrio de um sistema não-canônico (F1 errado + convenções mistas) e o
$+2.67$ é um erro de convenção no F5; ambos somem no sistema canônico, e cada
um deixa uma assinatura diagnóstica disjunta (D1/D2/D5/D6 vs D3). Implicação
para o paper: o registro do round-4 ("contraexemplo adversarial era artefato",
`q8_contraexemplo_adversarial.md`, `f1_convention_correction.md`) é
confirmado em precisão 1e-12 sobre o próprio near-miss, e o Teorema 3 do
fechamento $\epsilon=0$ ganha o primeiro cross-check numérico bem-sucedido em
785 economias.
