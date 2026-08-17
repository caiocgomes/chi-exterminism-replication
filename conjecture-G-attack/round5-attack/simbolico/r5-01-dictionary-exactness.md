# r5-01 — Exatidão do dicionário efetivo D1-D7: EXATO, não só de 1ª ordem

**Frente:** atk-simbolico (round 5)
**Script:** `r5-01-dictionary-exactness.py`
**Resultado:** **GATE PASS** (M1 144/144, M3 252/252, M4 300/300; M2 gated)
**Convenção:** canônica round-4 (F0) — F1 **sem** fator $(1+r_V)$ no RHS, F2
wage-advanced, F4 $p_V \cdot e = 1$, F5 Convention B com $L_H$ exógeno, F6
$q_V = (I-A_{VV})^{-1} A_{VH} q_H$, $\Sigma_V = p_V A_{VH} q_H - \eta \tilde l_V q_V - \varepsilon p_H \tilde A_{HV} q_V$.

---

## Pergunta

O round 4 afirma um dicionário efetivo **exato** ($\hat B$, $\tilde B$,
$W = \hat B - \tilde B$, $\Sigma_V = p_H W q_H$) em $\eta = 0$. "Exato" é
verdade, ou esconde termos de ordem superior em $(\eta, \varepsilon)$
truncados? E em $\eta > 0$, qual é o termo de erro explícito?

**Resposta (estrutura, verificada abaixo):**

1. **D3, D4, D7 são EXATOS para todo $\eta \geq 0$, $\varepsilon \geq 0$**
   (álgebra pura de F5/F6, álgebra de resolventes, álgebra de F2 — sem
   conteúdo de equilíbrio).
2. **D1, D2, D5, D6 são EXATOS para todo $\eta = 0$, $\varepsilon > 0$**:
   a dependência em $\varepsilon$ é totalmente ressumada em
   $R_V = (I-(1+r_V)A_{VV})^{-1}$ — não há truncamento de 1ª ordem em
   $\varepsilon$ nenhum.
3. **Em $\eta > 0$ os resíduos são EXATAMENTE lineares em $\eta$** (sem
   $\eta^2$, sem cruzado $\eta \varepsilon$), com fórmulas fechadas:
   - D1: $\eta \tilde l_V R_V$
   - D2: $(1+r_H)\, \eta \tilde l_V R_V A_{VH}$
   - D5: $\eta \tilde l_V R_V A_{VH} q_H$
   - D6: $\eta \tilde l_V (R_V - W_V) A_{VH} q_H$

   (Nota de 2ª ordem: o equilíbrio $r_V$ desloca com $\eta$ dentro de $R_V$,
   então a expansão de Taylor em $\eta$ do resíduo tem $O(\eta^2)$ vindo de
   $r_V'(0)$; a FÓRMULA acima é exata no ponto de equilíbrio para qualquer
   $\eta$.)
4. **Em $\varepsilon = 0$ exato** o dicionário degenera (fronteira do escopo,
   banda declarada $\varepsilon \in [0.1, 0.2]$): $R_V$ singular; D1 força
   $p_V = 0$ sob a solução homogênea ou $p_V = \eta \tilde l_V R_V$ sob a
   não-homogênea; resíduos de canto D2 $= (1+r_H) p_V A_{VH}$, D5
   $= p_V A_{VH} q_H$, D6 $= p_V A_{VH} q_H - \eta \tilde l_V q_V$ (verificado
   em `r5-03` C2 a $10^{-15}$). O limite $\varepsilon \to 0^+$ de todo resíduo
   é 0 (singularidade removível; `r5-03` C).

## M1 — Identidades bloco a bloco, coeficientes literais, $n_H \times n_V \in \{2,\ldots,5\}^2$ (PASS)

**Claim:** cada resíduo do dicionário se expressa através dos resíduos F
(F1, F2, F5, F6), que se anulam em equilíbrio. Identidades polinomiais sem
inverter nada.

**Método:** matrizes simbólicas com entradas literais ($aHH_{ij}$, $R_{ij}$,
etc.); cada check computa $sp.expand(mult \cdot expr - claim)$ e exige
cancelamento a zero exato via `sp.cancel` (necessário para os coeficientes
racionais como $r_H/(1+r_H)$ em D7, que `expand` não dobra). Checks: D2, D3,
D4, D5, D6, D7 + formas em equilíbrio D5_at_equil ($p_V$ substituído de F1),
D6_at_equil ($p_V$ e $q_V$ substituídos de F1/F6) e D1_at_equil (D1 é F1
reformulado; some identicamente).

**Resultado: 144/144 checks OK** (16 combinações $\times$ 9 checks), diferenças
simbolicamente nulas, zero tolerância.

**Bugs corrigidos durante a verificação (artefatos da própria suite):**
1. `_symrow` gerava a linha com o símbolo indexado pela linha ($i$, sempre 0)
   — todos os elementos da linha colapsavam no mesmo símbolo
   (ex.: $p_V = [pV0, pV0]$), o que corrompia as substituições em equilíbrio
   (o dicionário de substituição colapsava para uma entrada). Corrigido para
   indexar pela coluna ($j$). As substituições em equilíbrio falhavam por
   causa disso; a álgebra em si estava correta.
2. O zero-check usava só `expand`; com o multiplicador $(1+r_H)$ contra o
   coeficiente $r_H/(1+r_H)$ de D7 sobram termos racionais
   ($-r_H^2/(r_H+1)$, $-r_H/(r_H+1)$) que se cancelam apenas com `sp.cancel`.
   Corrigido; `sp.cancel(diff) = 0` exato.

## M2 — Expansão entrywise completa (GATED, blowup documentado)

**Método:** inversos explícitos ($R$, $W$, $S$, $M_{inv}$) e ponto fixo
acoplado F1-F2 entrado entrywise, $n = 2$. O caso $n = 2$ com resolventes
literais aninhados grinda o GCD polinomial do sympy (36+ min de CPU sem
saída; morto). **Gate `R5_M2=1`** para reexecutar. A exatidão repousa em M1
(nível bloco, todo $n \leq 5$) + M3 (racionais exatos, $n \leq 5$) + M4
(sweep numérico) — não em M2.

## M3 — Economia racional exata, $n \in \{2,3,4,5\}$ (PASS)

**Método:** entradas racionais aleatórias
($\eta = 2/5$, $\varepsilon = 1/10$, $r_V = 3/20$, $r_H = 1/5$, $w = 1$,
$L_H = 7/4$); preços = solução exata do ponto fixo acoplado F1-F2 (inversão
racional); $q_V$ de F6; resíduos D1-D7 e **fórmulas de resíduo em $\eta$**
checados com `sp.cancel` a zero exato. Inclui fingerprints de convenção
errada:
- **wrong_F1** (fator $(1+r_V)$ extra no RHS): D1 resíduo
  $r_V (\eta \tilde l_V + \varepsilon p_H \tilde A_{HV}) R \neq 0$; D2
  resíduo $(1+r_H)(p_V - \varepsilon p_H \tilde A_{HV} R) A_{VH} \neq 0$ —
  ambos exatos como fórmula.
- **wrong_qH** ($q_H = (I-\tilde B)^{-1} b_H$ sem $L_H$): D3 resíduo
  $(1-L_H) b_H \neq 0$ (aqui $1-7/4 = -3/4$); **D6 sobrevive** — a
  identidade D6 usa só F1+F6 (não F5), e o resíduo em $\eta$ é mantido na
  forma fechada, então a identidade vale para **qualquer** $q_H$, exato.

**Resultado: 252/252 checks OK** (18 economias $\times$ 14 checks), 0 FAIL.

## M4 — Sweep numérico (PASS)

**Método:** sampler canônico WA Convention-B; $n \in \{2,3,4\}$, 60 economias;
$\varepsilon \in \{0.001, 0.05, 0.1, 0.15, 0.2, 0.5, 0.9\} \times$
$\eta \in \{0, 0.1, 0.5, 1.0\}$; compara o resíduo **computado** (definições)
com a predição **analítica** (fórmulas fechadas D2/D5/D6 em $\eta$ etc.).
Gate: $|comp - an| \leq 10^{-9} \max(an, 10^{-9})$ e $\leq 10^{-10}$ absoluto.

**Resultado: 300/300 economias sem mismatch**; `worst_mismatch = 0.0`.
Resíduos computados piores por identidade: D1 $2.2 \times 10^{-14}$,
D2 $0.68$, D5 $1.06$, D6 $0.95$, D3/D4/D7 $\leq 3.3 \times 10^{-16}$. Os
valores $O(1)$ de D2/D5/D6 ocorrem em $\eta > 0$ (o resíduo em $\eta$ é
$O(1)$ por design) e **coincidem com a fórmula fechada a $10^{-10}$** — é a
validação numérica do termo de erro, não uma falha. Em $\eta = 0$ os resíduos
ficam em $\leq 10^{-14}$ (dicionário exato na banda).

**Canto $\varepsilon = 0$ (informacional):** registra a primeira economia
solúvel por $(n, \eta)$. Comportamento consistente com o canto exato de
`r5-03` C2: em $\eta = 0$ o bloco V é homogêneo e $p_V$ é o autovetor de
Perron (D1 placeholder $= \max|p_V| = 0.66$), D2 $= (1+r_H) p_V A_{VH}$
($0.37$), D5 $= D6 = p_V A_{VH} q_H$ ($0.62$); em $\eta = 0.5$ o resíduo D2/D5
combinado (termo $\eta$ + canto) bate com a predição a $10^{-16}$. As
predições de canto **exatas** (formas fechadas com erro $\leq 10^{-15}$) estão
em `r5-03` C2; `r5_common.dictionary_residuals` não exporta essas formas no
canto (retorna 0.0) — por isso o bloco aqui é informacional.

## Termos de erro (TERMO-DE-ERRO)

| Identidade | Regime | Termo de erro |
|---|---|---|
| D3, D4, D7 | todo $\eta, \varepsilon$ | **nenhum** (exato) |
| D1, D2, D5, D6 | $\eta = 0$, $\varepsilon > 0$ | **nenhum** ($\varepsilon$ ressumado em $R_V$) |
| D1 | $\eta > 0$ | $\eta \tilde l_V R_V$ (exato, linear em $\eta$; sem $\eta^2$) |
| D2 | $\eta > 0$ | $(1+r_H) \eta \tilde l_V R_V A_{VH}$ |
| D5 | $\eta > 0$ | $\eta \tilde l_V R_V A_{VH} q_H$ |
| D6 | $\eta > 0$ | $\eta \tilde l_V (R_V - W_V) A_{VH} q_H$ |
| D1-D7 | $\varepsilon = 0$ | canto degenerado: fórmulas de canto exatas (r5-03 C2), sem termos de ordem superior |
| wrong_F1 | fingerprint | D1: $r_V(\eta \tilde l_V + \varepsilon p_H \tilde A_{HV}) R$; D2: $(1+r_H)(p_V - \varepsilon p_H \tilde A_{HV} R) A_{VH}$ |
| wrong_qH | fingerprint | D3: $(1-L_H) b_H$; D6: sobrevive (F1+F6 apenas) |

Nota de 2ª ordem em $\eta$ (não é termo de erro do dicionário): $r_V$
equilíbrio desloca com $\eta$ dentro de $R_V$; a fórmula acima é exata no
ponto de equilíbrio, e a expansão de Taylor em torno de $\eta = 0$ do
resíduo tem $O(\eta^2)$ via $r_V'(0)$.

## Convenção e escopo

Canônico F0; M1/M3 simbólicos com $n \leq 5$; M4 numérico com $n \leq 4$;
baskets linear e operacional via sampler; $\eta > 0$ testado fora da banda
(termo de erro explícito); canto $\varepsilon = 0$ verificado (r5-03 C2).
Fora do escopo: $\pi_V > 0$ (progresso técnico no setor V) — requer estender
F1 (registrado em `r5-05-scope-map.md`).

## Veredito

**PASS.** O dicionário efetivo do round 4 é exato em $\eta = 0$ (sem termos de
ordem superior em $\varepsilon$) e, em $\eta > 0$, os resíduos são
exatamente lineares em $\eta$ com fórmulas fechadas — as únicas "quebras"
são (i) as convenções erradas, que produzem resíduos com fórmulas fechadas
disjuntas (D1/D2/D5/D6 para wrong_F1, D3 para wrong_qH), e (ii) o canto
$\varepsilon = 0$, degenerado com predições de canto exatas. A acusação de
truncamento de 1ª ordem não procede: não há truncamento nenhum.
