# r5-03 — Degenerescências: $A_{HH}$ nilpotente, $\rho(A_{HH}) \to 0.99$, $\varepsilon \to 0$ singular, Canal B com $\rho(A_{VV})$ alto

**Frente:** atk-simbolico (round 5)
**Script:** `r5-03-degeneracies.py`
**Resultado:** **GATE PASS** (`GATE_PASS: true`, runtime 20 s)
**Convenção:** canônica round-4 (F0); $\eta = 0$ na banda $\varepsilon \in [0.1, 0.2]$;
fechamento corrigido de `eps0-lambdaH-proof.md` para o regime $\epsilon=0$.

---

## A1 — Resolventes simbólicos com $A_{HH}$ nilpotente (PASS)

**Claim:** $A_{HH}$ superdiagonal $n \times n$ é nilpotente de **grau $n$**
(não 2), e os resolventes $M = (I - A_{HH})^{-1}$, $S = (I - (1+r)A_{HH})^{-1}$
são polinômios exatos de grau $n-1$:
$$ M = I + A + A^2 + \cdots + A^{n-1}, \qquad S = I + (1+r)A + (1+r)^2 A^2 + \cdots + (1+r)^{n-1} A^{n-1}. $$

**Método (sympy, coeficientes literais):** para $n \in \{2,3,4\}$, $A$ com
entradas literais $a_i$ na superdiagonal: verifica-se $A^n = 0$,
$M - P = 0$, $S - Q = 0$, $(I-A)P - I = 0$, $(I-(1+r)A)Q - I = 0$, onde
$P, Q$ são construídos por loops explícitos (a soma `sum()` de matrizes
sympy começa do int 0 e quebra — loops necessários).

**Resultado:** 18/18 checks OK (diferenças simbolicamente nulas). O caso do
artefato $+2.67$ ($n=2$, $A^2 = 0$) é um caso particular; para $n \geq 3$ os
resolventes ganham termos de grau superior — qualquer simplificação que
truncasse em grau 2 estaria errada.

## A2 — Censo de degenerescência $\rho(A_{HH})$ (PASS parcial + achado)

**Claim:** o dicionário permanece exato e o Lemma-A D2 > 0 com
$\rho(A_{HH}) \in \{10^{-4}, 0.90, 0.99\}$.

| célula | viáveis | resíduo pior | D2 (Lemma A) min | observação |
|---|---|---|---|---|
| nilpotente ($\rho \approx 10^{-4}$) | 99/120 | $2.2 \times 10^{-15}$ | **+0.256** | dicionário exato, D2 > 0 |
| $\rho = 0.90$ | 0/120 | — | — | **infeasibilidade estrutural** |
| $\rho = 0.99$ | 0/120 | — | — | idem |
| $\rho = 0.99$, acoplamento $\times 0.01$ | 100/120 | $4.6 \times 10^{-14}$ | **+46.3** | dicionário exato, D2 > 0 |

**Achado (mecanismo da infeasibilidade):** a cesta linear do solver é
$b_H = b_{\min} + \pi_H \alpha_H \eta_{\mathrm{compose}}$; o termo
$\eta_{\mathrm{compose}}$ é $O(1)$ e **não** é reduzido quando se escala
apenas $b_{\min}$. Com $\rho(A_{HH}) = 0.99$, $M_H \sim (1-\rho)^{-1} \approx 100$
amplifica $l_H M_H b_H \gg 1$, e a raiz do numerário $p_H b_H = 1$ cai em
$r_H < 0$ ($f(0) > 0$ — condição necessária e suficiente). Escalando a
**cesta completa** (incluindo $\eta_{\mathrm{compose}}$), o equilíbrio
retorna (99/120 no nilpotente, 100/120 no probe low-coupling) e o dicionário
é exato a $5 \times 10^{-14}$. Com acoplamento **não** escalado, o segundo
canal mata a economia: $p_H \sim (p_V A_{VH} + l_H) M_H$ gigante entra no
numerário do bloco V, $\varepsilon p_H \tilde A_{HV} W_V e > 1$ — raiz do
bloco V em $r_V < 0$. A degenerescência $\rho(A_{HH}) \to 1$ se manifesta
como **não-existência de equilíbrio**, não como falha do dicionário.

## A3 — Fechamento $\epsilon=0$ com $A_{HH}$ nilpotente exato (PASS)

**Claim:** no regime $\epsilon=0$ com $r$ livre, $w$ endógeno e resolventes
polinomiais exatos, valem $C/D = L_H[1 + w/((1+r)D)]$, $\delta\sigma_0 = v - wT$,
$\lambda_H = -(C/D)v/L_H + \delta\sigma_0 = -w[v/((1+r)D) + T] < 0$, e o
resíduo da convenção errada $q = M \cdot b$ é
$v(1 + w/((1+r)D))(1 - 1/L_H)$ (flip $\iff L_H > L^{*}$).

**Resultado (600 amostras, $n \in \{2,3\}$):** id1 $7.1 \times 10^{-15}$,
id2 $8.9 \times 10^{-16}$, cancelamento $1.1 \times 10^{-14}$, fórmula do
resíduo $7.1 \times 10^{-15}$, 67 flips naturais + 600/600 flips
garantidos, $\lambda_{closed}$ máx. $= -0.270 < 0$. **PASS.**

## C — Limite singular $\varepsilon \to 0$ (PASS)

**Claim:** no limite $\varepsilon \to 0^+$ o bloco V torna-se singular
($R_V = (I - (1+r_V)A_{VV})^{-1}$ explode) e a fórmula absoluta do dicionário
diverge como $\sim \varepsilon \cdot (\text{precisão do solver}) \cdot R_V$;
o resíduo **normalizado** (mismatch $\times \varepsilon$) deve convergir.

**Resultado (sweep $\varepsilon \in \{10^{-2}, \ldots, 10^{-8}\} \times \eta \in \{0, 0.5\}$):**
resíduo normalizado pior: $7.4 \times 10^{-17}$ ($\eta=0$) e $3.9 \times 10^{-18}$
($\eta=0.5$) — gate $\leq 10^{-9}$; em $\varepsilon = 10^{-8}$, $\eta=0$:
$r_V \to r_{V,\min}$ com erro $1.3 \times 10^{-7} < 10^{-6}$. **PASS.** A
singularidade é removível no dicionário efetivo: as quantidades que importam
($\hat B$, cunha, $\Sigma_V$) são regulares em $\varepsilon$ apesar de $R_V$
divergir (os fatores $\varepsilon$ cancelam).

## C2 — Canto $\epsilon = 0$ exato (PASS)

**Claim:** em $\epsilon=0$, com $R_V$ singular, as predições de canto valem
**exatamente**:
$$ \text{D2} = (1+r_H)\,p_V A_{VH}, \qquad \text{D5} = p_V A_{VH} q_H, \qquad
\text{D6} = p_V A_{VH} q_H - \eta\, \tilde l_V q_V, \qquad \text{D3} = \text{D7} = 0 . $$

**Resultado:** mismatch pior $8.9 \times 10^{-16}$ ($\eta=0$) e
$1.0 \times 10^{-15}$ ($\eta=0.5$) em 26+41 amostras. **PASS.** (Nota: o
resíduo D1 em $\epsilon=0$ é um placeholder — $R_V$ é exatamente singular e o
valor $\max|p_V|$ é $O(1)$ por construção; o conteúdo real do canto está em
D2/D5/D6, que passam.)

## D — Canal B: $\rho(A_{VV})$ alto com $\varepsilon > 0$ (PASS)

**Claim:** (i) a cunha $W = \hat B - \tilde B = \varepsilon \tilde A_{HV}(R_V - W_V) A_{VH}$
é exata entre viáveis; (ii) a **amplificação do operador** diverge com
$\rho(A_{VV}) \to 1$; (iii) a viabilidade colapsa antes — a divergência nunca
se realiza em equilíbrio; (iv) em $\epsilon=0$ a cunha é exatamente nula.

**Censo (pool compartilhado, 120 economias, só $A_{VV}$ varia):**

| $\rho_{VV}$ | viáveis $\epsilon=0$ | viáveis $\varepsilon=0.1$ | viáveis $\varepsilon=0.2$ | $\rho(\tilde B) \geq 1$ ($\varepsilon=0.2$) |
|---|---|---|---|---|
| 0.60 | 35 | 26 | 12 | 0 |
| 0.65 | 35 | 26 | 10 | 0 |
| 0.70 | 35 | 22 | 8 | 0 |
| 0.75 | 35 | 17 | 2 | 0 |
| 0.85 | 35 | 8 | 0 | 15 |
| 0.90 | 35 | 0 | 0 | 54 |
| 0.99 | 35 | 0 | 0 | 120 |
| 0.999 | 35 | 0 | 0 | 120 |

- **Exatidão entre viáveis** ($\rho_{VV} \leq 0.85$, $\varepsilon \in \{0.1, 0.2\}$):
  131 amostras, resíduos $5.6 \times 10^{-16}$ a $1.3 \times 10^{-15}$. **PASS.**
- **Amplificação do operador** (mesma economia, $r_V = 0.5 \cdot (1/\rho_{VV} - 1)$
  fixo, $\varepsilon = 0.1$): $W_{op}$ cresce com $\rho_{VV}$ em 120/120
  economias; médias 0.056 → 0.089 → 0.149; razão máx. 2.74 vs predição
  líder $(1-0.6)/(1-0.85) = 2.67$ — confirma o crescimento
  $\sim (1-\rho_{VV})^{-1}$. **PASS.**
- **Colapso de viabilidade:** taxa cai 0.217 → 0 em $\varepsilon=0.1$ e
  0.100 → 0 em $\varepsilon=0.2$, com baseline $\epsilon=0$ **plano** em
  35/120 em todos os $\rho_{VV}$ — o colapso é causado pelo acoplamento
  $\varepsilon$, não por $A_{VV}$. **PASS.**
- **Seleção de equilíbrio (achado novo):** a cunha **observada** entre
  sobreviventes **decresce** com $\rho_{VV}$ (slack emparelhado $-0.055$ em
  $\varepsilon=0.1$): entre os viáveis, $r_V \to 0$ e $R_V \to W_V$; a cunha
  fica limitada por $\varepsilon p_H \tilde A_{HV} W_V e \leq 1$ (máx.
  observado 0.171). O Canal B é um mecanismo de **amplificação de
  operador** que se auto-limita pela existência de equilíbrio.
- **Cunha em $\epsilon=0$:** nula em todos os $\rho_{VV}$ (ramo degenerado /
  fator $\varepsilon$ explícito). **PASS.**

## Expressões de resíduo (TERMO-DE-ERRO)

1. Nilpotente: nenhum termo de erro — resolventes são polinômios exatos de
   grau $n-1$ (a "nilpotência de grau 2" é falsa para $n \geq 3$; erro de
   truncamento $= A^2 + \cdots + A^{n-1} \neq 0$).
2. $\varepsilon \to 0$: resíduo absoluto $\sim \varepsilon \cdot
   \mathrm{eps}_{\mathrm{solver}} \cdot \|R_V\|$; resíduo normalizado
   ($\times \varepsilon$) $\to 0$.
3. $\epsilon = 0$: D2 $= (1+r_H) p_V A_{VH}$, D5 $= p_V A_{VH} q_H$,
   D6 $= p_V A_{VH} q_H - \eta \tilde l_V q_V$ — exatos (não há termo de
   ordem superior).
4. Alta $\rho(A_{HH})$: não há resíduo de dicionário — há **não-existência**
   ($f(0) > 0$ no H-block ou $\varepsilon p_H \tilde A_{HV} W_V e > 1$ no
   V-block).

## Convenção e escopo

Canônico F0; $\eta=0$ na banda; cesta linear; $L_H$ exógeno; $n=2$ numérico
(A1/A3 simbólicos até $n=4$). Fora do escopo testado: $\eta=0.5$ (C, C2),
acoplamento reescalado (A2 low-coupling), $\rho_{VV}$ até 0.999 (D).

## Veredito

**PASS.** Nenhuma degenerescência quebra o dicionário: $A_{HH}$ nilpotente é
exato (com o polinômio de grau correto), o limite $\varepsilon \to 0$ é
removível, o canto $\epsilon=0$ tem predições fechadas exatas, e o Canal B é
uma divergência de operador que a viabilidade corta antes de se realizar —
com o novo achado de que a seleção de equilíbrio (não apenas o colapso)
mantém a cunha observada limitada.
