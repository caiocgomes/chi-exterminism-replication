# r5-05 — Mapa de escopo do round 4: o que foi testado, o que ficou de fora e onde

**Frente:** atk-simbolico (round 5)
**Fonte da declaração de escopo:** plano round-4 (F0-F6) + missão desta frente
**Convenção de referência:** F0 canônico — F1 sem fator extra no RHS, F2
wage-advanced ($w=1$ no solver canônico), F4 $p_V \cdot e = 1$, F5 Convention B
com $L_H$ exógeno, F6 $q_V = (I-A_{VV})^{-1} A_{VH} q_H$,
$\Sigma_V = p_V A_{VH} q_H - \eta \tilde l_V q_V - \varepsilon p_H \tilde A_{HV} q_V$,
$\Sigma_H = \dfrac{r_H}{1+r_H} p_H q_H$.

---

## 1. Escopo declarado do round 4

| Item | Declarado | Verificado em | Resultado |
|---|---|---|---|
| Banda $\varepsilon \in [0.1, 0.2]$ | sim | r5-01 M1 (simbólico), r5-03 A2/D (censo), r5-04 Test A | **PASS** — dicionário exato a $\leq 1.4 \times 10^{-15}$ |
| $\eta = 0$ no dicionário da banda | sim | r5-01, r5-03 C2, r5-02 C1C2 | **PASS** — em $\eta>0$ há termo de erro explícito de 1ª ordem (ver r5-02) |
| F2 wage-advanced canônico | sim | r5-01, r5-04 A3 (resíduos D1-D7 $\approx 0$), r5-03 A3 | **PASS** |
| Convention B, $L_H$ exógeno | sim | r5-01, r5-04 A4 (fingerprint do F5 errado em D3) | **PASS** |
| Censo $n \in \{2,3\}$ | sim | r5-01 M1 ($n_H \times n_V \in \{2,3,4,5\}^2$ simbólico), r5-03 A2 (n=2 numérico), r5-04 Test B ($n \in \{2,3\}$) | **PASS** |
| $n_V = 1$ fechado (Lemma A) | sim | suite `symbolic-validation` (`epsilon0_closure.py`), r5-04 | **PASS** (fechamento $\epsilon=0$) |
| Baskets linear e operacional | sim | r5-01, r5-03 (linear), r5-04 (linear) | **PASS** no linear; operacional coberto pela suite de validação simbólica |
| $\pi_V$ (progresso técnico no setor V) | **não** no escopo | — | testado fora do escopo? não — requer extensão do F1 (ver §3) |

## 2. Fora do escopo, testado mesmo assim (barato ou informativo)

| Regime | Onde | Achado |
|---|---|---|
| $\epsilon = 0$ exato (canto) | r5-03 C2 | Resíduos de canto previstos **exatamente**: D2 $= (1+r_H)\,p_V A_{VH}$, D5 $= p_V A_{VH} q_H$, D6 $= p_V A_{VH} q_H - \eta \tilde l_V q_V$ (erro $\leq 10^{-15}$); singularidade de $R_V$ é removível |
| $\epsilon \to 0^+$ singular | r5-03 C | Resíduos normalizados (mismatch $\times \epsilon$) $\leq 10^{-9}$ até $\epsilon = 10^{-8}$; $\eta=0$: $r_V \to r_{V,min}$ com erro $< 10^{-6}$ |
| $\eta > 0$ (fora da banda) | r5-02 C1C2 | Resíduo exato de 1ª ordem: $-\dfrac{\eta \tilde l_V + \varepsilon p_H \tilde A_{HV}}{1+r_V} W_V$ — **não** há termo de ordem superior |
| $\rho(A_{VV}) \to 1$ (Canal B) | r5-02 (censo), r5-03 D | Amplificação do operador cunha $W_{op}$ diverge como $(1-\rho_{VV})^{-1}$ (ratio medido 2.74 vs predito 2.67); **mas** a viabilidade colapsa antes (0/120 em $\rho_{VV} \geq 0.9$ com $\epsilon \geq 0.1$) e a cunha observada em equilíbrio fica limitada — seleção de equilíbrio força $r_V \to 0$ |
| $A_{HH}$ nilpotente (grau $n$) | r5-03 A1-A3 | Resolventes são polinômios exatos de grau $n-1$; identidades do fechamento $\epsilon=0$ exatas ($\leq 10^{-14}$); $\lambda_H < 0$ com flip garantido em 600/600 |
| $\rho(A_{HH}) \in \{0.90, 0.99\}$ | r5-03 A2 | Equilíbrio canônico **inexistente** para cestas típicas (raiz do numerário em $r_H < 0$); não é falha do dicionário — é infeasibilidade real |
| $n = 5$ simbólico | r5-01 M1 | Bloco a bloco, todos os $n_H \times n_V \in \{2,\ldots,5\}^2$: identidades D1-D7 exatas |
| Convenções erradas (diagnóstico) | r5-04 A4 | F1 errado $\to$ falha D1/D2/D5/D6; F5 errado $\to$ falha D3 apenas; assinaturas disjuntas |

## 3. Fora de escopo e NÃO testado (registro honesto)

- **$\pi_V > 0$:** o setor $V$ com progresso técnico exógeno não entra nas
  convenções round-4; testar exigiria estender F1 com um termo
  $\pi_V \cdot(\dots)$ e rederivar o dicionário — não feito (custo alto, fora
  da missão).
- **$n > 3$ numérico no censo da banda:** o sampler resolve $n \in \{2,3\}$
  (escolha do round 4; $n=5$ simbólico M1 cobre a álgebra, $n=20$ travou por
  encoder na Frente D — memória `dimensional_scaling_n5_n20.md`).
- **Cesta operacional no censo high-rho:** os census A2/D usam basket linear;
  o operacional é coberto apenas na suite de validação simbólica.
- **Equilíbrio em $\rho(A_{HH}) \geq 0.9$:** infeasibilidade estrutural (não é
  um não-resultado de busca — a condição $f(0) > 0$ é necessária e
  suficiente; ver r5-03 A2).

## 4. Convenção e veredito

**Veredito do mapa:** todo o escopo declarado do round 4 foi verificado
(EXATO ou dentro do gate $10^{-9}$), e as extensões baratas ($\eta>0$, canto
$\epsilon=0$, limite singular, Canal B, nilpotente, convenções erradas)
foram testadas com termos de erro fechados ou censos de viabilidade. A única
fronteira viva é o Canal B: a divergência do operador é real e cresce como
$(1-\rho_{VV})^{-1}$, mas nunca se observa em equilíbrio porque a viabilidade
morre primeiro — exatamente a estrutura documentada no round 2
(`G_conjecture_round2.md`) e re-derivada aqui em termos do dicionário.
