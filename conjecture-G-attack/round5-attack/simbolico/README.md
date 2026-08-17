# atk-simbolico — round 5: verificação simbólica do dicionário efetivo e regimes limite

Frente de verificação simbólica/numerica do round 5 do ataque à Conjectura G /
Q8 operacional. Convenção de referência: F0 canônico (F1 **sem** fator
$(1+r_V)$ no RHS, F2 wage-advanced, F4 $p_V \cdot e = 1$, F5 Convention B com
$L_H$ exógeno, F6, $\Sigma_V = p_H W q_H$).

## Vereditos consolidados

| Verificação | Script | Resultado | Report |
|---|---|---|---|
| Exatidão do dicionário D1-D7 (simbólico bloco a bloco, $n_H \times n_V \in \{2..5\}^2$; racionais exatos $n \le 5$; sweep numérico) | `r5-01-dictionary-exactness.py` | **PASS** (M1, M3, M4; M2 gated — blowup documentado) | `r5-01-dictionary-exactness.md` |
| Cancelamento de Perron $r_V/(1+r_V) p_V W_V = p_V$ em $\epsilon=\eta=0$; resíduo geral $-\dfrac{\eta \tilde l_V + \varepsilon p_H \tilde A_{HV}}{1+r_V} W_V$ | `r5-02-perron-cancellation.py` | **PASS** | `r5-02-perron-cancellation.md` |
| Degenerescências: $A_{HH}$ nilpotente (grau $n$), $\rho(A_{HH}) \to 0.99$, $\varepsilon \to 0$ singular, canto $\epsilon=0$, Canal B com $\rho(A_{VV})$ alto | `r5-03-degeneracies.py` | **PASS** | `r5-03-degeneracies.md` |
| Gate de credibilidade: artefatos $-$2.31 (F1 errado) e $+2.67$ (F5 sem $L_H$) reproduzidos e eliminados no sistema canônico | `r5-04-credibility-gate.py` | **PASS** | `r5-04-credibility-gate.md` |
| Mapa de escopo do round 4 (declarado vs testado vs fora) | — | — | `r5-05-scope-map.md` |

Resultados brutos: `r5-02-perron-cancellation-results.json`,
`r5-03-degeneracies-results.json`, `r5-04-credibility-gate-results.json`,
`r5-01-dictionary-exactness-results.json`.

## Arquivos

- `r5_common.py` — solver canônico WA Convention-B (F1-F6), dicionário
  efetivo (D1-D7), samplers, resolventes nilpotentes. **Nota:** o resíduo
  analítico D1 é 0 em equilíbrio por construção (F1 é imposta pelo solver; o
  termo $\varepsilon$ cancela pela mesma substituição F1 que elimina
  $\varepsilon$ em D2/D5/D6) — não confundir com `$\eta \tilde l_V R_V$`, que é
  o *valor* de $p_V$ em $\varepsilon=0$.
- `adversarial_search_original_b2b6937.py` — solver congelado do git HEAD
  `b2b6937` (usado no gate de credibilidade para reproduzir o $-$2.31).
- Dependência: `outputs/.drafts/symbolic-validation/` (suite histórica;
  `epsilon0_closure.py` — o cross-check numérico do Teorema 1-3 em
  $\epsilon=0$ foi feito pela primeira vez em `r5-04` Test B, com $r$ livre e
  $w$ endógeno, porque o sampler antigo tinha raiz do numerário em $r=0$).

## Achados principais

1. **Dicionário D1-D7 é EXATO** na banda $\varepsilon \in [0.1, 0.2]$,
   $\eta=0$: resíduos $\leq 1.4 \times 10^{-15}$ em todos os regimes viáveis;
   com $\eta>0$ os resíduos têm a forma fechada de 1ª ordem (r5-02), sem
   termos de ordem superior.
2. **Cancelamento de Perron:** exato em $\epsilon=\eta=0$; em $\eta=0$ o
   resíduo é $-\dfrac{\varepsilon}{1+r_V} p_H \tilde A_{HV} W_V$, linear em
   $\varepsilon$ e crescente em $\rho(A_{VV})$ — o germe algébrico do
   Canal B.
3. **Canal B é auto-limitado:** o operador de cunha diverge como
   $(1-\rho_{VV})^{-1}$ (razão medida 2.74 vs 2.67 predita), mas a
   viabilidade colapsa antes ($0/120$ em $\rho_{VV} \geq 0.9$ com
   $\varepsilon \geq 0.1$; baseline $\epsilon=0$ plano em 35/120), e a
   seleção de equilíbrio empurra $r_V \to 0$, mantendo a cunha observada
   $\leq 0.171$.
4. **Artefatos históricos explicados:** $-$2.31 vive num sistema não-canônico
   (F1 com $(1+r_V)$ extra + convenções mistas; equilíbrio viola D1-D7);
   $+2.67$ é F5 sem $L_H$ (resíduo $v(1+w/((1+r)D))(1-1/L_H)$, flip
   $\iff L_H > L^{*}$). Assinaturas diagnósticas disjuntas (D1/D2/D5/D6 vs D3).
5. **Fechamento $\epsilon=0$ (Teoremas 1-3 de `eps0-lambdaH-proof.md`):**
   primeiro cross-check numérico bem-sucedido em 785 economias (erros
   $\leq 1.3 \times 10^{-14}$); $w=1$ é incompatível com $r>0$ sob a
   normalização dupla ($lMb=1$ e $p b = w$ juntas forçam $r_H=0$).
6. **Infeasibilidade estrutural (não falha de dicionário):**
   $\rho(A_{HH}) \geq 0.9$ ou $\rho(A_{VV}) \geq 0.9$ com $\varepsilon>0$
   frequentemente não têm equilíbrio canônico (raiz do numerário em $r<0$);
   o dicionário permanece exato onde o equilíbrio existe (incluindo o probe
   com acoplamento reescalado em $\rho(A_{HH})=0.99$).

## Como re-executar

```bash
.venv/bin/python outputs/.drafts/conjecture-G-attack/round5-attack/simbolico/r5-02-perron-cancellation.py   # ~18 min
.venv/bin/python outputs/.drafts/conjecture-G-attack/round5-attack/simbolico/r5-03-degeneracies.py          # ~20 s
.venv/bin/python outputs/.drafts/conjecture-G-attack/round5-attack/simbolico/r5-04-credibility-gate.py     # ~6 s
R5_M2=1 .venv/bin/python .../r5-01-dictionary-exactness.py  # M2 entrywise: blowup; só com R5_M2=1
```

Todas as suítes usam sementes fixas (reprodutíveis).
