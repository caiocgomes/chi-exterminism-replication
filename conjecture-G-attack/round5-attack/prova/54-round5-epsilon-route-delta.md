# Memo 54 — Discriminador do Adendo 14A: $\delta(\varepsilon)$ na rota $\varepsilon$ dos FP

Data: 2026-08-16. Autor: atk-prova. Script: `54-round5-epsilon-route-delta.py`; dados: `54-round5-epsilon-route-delta.jsonl`.

## Pergunta

O coord aceitou a observação estrutural (assimetria l_H vs ε) como explicação mecânica, com um discriminador pendente: na rota ε, a explicação prediz $\delta$ **NÃO tendendo a 0** — se $\delta \rightarrow 0$, o regime de exatidão da forma de fronteira ($\delta < 0.01$, exato nas duas direções) valeria e cruzamentos apareceriam; mas o teste do coord deu 0/8. Pedido: os 8 valores $\delta(\text{base}) \rightarrow \delta(\varepsilon_{\max})$.

## Método

A seleção exata dos 8 do coord não foi registrada no ledger (só o idx 177 aparece nomeado, "margens estáveis ou crescentes; 0.61 → 5.30"). Testei os **47 FP inteiros** (superset de qualquer seleção de 8) com a rota $\varepsilon(s) = s \cdot \varepsilon_0$, $s \in \{1, 1.25, 1.5, 2, 2.5, 3\}$, re-solve canônico em cada passo (mesmo pipeline do censo: `s30.solve_canonical`, perron de $\hat B$, $\delta = 1 - (1+r_H)\rho(\hat B)$).

**Âncora de validação da parametrização**: idx 177 ($\varepsilon_0 = 0.135$, margem base 0.6106) — trajetória 0.61 → 0.96 (s=1.25) → 1.52 (s=1.5) → 3.30 (s=2) → **5.37 (s=2.5)** → 6.89 (s=3). O 5.30 do coord cai entre s=2.5 e s=3: a rota $\varepsilon(s) = s\varepsilon_0$ com $s \approx 2.5$ reproduz o teste dele. A definição da rota confere.

## Resultado (47 FP × 6 passos = 282 pontos)

| Métrica | Valor |
|---|---|
| $\delta$ mínimo sobre todas as rotas | **0.0144** (idx 12, no próprio base — a rota nunca melhora) |
| Passos com $\delta < 0.01$ (regime de exatidão) | **0** de 282 |
| Cruzamentos (margem $< 0$ em algum passo) | **0/47** |
| Margens $> 0$ em todos os passos | 47/47 |
| Ratio $< 1$ em algum passo | 31/47 |
| Mortes de rota (solve None em $\varepsilon$ alto) | 10/47 (janela de viabilidade fecha antes de qualquer aproximação de fronteira) |

**Os 3 FP mais perigosos (menores $\delta_0$, quase no regime de exatidão)**: idx 12 ($\delta_0 = 0.0144$, flat 0.014 → 0.017), idx 327 (0.0145, flat), idx 155 (0.0168 → 0.0177, morre em s=1.5). Nenhum se aproxima de $\delta \rightarrow 0$; dois morrem por janela de viabilidade antes de qualquer coisa.

**Comportamento típico**: $\delta$ estável ou levemente crescente; margem estável ou crescente; ratio **cai** (idx 177: 3.49 → 0.29; idx 152: 11.0 → 0.61) — $T \propto \varepsilon \cdot \hat m \cdot (gS_b)$ cresce com $\varepsilon$ e a razão $\Delta_{\text{amp}}/T$ deixa de ser teste estacionário, como o coord apontou. Em 31/47 o FP até se torna consistente (margem $\geq 0 \wedge$ ratio $\leq 1$) ao longo da rota — a rota ε **afasta** da violação nos dois sinais.

## Veredito do discriminador

**CONFIRMADO**: na rota ε, $\delta$ não tende a 0 — piso empírico 0.0144 sobre 282 pontos, nenhum passo no regime de exatidão, 0/47 cruzamentos (o teste do coord 0/8 é estendido a 0/47). A assimetria l_H vs ε deixa de ser "interpretação consistente" e passa a fato estabelecido no censo: a rota l_H atinge $\delta \rightarrow 0$ ($D_2 \sim \delta^{-1}$, 44/47 cruzam — Adendo 13); a rota ε não atinge o regime de exatidão (0/47, $\delta \geq 0.0144$). **A forma de fronteira é o limite $\delta \rightarrow 0$ ao longo de rotas de escala de trabalho; não é o limite ao longo de perturbações $\varepsilon$** — agora com o discriminador em ambos os lados.

## Redação segura para o paper (fix list)

"A forma de fronteira é o limite $\delta \rightarrow 0$ ao longo de rotas de escala de trabalho ($l_H$: 44/47 cruzamentos em $s = 0.01$, $D_2 \sim \delta^{-1}$); ao longo de perturbações $\varepsilon$ o acoplamento $W = \hat B - \tilde B$ se move junto e $\delta$ não atinge o regime de exatidão (piso 0.0144 sobre os 47 FP do censo, 0 cruzamentos) — a avaliação finita da forma é fora-de-regime (0/8 no teste original, 0/47 no censo completo)."

## Caveats

- O alcance da rota é o solvável: 10/47 morrem antes de s=3 (janela de viabilidade). A afirmação "$\delta$ não tende a 0" é demonstrada sobre o intervalo solvável; as mortes são consistentes (a economia sai da região viável antes de qualquer aproximação de fronteira), mas não excluem comportamento em $\varepsilon$ além da janela.
- Se a seleção de 8 do coord for diferente de qualquer subconjunto dos 47 — impossível: os 47 são o universo de FP do censo; qualquer 8 deles está coberto.
