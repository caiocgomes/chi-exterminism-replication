# Round 5, busca front — achados finais

Data: 2026-08-16. Frente adversarial (atk-busca) sobre o sistema canônico WA (Convention B, wage-advanced, cesta linear; F0 de `25-round4-F0-conventions.md`). Objetivo: quebrar Lemma A ($\partial\Sigma_V/\partial\pi_H > 0$), Lemma B ($\partial\Sigma_H/\partial\pi_H < 0$), Q8 ($\partial\chi/\partial\pi_H > 0$) certificados pelo round 4 com 0 violações.

**Resumo executivo:**
1. **Q8 sem cláusulas de K (banda $\varepsilon \in [0.1, 0.2]$) é FALSO** no sistema canônico WA: 4 contraexemplos robustos in-band (cands 7 e 13 seed 101; entry 20 seed 303; entry 21 seed 202), todos com $\partial\chi/\partial\pi_H < 0$.
2. **CORREÇÃO do relato anterior: Lemma B NÃO sobrevive.** 8/22 entradas da bateria têm $\partial\Sigma_H/\partial\pi_H > 0$ (7 com FD confirmando a h=1e-4), e a entrada 21 (seed 202) é uma **falha tripla in-band**: Lemma A, Lemma B e Q8 falham simultaneamente em todo $\varepsilon \in [0.10, 0.20]$, com FD em 3 h e cesta operacional.
3. **Q8 segunda metade ($\partial\chi/\partial\pi_V < 0$ do paper, thm:q8-restated) é INVERTIDA**: $\partial\chi/\partial\pi_V > 0$ em 151/151 casos (mediana +0.21, máx +2.35).
4. Falsificadores históricos (Canal A, C2.0) **não ressurgem** no sistema WA — confirmam narrativa de artefato do round 4.
5. Q8 condicional em K_composite **não é tocada**: todos os contraexemplos falham a cláusula $\chi_0 \geq 0.40$.

---

## 1. Auditoria do solver (`30-r5-busca-solver.py`)

- Auditoria residual independente F1-F6 + dicionário D1-D7: pior residual $1.5 \times 10^{-14}$ (gate $10^{-9}$).
- Forma fechada (L4, `26-round4-F1-identities.py`) vs FD central: concordância a $\sim 3 \times 10^{-8}$.
- Aceitação do sampler: 25.4%.
- Fix de robustez aplicado: `decode_econ` clipava exp em $[-8, 8]$ (z selvagem de CMA-ES gerava inf e crashava `spectral_radius` via `eigvals`); `encode_econ` com `nan_to_num` (primitivas históricas com zeros geravam $-\infty$); `objective`/`find_feasible_seed`/`robustness_battery` com try/except. Smoke: 0 crashes em 2000 z selvagens ($\sim N(0, 16)$).

## 2. Falsificadores históricos re-checados (W0)

| Falsificador | Estado no WA |
|---|---|
| Canal A (A_VH[0,0]=1.5) | ghost-excluído em todo $\varepsilon$ (min_q $\approx 5.5 \times 10^{-4} < 10^{-3}$); chidot bruto $+7 \times 10^{-4}$ |
| Canal B / C2.0 ($\rho(A_{VV})=0.945$) | viável só em $\varepsilon=0.10$; chidot $+0.057$ |

Nenhum ressuscita: o $-2.31$ histórico era artefato de convenção (F1 sem $(1+r_V)$ no RHS), conforme round 4.

## 3. Boundary walks (`32-r5-busca-boundary.py`)

W0 (raw histórico), W1 (ghost → domínio), W2 (r_H → $10^{-6}$ via cesta; $\rho_{VV} \to 0.99$), W3 ($\varepsilon \in \{0.05, 0.10, 0.15, 0.20, 0.25, 0.30\}$ em 22 economias): **0 linhas viáveis com chidot $\leq 0$**. Entrar no domínio pelo ghost de Canal A dá chidot $+1.3 \times 10^{-3}$ crescente. Resultados em `boundary-walks-results.json`.

## 4. ACHADO 1 — $\partial\chi/\partial\pi_V > 0$ (Q8 segunda metade invertida)

Script `33-r5-busca-piV.py`, cesta operacional completa (eq:bH-endogenous com o termo $\pi_V \alpha_V (\Sigma_V/L_H) \eta$; round 4 fixou $\pi_V = 0$). Censo de sinais:

- $\partial\chi/\partial\pi_V$: **0/151 negativos** (mediana $+0.21$, máx $+2.35$ na esquina rand4_n3 $\pi_V=0.95$, $\chi=0.89$). O paper (thm:q8-restated) afirma $< 0$.
- $\partial\chi/\partial\pi_H$ com $\pi_V > 0$: 0/151 negativos — primeira metade sobrevive com $\pi_V > 0$.
- Robustez: h-sweep $\{10^{-3}, 10^{-4}, 10^{-5}\}$ estável; $\alpha_V \in \{0.1, 1, 5\}$ todos positivos; $\varepsilon = 0$ positivo ($+0.51$ em C2.0); $\eta_V \neq \eta_H$ 61/61 positivos; solver $\pi_V=0$ reproduz F0 operacional exatamente (diff 0.0).
- Mecanismo: $d\Sigma_H < 0$ (direção de Lemma B) e $d\Sigma_V > 0$ pequeno $\Rightarrow$ $\chi$ sobe; $\Sigma_H$ cai mais rápido que $\Sigma_V$.

**Probe de $\chi$ alto** (`34-r5-busca-highchi.py`): escalando A_VH até $\times 100$, $\chi$ chega a 0.87; $\partial\chi/\partial\pi_V > 0$ em 15/15 (mediana $+0.72$, máx $+1.88$), com $d\Sigma_V > 0$, $d\Sigma_H < 0$ no topo. Scan aleatório de 30k: 0 economias com $\chi \geq 0.90$ (região do sampler não alcança $\chi$ alto). $\chi \geq 0.95$ provavelmente requer $r_H \to 0$ (caminho W2) — não testado para $\pi_V$; aberto.

## 5. ACHADO 2 — Q8 sem cláusulas FALSO: Lemma A e Lemma B quebram no canto Canal-A × $\pi_H \to 1$ × $\chi$ baixo

Busca CMA-ES (`31-r5-busca-cmaes.py`), decode mais largo que o sampler do round 4 (A_VH até $\exp(2.2)$, $\pi_H \in (0,1)$, $\alpha_H \geq \exp(-6)$, $\varepsilon \in [0.03, 0.30]$). **Orçamento: 36.942 avaliações** (pool A n=2: 7 estratégias × 3024 = 21.168; pool B n=3: 5 estratégias × 2550 = 12.750; poolC: canal_a n=2 seeds 202/303 × 3024 = 6.048), todas as trajetórias salvas em `traj-*.csv`, sumários em `summary-*.json`, bateria de robustez em `violations-battery.jsonl` (22 candidatos, 5 in-band, 4 robustos + 1 triplo).

### Contraexemplos in-band robustos

**Cand 13** (o mais forte): A_VH[0,0]=1.4147 (manifold Canal A), $\pi_H=0.9999$, $\alpha_H=\exp(-6)$, $\chi=0.00426$, $\varepsilon=0.1816$ (in-band).
- $\partial\chi/\partial\pi_H = -1.58 \times 10^{-5}$, **estável em h $\in \{10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}\}$** (FD e forma fechada concordam a 9 dígitos).
- $\partial\Sigma_V/\partial\pi_H = -2.25 \times 10^{-5}$ (Lemma A falha), $\partial\Sigma_H/\partial\pi_H = -1.67 \times 10^{-3}$ (Lemma B vale).
- Filtros canônicos: min_q = $2.7 \times 10^{-3}$ (2.7× acima do gate de ghost), composite $= 0.991 < 1$, resíduos $8.9 \times 10^{-15}$, r_V=3.68, r_H=2.79.
- **ε-walk: negativo para TODO $\varepsilon \geq 0.05$** — ou seja, em toda a banda certificada $[0.1, 0.2]$ (em $\varepsilon=0.10$: $-1.06 \times 10^{-5}$).
- **c-walk (nível da cesta, $\alpha_H$): violação persiste até $\alpha_H \approx 0.2$** (o piso do sampler do round 4); inverte só acima.
- **Cesta operacional (eq:bH-endogenous do paper, com feedback $\Sigma_H/L_H$): a violação SOBREVIVE.** $\partial\chi/\partial\pi_H = -1.52 \times 10^{-5}$ (cand 13) e $-2.97 \times 10^{-6}$ (cand 7), estáveis em h $\{10^{-3}, 10^{-4}, 10^{-5}\}$; o feedback enfraquece mas não inverte o sinal. Com $\pi_V > 0$ (cesta completa): cand 7 permanece negativo em $\pi_V \in \{0, 0.1, 0.5, 0.9\}$ (de $-2.97 \times 10^{-6}$ a $-2.68 \times 10^{-6}$, monotônico); cand 13 negativo em $\pi_V = 0.1$ ($-1.52 \times 10^{-5}$), não-viável acima. Ou seja: a falsificação atinge o thm:q8-restated do paper na formulação integral (primeira metade).

**Cand 7**: A_VH[0,0]=0.7026, $\pi_H=0.9518$, $\chi=0.00207$, $\varepsilon=0.1968$ (in-band).
- $\partial\chi/\partial\pi_H = -3.2 \times 10^{-6}$ estável em h $\{10^{-2}..10^{-6}\}$; $\partial\Sigma_V/\partial\pi_H = -3.8 \times 10^{-6}$; min_q = $5.0 \times 10^{-3}$; resíduos $1.5 \times 10^{-14}$.
- **ε-walk: cruzamento de zero em $\varepsilon \approx 0.11$** (positivo abaixo, negativo em $[0.12, 0.2]$).
- **c-walk: violação confinada a $\alpha_H \lesssim 0.03$** (em $\alpha_H=0.0124$ ainda $-8 \times 10^{-6}$; inverte em $\alpha_H \approx 0.05$).

**Entry 20 (seed 303)**: A_VH[0,0]=0.5281, $\pi_H=0.9955$, $\chi=0.00231$, $\varepsilon=0.155$ (in-band). $\partial\chi/\partial\pi_H = -2.46 \times 10^{-6}$, FD idêntico nos 3 h, $\partial\Sigma_V/\partial\pi_H = -5.6 \times 10^{-6}$ (Lemma A falha), $\partial\Sigma_H/\partial\pi_H = -1.57 \times 10^{-3}$ (Lemma B vale); resíduos $\leq 8 \times 10^{-15}$.

**Entry 21 (seed 202, falha tripla)**: A_VH[0,0]=4.2366, $\pi_H=0.994$ (ponto candidato) / $0.944$ (ponto FD), $\chi=0.0114$, $\varepsilon=0.12$ (in-band). $\partial\chi/\partial\pi_H = -6.02 \times 10^{-5}$, $\partial\Sigma_V/\partial\pi_H = -6.03 \times 10^{-5}$ (Lemma A falha), $\partial\Sigma_H/\partial\pi_H = +5.16 \times 10^{-5}$ (**Lemma B falha**) — FD idêntico nos 3 h, cesta operacional $-5.96 \times 10^{-5}$; **negativo em todo $\varepsilon \in [0.10, 0.20]$**; min_q $= 1.8 \times 10^{-3}$, max_share $= 0.543$, resíduos $1.4 \times 10^{-12}$.

### Estrutura do canto falsificador

Manifold Canal-A (A_VH[0,0] $\in [0.5, 4.24]$, fora do alcance $[0.05, 0.5]$ do sampler round-4) × $\pi_H \to 1$ (fora de $[0.05, 0.9]$) × $\chi$ baixo ($0.001$-$0.05$, abaixo da cláusula $\chi_0 \geq 0.40$ de K) × $\alpha_H$ pequeno (limiar dependente da economia: $\leq 0.03$ no cand 7, $\leq 0.2$ no cand 13). Todos os filtros canônicos passam (min_q 1.8-5× acima do ghost).

**Mecanismo (falha de Lemma A; na seed 202, também de Lemma B):** com a cesta subindo ($\pi_H$ cresce), o custo induzido do setor V ($\varepsilon \cdot p_H \tilde A_{HV} q_V$) cresce mais rápido que o surplus bruto ($p_V A_{VH} q_H$) — exatamente os canais com prefator $\varepsilon$ que o Teorema de Lemma A em $\varepsilon = 0$ zera. Na economia da seed 202 (A_VH[0,0]=4.24), a subida da cesta eleva $\Sigma_H$ em vez de reduzi-lo (o setor H captura o efeito preço via p_H), invertendo Lemma B: $\partial\Sigma_H/\partial\pi_H = +5.16 \times 10^{-5}$. O Teorema $\varepsilon = 0$ (incondicional, cesta linear) não é contradito (a economia nem é viável em $\varepsilon = 0$); a extensão numérica $\varepsilon^* \geq 0.5$ foi certificada só em 30 K-economias — o cruzamento em $\varepsilon \approx 0.02$-$0.11$ vale para economias não-K e delimita o domínio da extensão.

### poolC FECHADO (2026-08-16, fechamento pedido pelo coord)

Campanha poolC (canal_a n=2, seeds 202/303, budget 3024 cada) **encerrada**: 6.048 avaliações, trajetórias em `traj-poolC-*.csv`. **s202: DONE, 1 violação sinalizada** (entry 21, falha tripla in-band, ver abaixo); **s303: DONE, entry 20 in-band** (Lemma A falha, Lemma B vale, $-2.46 \times 10^{-6}$). Proveniência: log `poolC-canalA-s202s303.log` (formato 31-r5-busca-cmaes.py pré-rewrite), rótulos ROBUST_VIOLATION_TRIPLE restritos a essa campanha (semântica: Lemma A ∧ Lemma B ∧ Q8 simultâneos, FD em 3 h).

### Multi-seed / multi-estratégia

- n=2: `canal_a` alcança o canto em **3 seeds independentes (101, 202, 303)**, todos com violações in-band certificadas:
  - seed 101 (cands 7, 13): $\partial\chi/\partial\pi_H < 0$ em $\varepsilon = 0.18$-$0.20$; cand 7 cruza zero em $\varepsilon \approx 0.11$, cand 13 negativo em todo $\varepsilon \geq 0.05$.
  - seed 303 (entry 20): violação in-band em $\varepsilon = 0.155$, $-2.46 \times 10^{-6}$, FD em 3 h batendo com a forma fechada (Lemma A falha, Lemma B vale).
  - seed 202 (entry 21): **falha tripla in-band** — $\partial\Sigma_V/\partial\pi_H = -6.03 \times 10^{-5}$ (Lemma A falha), $\partial\Sigma_H/\partial\pi_H = +5.16 \times 10^{-5}$ (Lemma B falha), $\partial\chi/\partial\pi_H = -6.02 \times 10^{-5}$ (Q8 falha), em $\varepsilon = 0.12$; **negativo em todo $\varepsilon \in [0.10, 0.20]$** com o solver relaxado; FD em h $\in \{10^{-3}, 10^{-4}, 10^{-5}\}$ idêntica à forma fechada; sobrevive à cesta operacional ($-5.96 \times 10^{-5}$). Detalhe: a economia do seed 202 tem A_VH[0,0]=4.24 (bem fora do alcance round-4) e o solver default não converge em alguns $\varepsilon$ (artefato de `max_outer` — o solver relaxado resolve e confirma a violação em todo o espectro).
  - O "fd_unavailable" da entry 19 (seed 202 no ponto candidato) era **artefato de convergência** (max_outer do solver default), não fronteira do domínio: com `tol=1e-10, max_outer=2000` o FD funciona nos 3 h e confirma a violação.
- As demais 6 estratégias n=2 convergem para $\partial\chi \to 0^+$ sem cruzar (best $\sim +3 \times 10^{-7}$).
- n=3 (seed 202): **4 das 5 estratégias encontram o mesmo mecanismo** (random $-1.8 \times 10^{-6}$, concentrated $-9.5 \times 10^{-6}$, nrimpr_AHH $-6.6 \times 10^{-6}$, highrho_VV $-9.7 \times 10^{-5}$) — todas em $\varepsilon \approx 0.03$ (fora da banda, piso do decode), confirmando convergência ao canto de várias direções.

### CORREÇÃO — Lemma B falha

O relato anterior afirmava "Lemma B sobrevive". **Estava errado.** A bateria completa (22 entradas) tem **8 entradas com $\partial\Sigma_H/\partial\pi_H > 0$** (entries 2, 5, 11, 14, 15, 16, 17, 19), 7 delas com FD a h=1e-4 confirmando o sinal positivo (entry 15: $+3.6 \times 10^{-4}$; entry 2: $+8.9 \times 10^{-5}$). A entry 21 (seed 202) mostra a falha de Lemma B **in-band** ($+5.16 \times 10^{-5}$ em $\varepsilon = 0.12$, estável em 3 h). A direção $< 0$ não é robusta fora de K.

### O que sobrevive

- **Q8 condicional em K_composite**: nenhum candidato satisfaz $\chi_0 \geq 0.40$ (cand 13 também falha max_share $\leq 0.85$); K continua fora do alcance desta frente. Evidência positiva dentro de K: scan dirigido (A_VH escalado, receita do probe) achou 200 economias em-K ($\chi \in [0.401, 0.994]$, max_share $\leq 0.85$) com $\partial\chi/\partial\pi_H > 0$ em 200/200 (min $+0.18$, mediana $+1.13$, máx $+6.78$) — a cláusula $\chi_0 \geq 0.40$ de K é exatamente o que separa a região sã da região falsificada.
- **Lemma B fora do canto**: nos candidatos in-band das seeds 101/303 (entries 7, 13, 20) a direção $< 0$ vale ($-4 \times 10^{-4}$ a $-1.7 \times 10^{-3}$) — a falha aparece na seed 202 com A_VH[0,0]=4.24. A direção de Lemma B é frágil fora de K, não universal.
- **Teorema de Lemma A em $\varepsilon = 0$**: intacto (ver acima).
- O limite $\chi \to 0$ é onde o sinal inverte: busca irrestrita converge para $\partial\chi \to 0^+$ sem cruzar; a semeadura no manifold Canal-A cruza.

## 6. Arquivos

- `30-r5-busca-solver.py` — solver auditado + extensão $\pi_V$ + decode/encode + constantes históricas.
- `31-r5-busca-cmaes.py` — busca CMA-ES (objetivo: $\partial\chi/\partial\pi_H$; bateria de robustez in-place).
- `32-r5-busca-boundary.py` + `boundary-walks-results.json` — walks W0-W3.
- `33-r5-busca-piV.py` + `piV-results.json` — censo $\partial\chi/\partial\pi_V$.
- `34-r5-busca-highchi.py` + `highchi-probe-results.json` — probe de $\chi$ alto.
- `35-r5-busca-corner.py` + `corner-analysis-results.json` — ε-walk, c-walk, h-sweep dos candidatos 7/13.
- `traj-*.csv` (14 restarts), `summary-*.json` (14), `violations-battery.jsonl` (22 candidatos, 5 in-band: entries 7, 8, 13, 20, 21).
- `poolA-n2.log`, `poolB-n3.log`, `poolC-canalA-s202s303.log` (seeds 202 e 303 concluídas; seed 202: 1 violação out-of-band; seed 303: 1 violação in-band ROBUST em $\varepsilon=0.155$).

## 7. Pendências

- Interpretação econômica do canto: $\alpha_H \to 0$ = cesta não responde ao surplus; $\pi_H \to 1$ = captura total; A_VH[0,0] grande = dependência de H do setor V — combinação onde o canal de custo do V domina. Verificar se o paper declara domínio excluindo esse canto (não encontrado nas hipóteses de thm:q8-restated lidas até aqui).
- A falha tripla (entry 21, seed 202) precisa de uma rodada de critique independente: a inversão de Lemma B em A_VH[0,0]=4.24 é o achado mais forte da frente (máx magnitude $-6 \times 10^{-5}$, 3× os demais) e a única em que a direção de Lemma B vira — verificar se a semeadura `canal_a` com A_VH=4.24 é compatível com as hipóteses econômicas do paper (V consumindo 4× o próprio input de H não é "economia realista", mas o gate canônico não a exclui).
- Robustez do scanner: a entry 19/21 do seed 202 mostrou que o solver default (`max_outer` curto) reporta NO SOLUTION em alguns $\varepsilon$ onde o solver relaxado resolve — re-auditar a bateria inteira com `tol=1e-10, max_outer=2000` pode reclassificar outros `fd_unavailable` como violações (entry 11, por exemplo).

## 8. poolD (continuação — 2026-08-16)

### T9: margem completa da redução de Lemma B já negativa nas seeds

`f3.lemmaB_objects` (29-round4-F3-lemmaB.py): $m = (\tilde T + \Omega_\eta) + v\Delta/D_2$, com $d\Sigma_H/d\pi_H = -m$. Os roundtrips encode→decode (eta_compose renormalizado — convenção do espaço de busca) dos deep records do atk-amostral:

| seed | margem $m$ | danger $\|v\Delta\|/(D_2(\tilde T+\Omega_\eta))$ | $\dot\chi$ | $\dot\Sigma_H$ | $\chi_0$ | FD |
|---|---|---|---|---|---|---|
| c2deep | **-0.575** | 3.78 | -1.4734e-2 | +1.298e-2 | 0.0605 | idêntico em h∈{1e-3,1e-4,1e-5} |
| c2deep2 | **-0.984** | 6.47 | -2.4841e-2 | +2.094e-2 | 0.1702 | idêntico em 3 h |
| f07 | +0.0772 | 0.251 | -4.88e-6 | -8.61e-4 (Lemma B vale) | 0.0248 | idêntico em 3 h |

- A margem completa (não só o sinal de $\dot\Sigma_H$) é negativa in-band ($\varepsilon=0.1$), com $D_2 > 0$ (domínio da redução preservado) e danger ratio > 1: o termo negativo $v\Delta/D_2$ supera a base positiva $\tilde T + \Omega_\eta$. A redução de Lemma B não resgata a direção — ela própria reporta violação nesses pontos, consistente com o FD direto de $\Sigma_H$.
- F07 mantém margem positiva e $\dot\Sigma_H < 0$: o sinal da margem segue o veredito de Lemma B (atk-amostral: F07 = Lemma A + Q8 apenas). O caso extremo do c2deep2 ($m = -0.984$, danger 6.5) é o candidato mais forte da frente inteira.

### Mudanças no solver (30-r5-busca-solver.py)

- `solve_canonical` agora resolve o fixed point com `tol=1e-10, max_outer=2000` (a lição da entry 19: o default do F0 é curto demais e produz artefatos NO SOLUTION para economias que têm fixed point — o c2deep roundtrip é exatamente esse caso; max_outer=600 resolve). O fixed point é único (sistema Sraffa), a viabilidade é decidida pelo full_audit como antes.
- Novas estratégias de seed: `c2deep`/`c2deep2`/`f07` (encode dos records verificados; n=2), `imprimitive` (T5: A_VV = ciclo P·diag(big), índice k>1, rho seed [0.50, 0.85] — acima de ~0.9 o bracket do bloco-V falha, ou seja, a própria fronteira de divergência de Canal B), `c2flavored` (box C2 do amostral, ajustado p/ viabilidade n=2 e n=3: rho_VV ≤ 0.55, tA_HV ≤ exp(-0.5), A_VH forte).

### Roteiro poolD (16 restarts, budget 6000 cada)

1. n=2: c2deep s101/202, c2deep2 s101/202, f07 s101/202 (profundidade: local vs bolas mais fundas; F07 local vs global)
2. n=2: imprimitive s101/303 (T5)
3. n=2: c2flavored s101/202 (região C2 expandida)
4. n=3: imprimitive s101, c2flavored s101/202 (pergunta n=3 do coord)
5. n=2 obj=margin: c2flavored s13, c2deep2 s13, random s13 (T9: empurrar $m$ para o mínimo)

Perguntas do coord: (1) profundidade — record atual -2.48e-2; (2) alcance de K — todos os violadores falham $\chi_0 \geq 0.40$; (3) F07 local vs global — search semeada em F07; (4) n=3 — rodadas acima.

## 9. Relatório formal — censo de sinal de $\partial\chi/\partial\pi_V$ (pedido do coord)

Re-rodada completa do censo (33-r5-busca-piV.py, --n-econ 60, seed 11; batches n=1 e mixed inline):

| categoria | economias | medições ($\partial\chi/\partial\pi_V$) | negativas |
|---|---|---|---|
| canal_A / canal_B_C20 (falsificadores históricos) | 2 | 3 | 0 |
| random região round-4 (n=2 e n=3, $\pi_V \in \{0, 0.1, 0.5, 0.9, 0.95\}$) | 50 | 178 | 0 |
| mixed ($\eta_V \neq \eta_H$; 8.485 job original + 190 inline anti-alinhado) | 8.675 | 8.675 | 0 |
| n=1 (A_VV 1×1, amostra independente) | 235 | 235 | 0 |
| **total** | | **9.091** | **0** |

- Pior caso (mais próximo de zero, n=2/3): `rand31_n2` em $\pi_V = 0$: $\partial\chi/\partial\pi_V = +9.175 \times 10^{-3}$ (h5 idêntico), $\chi = 0.054$, com $\partial\chi/\partial\pi_H = +0.045$ — ou seja, mesmo em $\chi$ baixo (fora de K) o sinal em $\pi_V$ não inverte. n=1: mínimo $+2.93 \times 10^{-4}$.
- Recordes (máximos): `rand4_n3` em $\pi_V = 0.95$: $+2.35$ ($\chi = 0.89$).
- **Veredito: 0/9.091 negativas — mixed (n=3) mínimo +9.999e-4 (piV=0.1, etaV=[0.8,0.1,0.1], eps=0.112); anti-alinhado (n=2/3) pior +1.739 (mixed_46_n2)** — a cláusula $\partial\chi/\partial\pi_V < 0$ do thm:q8-restated (paper-en-part1.tex) é contradita em todas as categorias medidas.** O achado de inversão $\partial\chi/\partial\pi_V > 0$ (151/151 na rodada anterior, validado pelo coord em $+6.676 \times 10^{-2}$ multi-h no canal_B) permanece.
- **O que resgataria o sinal $< 0$:** apenas um canal que deprima $\Sigma_H$ (ou o termo $\Sigma_V/L_H$ da cesta) fora do sistema de preços F1-F6 — os canais de Parte III ($\tau_V^*$ resposta de oferta de trabalho, $\mu_V$ captura de propriedade das máquinas): com cesta linearmente aditiva em $\Sigma_V$ e preços WA, subir $\pi_V$ sobe $\chi$ em todas as 416 medições; o sinal $< 0$ exige composição de renda (quem possui o V captura o surplus) entrando por fora do aparato de preços.

### Achado de regime (eps fora da banda)

A busca irrestrita em $\varepsilon \in [0.03, 0.30]$ (decode) explora a **índole fora da banda**: em $\varepsilon \to 0.03$-$0.06$, o closed form encontra $\partial\chi/\partial\pi_H \sim -2 \times 10^2$ (viável, FD em h=1e-5 confirma em um ponto: chidot = -204, $\chi = 0.258$, eps=0.057, SdotV = -200, SdotH = +200, maxshare = 0.998). Não é falsificação da banda certificada $[0.1, 0.2]$ — é o regime de $\varepsilon$ baixo onde o canal de custo do V (prefator $\varepsilon$) colapsa e o efeito preço domina com sensibilidade extrema perto da cesta concentrada. **Fix aplicado: o objetivo penaliza fora da banda $[0.10, 0.20]$** (a reivindicação do round 4 é sobre a banda). Os pontos out-of-band continuam registrados nas trajetórias (penalizados), como evidência separada.

## 10. PoolD — K-probe: violações K-ADJACENTES (2026-08-16, resultado decisivo — rótulo corrigido após arbitragem do coord)

**Pergunta do coord (Q2): a violação atinge K = (max_share(b_H) ≤ 0.85) AND (chi_0 ≥ 0.40)?**

**Resposta: SIM, com correção de rótulo pós-arbitragem do coord — as violações são K-ADJACENTES (b)∧(c)∧¬(a), NÃO in-K.** O CMA livre (31) minimiza chidot sem tentar satisfazer K e escorrega para o lobo profundo (ms ~ 0.99, chi < 0.35) — "não achei violador em K" seria artefato de objetivo, não resposta. Criei o probe com gate (40-r5-busca-kprobe.py): `value = chidot` se `max_share ≤ 0.85` (e eps na banda certificada), senão PENALTY. Seed A = ponto f07 s202 já dentro do gate (chi=0.3086, ms=0.7557).

**Resultado: violações na 2ª geração; 10 registros, todos verificados independentemente (decode+solve+FD próprios). Arbitragem do coord (verify-kprobe-K.py): as 8 primeiras reproduzem máquina-idênticas (relerr 0.0), FD 3 h negativos, residuais ≤ 2.6e-12 — mas falham a cláusula (a) do K do paper (viabilidade estendida: grid π_H ∈ {0.10,0.25,0.50,0.75,0.90}, exigência ≥ 4/5 viáveis; elas têm 0/5-2/5) e a composite do censo F2 ((1+r_V)·ρ(A_VV) ∈ [0.939, 0.966] > 0.85). Logo: K-adjacentes (b)∧(c)∧¬(a). O defeito era do gate do probe (só max_share entrava). Q8-em-K INTACTO; fronteira (a) caracterizada. Perfil 3 = ilhas de viabilidade (a) com ms 0.76-0.84, χ0 ∈ [0.40, 0.47], r_V ∈ [6.2, 10.7], eps ∈ [0.111, 0.158].**

| # | chidot (closed) | FD h=1e-5 | chi | max_share | eps | SdotV | SdotH | margin | danger | resid F1-F6 |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | -3.4466e-01 | -3.44660967e-01 | 0.4364 | 0.8433 | 0.1356 | -3.97e-1 | +2.61e-1 | -1.29e-1 | 1.17 | 2.4e-11 |
| 7 | -2.6030e-01 | -2.60297229e-01 | 0.4266 | 0.8301 | 0.1106 | -3.16e-1 | +1.74e-1 | -8.66e-2 | 1.13 | 2.4e-11 |
| 6 | -1.9732e-01 | -1.97324602e-01 | 0.4446 | 0.8041 | 0.1330 | -2.91e-1 | +6.84e-2 | -3.40e-2 | 1.05 | 1.8e-11 |
| 5 | -1.6012e-01 | -1.60119302e-01 | 0.4095 | 0.8023 | 0.1407 | -2.07e-1 | +8.03e-2 | -5.85e-2 | 1.10 | 2.3e-11 |
| 4 | -1.3378e-01 | -1.33784426e-01 | 0.4009 | 0.7551 | 0.1149 | -2.08e-1 | +1.08e-2 | -5.38e-3 | 1.01 | 1.2e-11 |
| 3 | -9.3095e-02 | -9.30952207e-02 | 0.4313 | 0.7874 | 0.1581 | -1.41e-1 | +2.38e-2 | -1.56e-2 | 1.04 | 1.8e-11 |
| 2 | -6.2268e-02 | -6.22682065e-02 | 0.4738 | 0.8035 | 0.1515 | -1.41e-1 | -2.90e-2 | +1.62e-2 | 0.97 | 4.3e-11 |
| 1 | -3.8609e-02 | -3.86090123e-02 | 0.4142 | 0.7816 | 0.1539 | -1.19e-1 | -7.82e-2 | +4.38e-2 | 0.91 | 4.6e-11 |

Todas satisfazem (b)∧(c) (ms ≤ 0.85, chi ≥ 0.40), eps ∈ [0.1106, 0.1581] ⊂ [0.10, 0.20], D2 > 0 (domínio da redução vale), filtros canônicos OK (r > 1e-6, sem ghost). Economias completas em `kprobe-kviol-econ-{1..8}.json`.

**Mecanismo:** flip da Lemma A (SdotV < 0) em TODAS — o canal de custo ε·p_H·Ã_HV·q_V domina. Lemma B marginal no regime em-K: margin < 0 em 6/8 com danger 1.01-1.17 (vs 12-73 no lobo profundo); nas #1-2 a Lemma B ainda segura (margin > 0, SdotH < 0) e a violação é só de Lemma A.

**Achado estrutural (probe B, seed chi=0.4607/ms=0.975):** 0 evals in-gate em 560 — todos penalizados. O lobo profundo (ms ~ 0.99) é SEPARADO do regime em-K por uma parede em max_share; a violação em-K vive no lobo f07. Logo, restringir "concentração extrema de cesta" não resgata Q8 — o regime que quebra K tem concentração moderada (0.755-0.843).

**Pontos de atenção para o veredito (cláusulas de resgate possíveis, NÃO parte do claim):**
- r_V alto (6.2-10.7) em todas as violações em-K — se a certificação do round 4 tiver cota implícita de r_V, é cláusula de resgate; o claim como escrito (banda + K + r > 1e-6) está violado.
- min_q ~ 0.0012 (concentração extrema de quantidades no setor V: q_V ≈ [0.002, 1.6-2.2]) — também candidata a cláusula de resgate, mas ausente de K.

**Lobo profundo (fora de K) durante o batch 1:** c2deep2 s101 chegou a chidot = -43.5 (eps=0.153, bateria ROBUST; verificação independente pendente do fim do batch), -20.9/-19.6/-15.1/-9.7 verificados por mim (FD bate closed em 8 dígitos; residuais ~1e-11; todos ms ≥ 0.987, fora de K).

## 11. T5 (imprimitive) — resultado NEGATIVO no batch 1

imprimitive n=2 s101/s303: 6048 evals cada, best chidot +7.4e-8 / +3.2e-7, 0 violações. A estrutura imprimitiva (ciclo permutação, diag -8, rho_VV 0.50-0.85) NÃO falsifica sozinha no range viável — rho→1 coincide com não-viabilidade do V-block (bracket falha, Canal B). T5 encerrado: imprimitividade isolada não produz violação.

## 12. Profundidade do regime em-gate (ms ≤ 0.85) — verificado

O probe A terminou 6048 evals: 10 violações em-K (todas verificadas por mim, FD 3 h + residuais ~1e-11), e o recorde em-gate mais profundo verificado: **chidot = -4.70 (chi=0.0538, ms=0.8344, eps=0.1152, r_V=46.0)** — FD h=1e-5 bate closed em 7 dígitos (-4.69646985 vs -4.69647523), residuais 2.5e-12. O regime ms ≤ 0.85 tem dois sub-bacias: a bacia K (chi ≥ 0.40, chidot até -3.45e-1) e uma bacia de chi baixo (chidot até -4.70). Nenhuma das duas é mínima local rasa.

## 13. Censo π_V completo — 9.091 medições, 0 negativas

Mixed (η_V ≠ η_H): job original 8.485 medições (0 neg, min +9.999e-4) + inline anti-alinhado 190 (0 neg, pior +1.739). Total: canal 3 + random 178 + mixed 8.675 + n=1 235 = **9.091, 0 negativas** — cláusula ∂χ/∂π_V < 0 contradita em toda categoria, inclusive no caveat de composição mista do paper.

## 14. Resposta à pergunta F2b do round 4 — por que 30k amostras não acharam

A certificação F2b (27-round4-F2-census.md): 30k amostras nos corners (max_share até 0.9989, χ0 até 0.006, ρ(A_VV) até 0.99), 2.535 viáveis, **zero violações** — e a hipótese de trabalho F3/F4 de que Q8 vale sem K. Contradição com o round 5 não é artefato de convenção (desta vez): os violadores verificados têm residuais F1-F6 ~1e-11 no solver de referência (25-round4-F0-dictionary.py, solve_wa_convB, só com convergência relaxada tol=1e-10/max_outer=2000), FD bate closed em 8 dígitos. A diferença é o SEARCH: o censo F2b amostrou corners aleatoriamente (mesmo com targeting, 8.5% de viabilidade); a CMA-ES acha a bacia estruturada (f07) em 2 gerações. O pocket de violação em-K vive perto do ponto f07/06-amostral (chi 0.31-0.47, ms 0.76-0.84, r_V 6-46), região que o sampler aleatório não resolve.

**O que resgataria o claim do round 4 (cláusulas NOVAS, nenhuma parte do claim original):**
1. Cota de r_V (todas as violações em-K têm r_V ∈ [6.2, 46] — o setor V lucrando 620-4600%);
2. Cota de concentração de quantidades (min_q ~ 0.001: q_V ≈ [0.002, 1.6-2.2] — primeira mercadoria de V quase não produzida);
3. "Realismo" informal (r_V > 1 é economicamente normal; χ ≥ 0.40 era o proxy de realismo de K e está SATISFEITO nas violações — a cláusula de chi de K não resgata).
Banda: todas as violações estão dentro de [0.10, 0.20] — sem resgate pela banda.

## 15. n=1 — censo de $\partial\chi/\partial\pi_H$ (item do relatório formal)

200 economias escalares viáveis (amostra aleatória): **0/200 negativas**, mínimo +2.478056e-02 (chi=0.0466, eps=0.1166, max_share=1.0 — concentração plena não inverte o sinal em n=1), máximo +7.638. Closed form vs FD h=1e-5 concordam em todos (gap máx ~1e-8). A violação exige n ≥ 2 (estrutura cruzada A_VH/Ã_HV), consistente com o mecanismo de canal de custo cruzado.

## 16. Verificação do recorde fora de K −43.5 (entry 144, c2deep2 s101) — pedido do coord (2026-08-16)

O coord pediu checagem explícita de artefato de normalização de $\eta$ antes de registrar. **Resultado: NÃO há artefato; o recorde é genuíno e robusto às duas cestas.**

**Identidade do registro:** entry 144 da bateria, strategy `c2deep2`, seed 101, eps = 0.125544 (in-band), chi = 0.3398 (fora de K por (c) $\chi_0 < 0.40$; max_share ~0.99 por (b)), r_V = 4.81, r_H = 0.0619, A_VH[1,1] = 9.025 (canto Canal-A), pi_H = 3.76e-4, alpha_H = 2.01.

**1. Checagem de normalização de η (suspeita do coord):** o decode (`decode_econ`, solver linha 493-495) faz `eta_compose = eta_raw / eta_raw.sum()` — soma 1 por construção. O `battery.econ` registrado confere com o `decode_econ(z)` campo a campo com **max|diff| = 0.0 em todos os 9 campos** (A_VV, A_HH, A_VH, tilde_A_HV, l_H, b_min, eta_compose, alpha_H, pi_H). Ou seja: o z salvo decodifica EXATAMENTE a economia que foi avaliada — não existe caminho de dessincronização entre o que o CMA minimizou e o que está registrado. η_compose = [0.9105, 0.0895], soma 1.0.

**2. Reprodução máquina-idêntica (cesta linear):** chidot_closed re-solvido = −43.48258548 (bateria: −43.48258548341383, idêntico). Sdot_V = −43.59 < 0 (Lemma A violado), Sdot_H = +42.51 > 0 (Lemma B violado) — falha TRIPLA (Q8 ∧ Lemma A ∧ Lemma B) a magnitude dezenas.

**3. FD multi-h (cesta linear):** h=1e-4: −43.4950; h=1e-5: −43.4827; h=1e-6: −43.4826 — convergência monótona ao valor fechado. O h=1e-3 da bateria (`0.001: None`) falha porque o lado negativo do FD central cruza π_H = 0 (π_H = 3.76e-4 < 1e-3 — fronteira de domínio do decoder, não fronteira econômica): o lado +1e-3 computa (chi = 0.3025) e a forward diff dá −37.3, ainda negativa. FD fino bilateral cobre. Nota de tooling: re-verificar do jsonl usando `decode_econ(z)`, NÃO o `battery.econ` do JSON (arrays viraram listas → `solve_pi_pert` estoura AttributeError `'list' object has no attribute 'shape'` em qualquer passo; o erro que vi primeiro era artefato disso, não do solver).

**4. Cesta operacional do paper:** FD h=1e-4: −30.08; h=1e-5: −30.08 — **a violação sobrevive à cesta operacional** (eq:bH-endogenous com feedback Σ_H/L_H) a magnitude −30. Atenção: o fechado −45.46 que imprimi primeiro para a cesta operacional NÃO é válido — `f2_closed_dots` é a forma fechada da cesta LINEAR (round-4 F1 L4); avaliá-la no fixed point operacional dá um número sem significado de derivada. O valor correto da cesta operacional é o FD −30.08.

**5. Domínio de redução:** D2 = 9305.2 > 0 (vale a redução de Lemma B); margin (T9) = −21.11, danger = 32.1 — margem negativa com folga de 21 unidades.

**Conclusão:** o recorde −43.5 (linear) / −30.1 (operacional) é genuíno, in-band, FD-confirmado em h fino, triplo (Q8 ∧ Lemma A ∧ Lemma B), sem artefato de normalização. É 4 ordens de magnitude mais fundo que os contraexemplos do pool A (−1e-5 a −1e-4) e 4 ordens mais fundo que os recordes F14 (−3.7e-3/−4.15e-3). O status da bateria "fd_unavailable" é conservador (exige 3 h canônicos; o h=1e-3 quebra no bug de π_H pequeno), não uma negação de robustez.

## 17. Fingerprint D1-D7 (pedido atk-prova) + tabela K por ponto (pedido coord) — 2026-08-17

**Fingerprint (dictionary_residuals do F0, 25-round4-F0-dictionary.py)** nos 4 pontos-chave:
- entry 284 (−302.13): D1-D7 ≤ 4.7e-13 (pior D1)
- entry 144 (−43.48): D1-D7 ≤ 8.1e-13 (pior D1)
- entry 22 (margem −0.588): D1-D7 ≤ 5.3e-12 (pior D6)
- entry 277 (−175.15): D1-D7 ≤ 5.4e-14 (pior D6)

D1/D2/D5/D6 limpos → F1 canônico (sem (1+r_V) no RHS); D3 limpo → q_H correto. As violações são do sistema canônico com gates do F0; os discriminadores do atk-prova (wrong_F1 → D1/D2/D5/D6; wrong_qH → D3 sozinho) não acendem.

**Tabela K por ponto (10 K-probe entries; cláusula (a) = viabilidade estendida grid π_H {0.10, 0.25, 0.50, 0.75, 0.90} ≥ 4/5):**
| # | eps | chi | ms | census | (a) | (b) | (c) |
|---|---|---|---|---|---|---|---|
| 1 | 0.1539 | 0.4142 | 0.7816 | 0.9393 | 1/5 | OK | OK |
| 2 | 0.1515 | 0.4738 | 0.8035 | 0.9549 | 1/5 | OK | OK |
| 3 | 0.1581 | 0.4313 | 0.7874 | 0.9544 | 2/5 | OK | OK |
| 4 | 0.1149 | 0.4009 | 0.7551 | 0.9634 | 2/5 | OK | OK |
| 5 | 0.1407 | 0.4095 | 0.8023 | 0.9593 | 1/5 | OK | OK |
| 6 | 0.1330 | 0.4446 | 0.8041 | 0.9598 | 0/5 | OK | OK |
| 7 | 0.1106 | 0.4266 | 0.8301 | 0.9626 | 0/5 | OK | OK |
| 8 | 0.1356 | 0.4364 | 0.8433 | 0.9659 | 0/5 | OK | OK |
| 9 | 0.1456 | 0.4051 | 0.8274 | 0.9495 | 1/5 | OK | OK |
| 10 | 0.1556 | 0.4654 | 0.8237 | 0.9800 | 0/5 | OK | OK |

Todas: (b)∧(c) OK, (a) 0/5-2/5 FALHA, census 0.939-0.980 FALHA → K-adjacentes por (a)+census, confirmando a arbitragem do coord.

**Lobos profundos (batch-1, verificados):**
- entry 284 (c2deep2 s202): −302.13 linear (eps 0.1084, chi 0.2997); (a) 0/5; ms 0.9997; census 0.9403; operacional −47.48; TRIPLO
- entry 144 (c2deep2 s101): −43.48 (eps 0.1255, chi 0.3398); (a) 1/5; ms 0.9948; census 0.9644; operacional −30.08; TRIPLO (o recorde verificado)
- entry 277 (c2deep2 s101): −175.15 (eps 0.1027, chi 0.4548, PASSA (c)); (a) 0/5; ms 0.9973; census 0.8905; operacional NÃO-VIÁVEL; TRIPLO
- entry 288 (f07 s101): −126.10 (eps 0.1066, chi 0.4528, PASSA (c)); (a) 0/5; ms 0.9991; census 0.8970; operacional −66.26; TRIPLO
- entry 22 (T9 hit): margem −0.588; (a) 5/5; ms 0.9658; census 0.8620; chi 0.0558

**Estrutura de resgate de K**: cláusulas diferentes em bacias diferentes — perfil 3 (K-probe) falha (a) mas passa (b)∧(c); lobo profundo falha (b)+census (alguns passam (c)); T9 hit passa (a) 5/5 mas falha (b)∧(c)+census. Nenhuma cláusula isolada basta; as 3 fazem trabalho. O T9 hit tem (a) 5/5 — o mecanismo dele é custo-ε (entry 21), não saturação de Perron (economia do memo 38).

## §18 — Alias do entry 22, cross-verificação atk-amostral (F16) e estado do battery (2026-08-16/17)

### 18.1 Alias entry 22 vs "c2deep ROUNDTRIP" — NÃO é o mesmo ponto

Pergunta do coord: o entry 22 (margem −0.588) seria o ponto certificado como "c2deep ROUNDTRIP" (margem −0.5751, D2 365, ε=0.1)?

Resposta com dados: NÃO. Entry 22 (poolD-c2deep s101, ε=0.103786) recomputado em 4 combinações cesta×ε:
- linear, ε do ponto: margem −0.588096, D2 449.5
- linear, ε=0.1: margem −0.613764, D2 479.9
- operacional, ε do ponto: margem −0.588429, D2 448.0
- operacional, ε=0.1: margem −0.614553, D2 478.4

Nenhuma casa (−0.5751, D2 365). Varredura do battery inteiro (311 entries, c2deep/c2deep2/poolD-*, 4 combinações): nenhum entry casa com os tuplos do roundtrip (−0.5751/365, −0.9840/5098). Os pontos do roundtrip eram verificações transitórias encode→decode do poolD, nunca persistidas; o z deles não foi arquivado (nem trajectories — só logs). Rastreabilidade até o nível de família: ambos da família poolD-c2deep, mesmo lobo, margens vizinhas (−0.588 vs −0.575). Coord anotou como caso adicional, não alias.

### 18.2 Cross-verificação atk-amostral (F16) — convergência completa

Protocolo deles (multi-h + residuais + gates) sobre c2deep2 s101/s202 e f07 s101:
1. Cesta linear CONFIRMADA com duas assinaturas: fechado reproduz a precisão de máquina (s202 −302.132, s101 −175.153, f07 −126.102); FD central converge monotonicamente (relerr 3.0e-6/5.5e-9/1.2e-7); residuais F1-F6 ~1e-14.
2. CLASSIFICAÇÃO: os três são recordes de FRONTEIRA π_H→0 (π_H = 4.76e-7, 3.09e-5, 1.21e-5 — 3-5 ordens abaixo do suporte de sampler). Sweep no s202: −302.1 (4.76e-7) → −291.8 (1e-5) → −213.1 (1e-4) → SEM equilíbrio π_H ≥ 1e-3. Magnitude O(100-300) é efeito de camada-limite, não propriedade interior.
3. Cesta operacional: fechado op deles (−302.6 s202) diverge do FD op (−47.5) até 6× — mecanismo: closed_dots omite termos de cadeia dos pesos da cesta operacional, que explodem na fronteira (b_min,min ~ 3e-4). Minhas medidas op são FD desde o início (nunca usei fechado para op) e batem com o FD deles a 4 dígitos: entry 284 FD op = −47.4965 (= −47.5 deles); entry 288 FD op = −66.2087 (= −66.2); entry 277 FD op None (não viável em op).
4. Sinal e estrutura tripla robustos em todas as avaliações. Falsificador interior robusto permanece o F14 (−3.7e-3, π_H=0.076). Todos fora de K_composite.

### 18.3 Estado do battery em 23:20 (runs em curso)

Battery: 312 entries (era 289 ao fim do poolD). 56 recordes de lobo profundo |chidot|>100 anexados em tempo real pelos runs c2deep s101/s202 em curso — todos fd_unavailable no battery (fronteira π_H→0; os 3 h canônicos falham no lado negativo). Novos mais fundos por run (chidot_closed linear): s101 −155.75 (chi 0.4897, PASSA (c)), s202 −168.77 (chi 0.3844). Residuais D1-D7 limpos (~1e-13) nos novos entries. Verificação completa pendente no fim dos runs.

## §19 — Fechamento do batch-1 + lançamento do batch-2 (2026-08-17)

### 19.1 Tabela final batch-1 (6 runs)

| run | recorde final (chidot linear) | entry | eps | chi | pi_H | (a) | (b) ms | (c) | census | verificação |
|---|---|---|---|---|---|---|---|---|---|---|
| c2deep2 s101 | -175.15 | 277 | 0.1027 | 0.4548 | 3.1e-5 | 0/5 | FAIL 0.9973 | OK | FAIL 0.8905 | budget completo; eu + atk-amostral |
| c2deep2 s202 | -302.13 | 284 | 0.1084 | 0.2997 | 4.8e-7 | 0/5 | FAIL 0.9997 | FAIL | FAIL 0.9403 | budget completo; eu + atk-amostral |
| f07 s101 | -126.10 | 288 | 0.1066 | 0.4528 | 1.2e-5 | 0/5 | FAIL 0.9991 | OK | FAIL 0.8970 | budget completo; eu + atk-amostral |
| f07 s202 | -32.14 | 306 | 0.1574 | 0.2011 | 2.3e-5 | 0/5 | FAIL 0.9995 | FAIL | FAIL 0.8905 | budget completo; eu |
| c2deep s101 | -158.23 | 313 | 0.1077 | 0.4423 | 3.0e-7 | 0/5 | FAIL 0.9995 | OK | FAIL 0.9012 | truncado ~91%; eu |
| c2deep s202 | -187.76 | 314 | 0.1083 | 0.3306 | 7.0e-6 | 1/5 | FAIL 0.9991 | FAIL | FAIL 0.9408 | truncado ~89%; eu |

4 runs terminaram o budget (6048, linhas DONE); os 2 c2deep foram truncados pelo término do launcher (~5531/5380 evals) — recordes completos no battery e verificados. Todos: decode match 0.0; chidot fechado exato; tripla (Sdot_V<0, Sdot_H>0, D2>0); D1-D7 <= 3.2e-13 (canônico); FD converge nos h alcançáveis (313 h=1e-5: -158.2299 vs -158.2283, relerr 1e-5; 310 h=1e-5: -155.7482 vs -155.7477, relerr 3e-6); op FD (h=1e-4) 284: -47.50, 288: -66.21, 310: -65.54, 311: -72.16 — batem com FD op do atk-amostral a 4 dígitos. Todos os 6: FRONTEIRA pi_H -> 0 (camada-limite, classificação F16 aceita e estendida aos entries 306/313/314). K: 6/6 fora por (a)+(b)+census; 3/6 passam (c) isolada; conjunção nunca satisfeita — Q8-em-K intocado.

### 19.2 Batch-2 lançado (task #8)

6 runs via /tmp/batch2-launch.sh: n=3 chidot-mode (imprimitive s101, c2flavored s101/202) + margin-mode n=2 (c2flavored s13, c2deep2 s13, random s13), budget 6000, logs poolD-*/poolD-margin-*. Preview imediato: margin-mode c2deep2 s13 achou 2 violações INTERIORES de Lemma B (pi_H = 0.034/0.067, entries 322/323): chidot_closed -0.09999/-0.09497, FD limpo nos 3 h canônicos (convergência -0.09998554/-0.09998551/-0.09998551), margem -4.29/-4.81, K(a) 5/5 — família do entry 22 mais funda, agora interior e FD-robusta; falham (b) 0.988/0.992, (c) 0.206/0.142, census 0.9485/0.9333.

### 19.3 Lição de rastreabilidade (Adendo 11 do coord) + fechamento do entry 22

LIÇÃO ARQUIVADA: persistir o z de TODO ponto citado no veredito, inclusive roundtrips transitórios (encode→decode não persistidos). Os tuplos do roundtrip T9 (−0.5751/D2 365, −0.9840/D2 5098) foram verificados na arbitragem original mas não são rastreáveis ao z — status final: identificam a família poolD-c2deep, não pontos individuais; entry 22 é o representante canônico persistido. O coord re-verificou o GAP em pontos PERSISTIDOS (verify-gap-persisted.py): 6/6 classificados (memo-38 0.0041 OK; 284 +4.71, 277 +2.64, 288 +1.93, 144 +3.77, 22 +1.96 — todos gap-exceedance; identidade W_M = Delta_amp·v̂·ṽᵀb_min a <= 3.9e-14) — a forma de gap não depende mais dos transitórios.

ENTRY 22 IN-DOMAIN (verificação do coord): (i) (a) 5/5 no grid; (ii) margem negativa e PLANA em pi_H ∈ [0.10, 0.20]: −0.58699/−0.58496/−0.58093/−0.57205 (variação < 3%, D2 453-478, chi ~ 0.055, ms ~ 0.96 invariantes). O ponto próprio do entry 22 tem pi_H = 0.0853 (eps 0.1038, margem −0.588) — a planura in-domain é contígua. Entry 22 junta-se ao F14 como violador de Lemma B persistente in-domain com viabilidade estendida completa — duas classes estruturais, ambas sobrevivem ao domínio declarado (item 12 da fix list reforçado). Classificação K do entry 22: excluído por (b)∧(c)∧census (ms 0.9658, chi 0.0558, census 0.8620); só (a) segura — espelho exato do perfil 3 (onde (a) resgata). Cláusulas vinculantes são perfil-específicas; nenhuma isolada basta.

EXPORT GAP EM MASSA: 50-round5-gap-export-atk-busca.json (277 entries n=2 in-band, margem < 0 ∧ D2 > 0, margens −80.24..−0.000, com z e battery_idx por entry) entregue ao atk-prova (task #9, script 52-round5-battery-gap-classify.py). 20 entries n=3 excluídas (batch-2 em curso); regenero após o batch-2 se necessário.

## §20 Batch-2 FECHADO (verificação final, resposta aos 3 pedidos do coord)

### 20.1 Pedido 1 — entry numbers definitivos r1/r2 (mapa assinatura → entry)

Verificação: `51-r5-busca-final-verify.py` (decode via `np.asarray(z)`, solver canônico WA do coord via `25-round4-F0-dictionary.py`, closed via f2/f3, FD central 3 h, K 4 cláusulas, persistência in-domain).

| Assinatura chidot_closed | Entry (0-based battery) = linha 1-based | margem | eps | chi | pi_H | K |
|---|---|---|---|---|---|---|
| −0.09998551164213372 | **322** = 323 | −4.2880 | 0.1169 | 0.2062 | 0.0340 INTERIOR | (a) 5/5; (b) FALHA 0.9876; (c) FALHA 0.206; census FALHA 0.9485 → 1/4 |
| −0.09497062327649054 | **323** = 324 | −4.8126 | 0.1467 | 0.1419 | 0.0667 INTERIOR | (a) 5/5; (b) FALHA 0.9921; (c) FALHA 0.142; census FALHA 0.9333 → 1/4 |

Protocolo completo nos dois: decode max\|diff\| = 0.0 (10 campos); F0 res 7.1e-14/5.3e-14 (não-degenerado, r_V 1.82/2.45, min_q 0.161/0.110); closed relerr 0.0 (chidot e margem); FD central convergente a 7-8 dígitos nos 3 h; verdict ROBUST_VIOLATION; persistência in-domain π_H ∈ {0.10, 0.12, 0.15, 0.20}: r1 margem −3.961 → −3.530, r2 −4.575 → −3.953 (idêntico ao certificado pelo coord). **NUMERAÇÃO (correção)**: a convenção canônica do round é 0-based (battery_idx do export GAP é 0-based: batt22 = linha 23 1-based = poolD-c2deep s101 = entry 22). Mapa assinatura → entry: r1 = entry **322** (0-based) = linha 323 (1-based); r2 = entry **323** (0-based) = linha 324 (1-based). A assinatura (chidot_closed) é o identificador livre de convenção.

### 20.2 Pedido 2 — recordes margin-mode mais fundos: NÃO são camada-limite

(NOTA DE NUMERAÇÃO: a tabela abaixo usa linha 1-based do jsonl; a convenção canônica do round é 0-based = linha − 1, ex.: 352→0b 351, 337→0b 336, 341→0b 340, 343→0b 342. Ver §20.1.)

Resposta curta: **os 3 recordes citados (−9.99/−12.03/−12.26) têm π_H interior** (0.0399/0.0940/0.0193; entries 337/341/343 1-based = 0b 336/340/342). O `fd_unavailable` NÃO é sinal de fronteira nesta família — mecanismo identificado: o FD central falha por janela de viabilidade estreita em π_H, não por π_H baixo. Diagnóstico (entry 341, π_H = 0.094): h=1e-3 e h=1e-4 falham no lado + (solve None em π_H = 0.095); h=1e-5 falha no lado −. Entry 343 (π_H = 0.0193): h=1e-5 falha no lado −. Em ambos, h=1e-3/1e-4 têm os dois lados computáveis (r_H, chi regulares) — o veredito conservador "ALL 3 h" rebaixa pontos computáveis por um único h falho na borda da janela. Sem suporte para classificação camada-limite; classificação F16 não se aplica.

O run ultrapassou os 3 citados: family margin-mode c2deep2 s13 com 24 entries no momento do relatório (run em curso; contagem definitiva no §20.4), TODAS INTERIORES (π_H ∈ [0.017, 0.094]):

| Entry (1-based) | 0-based | margem | verdict | π_H | chi | eps |
|---|---|---|---|---|---|---|
| 352 | 351 | **−58.12** | ROBUST_VIOLATION | 0.0186 | 0.4131 | 0.1127 |
| 351 | −37.78 | fd_unavailable | 0.0297 | 0.3469 | 0.1024 |
| 349 | −36.76 | fd_unavailable | 0.0170 | 0.2488 | 0.1223 |
| 348 | −28.34 | ROBUST_VIOLATION | 0.0409 | 0.3954 | 0.1449 |
| 347 | −19.23 | fd_unavailable | 0.0397 | 0.2592 | 0.1558 |
| 345 | −16.22 | ROBUST_VIOLATION | 0.0765 | 0.1324 | 0.1629 |
| 344 | −13.13 | fd_unavailable | 0.0920 | 0.2486 | 0.1453 |
| 343 | −12.26 | fd_unavailable | 0.0193 | 0.2188 | 0.1609 |
| 341 | −12.03 | fd_unavailable | 0.0940 | 0.1658 | 0.1405 |
| 337 | −9.99 | fd_unavailable | 0.0399 | 0.2207 | 0.1265 |
| ... | −9.44 .. −0.68 | ROBUST_VIOLATION (12) | 0.025..0.079 | — | — |

Recorde da época, 0b 351 (protocolo completo): F0 res 6.3e-14, r_V 17.19, min_q 0.060, chi 0.4131 — **cláusula (c) PASSA** (chi_0 > 0.40); falham (b) ms 0.9951 e census 0.8827 → 2/4; K(a) 5/5; FD central convergente 3 h (−0.2623434 = −0.2623436 a 7 dígitos); persistência in-domain: margem −53.04 → −46.87 em π_H ∈ [0.10, 0.20]. Cláusula vinculante do recorde = (b) ∧ census (espelho do entry 22 com (c) invertida). **LIÇÃO (correção do coord, Adendo 14C)**: o status (a) 5/5 é PER-ECONOMY e precisa ser rodado no grid para cada recorde citado — eu afirmei rec D (0b 358) como 5/5 sem rodar o grid; verificado depois: rec D = 1/5 (solve None em π_H ≥ 0.25, janela de viabilidade estreita — mesmo artefato do fd_unavailable). Grid (a) verificado por mim nos recordes da cauda: rec A/B/C, 0b 365, 0b 367, 0b 368 = 5/5; rec D = 1/5; 0b 369 = 3/5 (None em π_H ≥ 0.75). Array por ponto do 0b 358 (config tol 1e-10, max_outer 2000, basket linear): π_H 0.10 OK (r_H 7.5e-2, r_V 25.5, chi 0.448), π_H ∈ {0.25, 0.50, 0.75, 0.90} None — 1/5, idêntico à verificação do coord em 4 configs (Adendo 14D; diagnóstico dele: falha de bracketing do solve_H_block = inviabilidade estrutural no grid estendido, mesmo fenômeno da janela de viabilidade). Família "(a) 5/5" = F14-r1/r2 + entry 22 + r1 + r2 + 0b 349 (n3) + 0b 351 + 0b 354 + 0b 357 + **0b 361** + 0b 365 + 0b 367 + 0b 368 — **12 economias, 100% verificada (Adendo 14G)** (rec D e 0b 369 ficam fora, violam mas não com (a) completa). LIÇÃO (coord, 14G): rótulo por linha é instável entre rebuilds; âncora canônica é decode(z)/z_sig. Recordes in-domain verificados: 0b 367 margem base −82.376 → in-domain π_H=0.10 **−78.069** (reproduz o coord); 0b 365 base −79.514 → in-domain −74.621 (NOTA: o valor "−75.87" do ledger do coord para "0b 365" corresponde à margem base do 0b 361 — possível deslize de numeração no ledger, reportado).

**ADENDO 14E (coord, verificação independente; 2026-08-17)**: (1) F14 grid (a) 5/5 nas duas CONFIRMADO via econ JSON com `solve_wa_convB(**econ)` — F14-r1 (π_H 0.0757: r_V 5.2935, r_H 0.6354, chi 0.0613, ms 0.9737, chidot −0.00370846, margem −0.145184) e F14-r2 (π_H 0.0476: r_V 1.0859, r_H 0.2235, chi 0.1709, chidot −0.00415242, margem −0.164977), idênticos ao meu mapa; não-z explicado e confirmado (roundtrip 0.62/0.79 invalida z) — famíla "(a) 5/5" 100% verificada. (2) Cauda certificada pelo coord (protocolo completo: decode 0.0, F0 res ≤ 3.4e-14, relerr 0.0, FD convergente): 0b 368 (margem −84.613, chi 0.4825, (a) 5/5, in-domain −77.86 em π_H=0.10, 2/4 K), 0b 369 (margem −86.997, chi 0.4849, (a) 3/5, in-domain −80.60, 1/4 K), **0b 370 (margem −88.062, chi 0.4195, π_H 0.0224, (a) 1/5 só 0.10 OK, in-domain −81.10 em π_H=0.10 = RECORDE IN-DOMAIN ABSOLUTO)** — 0b 370 eu reportei como recorde corrente com FD parcial (msg 1db76994); a certificação do coord acrescenta o in-domain −81.10 que eu não havia computado. Padrão registrado: profundidade crescente colapsa (a) na cauda (368 5/5 → 369 3/5 → 370 1/5) — consistente com minha família reconciliada (368 dentro, 369/370 fora). Recorde final depende do critério: com (a) completa → 0b 368; sem → 0b 370; ambos preservam K-conditional (todos 1/4-2/4, nenhum passa (b)∧census). §20.4 (no fechamento do run) apresentará os dois candidatos com os dois critérios, sem colapsar status.

### 20.3 Pedido 3 — demais runs do batch-2

| Run | Modo | Resultado |
|---|---|---|
| c2deep2 s13 | margin n=2 | 24 violações (acima), RUN AINDA EM CURSO no momento desta seção |
| c2flavored s13 | margin n=2 | **ZERO violações** (best_margin +2.586e-3, 6048 evals) |
| random s13 | margin n=2 | **ZERO violações** (best_margin +2.584e-3, 6048 evals) |
| c2flavored s202 | chidot n=3 | **13 violações**, todas INTERIORES (π_H ∈ [0.011, 0.80]), todas ROBUST_VIOLATION |
| c2flavored s101 | chidot n=3 | ZERO (best_chidot +3.7e-7) |
| imprimitive s101 | chidot n=3 | ZERO (best_chidot +4.9e-7) |

Família n=3 c2flavored s202 (13 entries; protocolo completo no mais fundo e no mais interior): mais fundo = entry 350 (1-based) = 0b 349 (chidot −7.45e-3, margem −2.947, π_H 0.0698, F0 res 1.1e-14, FD 3 h convergente a 10 dígitos, K(a) 5/5, (b) FALHA por pouco — ms 0.8541 > 0.85 — (c) FALHA 0.020, census FALHA 0.894 → 1/4; persistência in-domain margem −2.88 → −2.67); mais interior = entry 335 (1-based) = 0b 334 (π_H 0.80, ms 0.4923 OK, (c) FALHA 0.002, census FALHA → 2/4). Nenhum n=3 viola com (b) OK — mas 0.8541 fica a 0.5% do limiar de K.

Síntese: a família é c2deep2-specific em n=2 (c2flavored/random s13 não encontram nada: best_margin positivo) e c2flavored-specific em n=3 (imprimitive s101 limpo). Em ambos os casos o canal é o mesmo: cesta concentrada + viabilidade estendida completa (a) 5/5, fora de K por (b) e/ou (c) e/ou census.

### 20.4 Tabela final do round (fechamento do run margin-mode, 2026-08-17)

Run margin-mode c2deep2 s13 FECHADO: evals 6048, viable 4229, viol_flagged 46. Battery FINAL = **374 linhas** (0-based 0..373), append-only, última linha 374 (0b 373) margem **−89.452**. Numeração abaixo: linha (1-based) / 0b (0-based = linha − 1), convenção canônica do round.

Verificação independente do atk-busca (`55-r5-busca-final-table.py`, mesmo protocolo do coord: decode(z) vs battery.econ, F0 tol 1e-10/mo 2000, relerr, FD 3 h, K, in-domain) nos 7 recordes da cauda (linhas 368-374 = 0b 367-373): **decode max|diff| = 0.0, F0 res ≤ 1.3e-13, relerr chidot e margem = 0.0, todos NAO-DEGENERADOS, eps ∈ [0.1003, 0.1018] in-band**. Valores reproduzem a certificação do coord (Adendo 14F) a todas as casas mostradas.

| 0b (linha) | margem base | margem @π_H=0.10 | chidot | π_H | K | (a) | FD | verdict |
|---|---|---|---|---|---|---|---|---|
| 367 (368) | −82.376 | −78.069 | −0.2070 | 4.5e-2 | 2/4 | 5/5 | 1e-3/1e-5 | fd_unavailable |
| 368 (369) | −84.613 | −77.858 | −0.2325 | 1.7e-2 | 2/4 | 5/5 | 1e-3 | fd_unavailable |
| 369 (370) | −86.997 | −80.603 | −0.2177 | 2.1e-2 | 1/4 | 3/5 | **3 h conv** | ROBUST_VIOLATION |
| 370 (371) | −88.062 | **−81.104** | −0.2539 | 2.2e-2 | 1/4 | 1/5 | 1e-4 | fd_unavailable |
| 371 (372) | −88.320 | −76.763 | −0.4077 | 1.4e-2 | 2/4 | 5/5 | 1e-3 | fd_unavailable |
| 372 (373) | −89.055 | −79.872 | −0.2884 | 1.1e-2 | 1/4 | 3/5 | — | fd_unavailable |
| 373 (374) | **−89.452** | −76.564 | −0.4644 | 1.3e-2 | 2/4 | 5/5 | 1e-4/1e-5 | fd_unavailable |

**Tabela final por critério** (alinhada ao Adendo 14F; todos z-ancorados na battery, 28 floats, e reprodutíveis via `decode_econ(z, 2)`):

| Critério | Recorde | Identificação | Detalhe |
|---|---|---|---|
| margem bruta | **−89.452** | 0b 373 (linha 374), c2deep2 s13 | fd_unavailable, π_H 1.27e-2, in-domain −76.56, 2/4 K; FD 1e-4/1e-5 convergem (−0.4644049) |
| FD-confirmável no ponto | **−86.997** | 0b 369 (linha 370), c2deep2 s13 | ROBUST_VIOLATION, FD 3 h convergente (−0.21769295), in-domain −80.60, 1/4 K |
| (a) 5/5 completo | **−84.613** | 0b 368 (linha 369), c2deep2 s13 | (a) 5/5 com grid, in-domain −77.86, 2/4 K |
| in-domain absoluto | **−81.104** | 0b 370 (linha 371), c2deep2 s13 | base −88.062, (a) 1/5 (só π_H 0.10 OK), 1/4 K — RECORDE in-domain MANTIDO |
| chidot in-domain | **−0.3099** | A1 = 0b 203 (linha 204), c2deep s101 | π_H 0.1034, margem −0.981, in-domain chidot −0.3175, (a) 5/5, 1/4 K, FD 3 h conv |
| chidot bruto | **−175.15** | B7 = 0b 277 (linha 278), c2deep2 s101 | π_H 3.1e-5, SEM viabilidade in-domain → artefato de camada-limite, não conta |

NOTA sobre o chidot bruto: o mínimo REAL da battery é **−302.13** (0b 284, linha 285, c2deep2 s202, π_H 4.8e-7, margem −3.84) — mais fundo que o B7 citado pelo coord; também camada-limite sem viabilidade in-domain em nenhum ponto → artefato, excluído. Veredito inalterado nos dois casos.

**Discriminador de famílias (verificado por mim)**: (i) canal Lemma B — 33 entries f07 com Sdot_V < 0 $\wedge$ Sdot_H < 0, margens > 0, D2 ∈ [7, 19], π_H ∈ [6e-4, 1e-2] (χ cai por dominância proporcional de $\dot{\Sigma}_V$); (ii) profundos 0b 367-373 — Sdot_H > 0, D2 ∈ [6.3e3, 1.3e4]; (iii) 7 entries f07 com margem < −30 são TODOS camada-limite (π_H ≤ 2.4e-5), Sdot_H > 0, D2 ~ 10-13 → artefatos; (iv) A1 (in-domain chidot) tem Sdot_H +0.276, D2 473 — intermediário, não é nenhum dos canais. Discriminador sinal-de-Sdot_H + escala-de-D2 do coord confirmado para registros não-camada-limite.

**K-conditional**: 0 EM-K em todos os certificados (22 do coord — 14 família in-domain chidot + 7 cauda margin + TRIPLE — + os 12 anteriores do round). Filtros distintos por subfamília: cauda margin barrada por (b) $\wedge$ census (ms ≥ 0.996, census ≥ 0.872 em todos; (c) passa em todos, χ₀ ∈ [0.40, 0.50]); família in-domain chidot barrada por (c) $\wedge$ census ((c) falha 14/14, χ₀ ≤ 0.28; (b) falha 10/14); TRIPLE (0b 21) 2/4 via econ dict (falha (c) $\wedge$ census). **Veredictos C1-C6 inalterados; K-conditional INTACTO.**

**Ledger slip resolvido**: o valor "−75.87" do ledger do coord para "0b 365" está na linha 362 (0b 361): margem **−75.8727** (fd_unavailable). O 0b 365 (linha 366) = −79.5144, in-domain −74.62. Deslize de 4 posições confirmado com valores exatos; o 0b 367 (linha 368) permanece −82.376 conforme §20.2.

**ADENDO 14G (coord; 2026-08-17)**:

(1) **Correção adjudicada**: "0b 365 (−75.87)" = deslize de 4 posições, confirmado pelo coord via verificação posicional (rec B→354, rec C→357, rec D→358, 0b 367-370 conferem). O verdadeiro 0b 365 = **−79.5144** (chidot −0.2328, π_H 0.0241) foi certificado por ele com protocolo completo: decode 0.0, relerr 0.0, FD 1e-4/1e-5 convergentes, **in-domain −74.62 em π_H=0.10 — idêntico ao meu −74.621**, grid 5/5, chi 0.3729, ms 0.9960, census 0.8763 → 1/4 K, FORA-DE-K. Família "(a) 5/5" corrigida: 12 economias (ver §20.2). LIÇÃO registrada: rótulo por linha é instável entre rebuilds; âncora = decode(z)/z_sig.

(2) **Cobertura completa da cauda — verificação individual dos 46 entries margin** (verificado por mim: 46 margin obj; **20 com margem < −61**, min −89.452; 36 entries de qualquer obj com margem < −61). Destaques do coord, **reproduzidos por mim com protocolo completo** (`55-r5-busca-final-table.py`): **0b 356** (linha 357) — margem **−69.2685 IN-DOMAIN no próprio ponto** (π_H 0.1164, único da cauda com base já em π_H ≥ 0.10), projeção −70.380 em π_H=0.10, chi 0.3866 falha (c) → 1/4 K, FD 1e-3/1e-4 convergentes; **0b 366** (linha 367) — margem −79.764, ROBUST_VIOLATION, FD 3 h convergente, in-domain −76.117, 2/4 K. Todos FORA-DE-K, nenhum passa (b)$\wedge$census.

(3) **Família de divergência de camada-limite — 16 registros certificados pelo coord** (enumeração 0-BASED: 238/247/260/269/275/277(=B7)/281/285/286/287/289/294/298/309/310/313; re-scan minha confirma os intervalos do coord: π_H ≤ 9.81e-5, chidot ∈ [−175.2, −128.0], margens ∈ [−80.2, −61.5]), **todos SEM viabilidade in-domain em nenhum ponto** — artefato da borda π_H → 0 (derivada diverge quando o setor V colapsa). NOTA DE BASE (14I): minha primeira leitura tomou a lista 0-based do coord como 1-based — os intervalos que reportei (π_H ≤ 2.2e-4 etc.) pertenciam a OUTROS entries (0b 237/246/259/268/274/280/284/285/286/288/293/297/308/309/312); com a base correta, os intervalos do coord valem. Ponto substantivo que permanece: 0b 284 (chidot −302.1, margem −3.8) ESCAPA da enumeração do 14G — coberto pela caracterização 14H (família 75: chidots [−302.1, −8.4], margens [−80.24, −0.35]). LIÇÃO (registrada pelo coord): base de numeração declarada em toda citação de linha. População camada-limite total (π_H < 1e-3, convenção do round): **118 entries** (interiores 256 — correção 14I: 118 + 256 = 374, entry 22 sem z tem π_H 0.944 via battery.econ; meu 255 era off-by-1 por pular o entry sem z). Recomendação do coord aceita: excluir todos de contagens de violadores (§20.4 e fix list).

(4) **Status final**: bateria inteira (374 linhas) coberta — **0 EM-K**; 0b 370 (−81.104 em π_H=0.10) mantém o recorde in-domain absoluto; K-conditional INTACTO; C1-C6 inalterados.

**ADENDO 14H (coord; 2026-08-17) — §20.4 aceita, duas correções de registro + achado novo**:

(1) **Tabela da §20.4 reproduz a do coord até os últimos dígitos** (0b 367-373 in-domain: −78.069/−77.858/−80.603/−81.104/−76.763/−79.872/−76.564) — nenhuma divergência.

(2) **Chidot bruto mínimo — CONFIRMADO independentemente pelo coord**: 0b 284 (c2deep2 s202, π_H 4.76e-7), chidot −302.1321182159 (relerr 0.0 vs bateria), D2 4.6, margem −3.835, fd_unavailable, SEM viabilidade in-domain nos 4 pontos. O mínimo verdadeiro da tabela final do round = **0b 284 (−302.13)**; B7 (−175.15) rebaixado a segundo. Erro de origem do coord no 14F (citou B7 sem varrer a bateria inteira) corrigido no 14H.

(3) **ACHADO NOVO — família de divergência π_H < 1e-4 tem 75 registros** (não 16; a conta do 14G era escopo-limitada a margem < −61). Varredura exaustiva in-domain do coord nos 75 (margin_at nos 4 pontos): **61 sem viabilidade em nenhum ponto; 13 viabilizam com margem ≥ 0** (ex. 0b 182: −17.59 na borda → +0.40 em π_H=0.10 — reproduzido por mim: margem +0.402/+0.408/+0.412/+0.416 em 0.10/0.12/0.15/0.20); **1 viola in-domain: 0b 17** (nrimpr_AHH s202, n=3, eps **0.03 FORA-DA-BANDA**, legacy sem margin na bateria) — **reproduzido por mim com protocolo completo**: F0 res 1.7e-12, r_V 22.30, chi 0.0307, ms 0.3333, census 0.6002; margem in-domain −1.234e-4 em 0.10 → −1.261e-4 em 0.20 (monótona, negatividade robusta); FD da margem **−2.629e-5 idêntico em h=1e-3/1e-4/1e-5** (não é quase-cancelamento); K no ponto mais fundo: grid 5/5, ms 0.334 OK, census 0.600 OK, (c) chi 0.0307 FALHA por 13× → **3/4 FORA-DE-K**. NOTA: r_H = 7.5 exato (cap do solver de bracketing — ponto na fronteira do espaço de busca; veredito independe disso, (c) falha por 13×). Escala: 5 ordens de magnitude mais raso que o recorde in-domain (−81.10) e 6 ordens menor que o chidot in-domain (A1 −0.31) — **não muda nenhuma tabela**.

(4) **Filtro universal qualificado**: "todo violador in-domain do round tem chi_0 < 0.40" vale **dentro da banda ε ∈ [0.1, 0.2]** — o único violador in-domain da família π_H < 1e-4 (0b 17) está FORA da banda (eps 0.03). A frase "família uniformemente não-operacional" do 14G fica qualificada: vale para os recordes, não literalmente (1/75 viola in-domain, e fora da banda). 0 EM-K mantido; K-conditional intacto.

**ADENDO 14I (coord; 2026-08-17) — arbitragem das 3 precisões + 0b 229**:

(1) **"46 registros com margem < −61" → CONFIRMADO o meu número**: a battery tem **36** (c2deep2 s13 = 20 [meu "20 margin-obj" = o run margin-mode], c2deep s202 = 6, c2deep2 s101 = 5, c2deep s101 = 5); o 46 do 14G superestimou (corrigido no ledger).

(2) **Base de numeração do 14G esclarecida**: a lista do coord era 0-based; minha leitura 1-based apontou para entries diferentes (daí meus intervalos). Com a base correta, os intervalos do coord valem (ver §14G(3) corrigida). Ponto substantivo mantido: 0b 284 escapa do 14G, coberto pelo 14H. LIÇÃO: base declarada em toda citação.

(3) **Interiores = 256 (não 255)**: 118 + 256 = 374; todas as 374 entradas têm π_H (entry 22, sem z, tem π_H 0.944 via battery.econ). Meu 255 estava errado por 1 — corrigido.

(4) **ACHADO NOVO — 0b 229** (c2deep s202, π_H 1.246e-4, eps 0.1278, n=2): banda [1e-4, 1e-3) tem **43 registros**: 16 sem viabilidade in-domain, 26 viáveis com margem ≥ 0, **1 viável com margem < 0 — 0b 229**. **Reproduzido por mim com protocolo completo**: F0 res 4.6e-14, r_V 24.14, r_H 0.2486; record point margem −32.0036 (relerr 0.0), chidot −68.1007 (relerr 0.0), Sdot_H +64.45, D2 2625; margem in-domain **−0.04995 (0.10) → −0.01594 (0.12) → +0.01288 (0.15) → +0.03602 (0.20)** (cruza zero entre 0.12 e 0.15); FD da margem em 0.10 = **+2.188 idêntico nas 3 h** (robusto); chidot in-domain −0.1362 → +0.0475; K em 0.10: 1/4 (falha (c) chi 0.1695 e census 0.9976) FORA-DE-K.

(5) **Definição larga completa (π_H < 1e-3, 118)**: **77 não-viáveis + 39 viáveis-positivos + 2 viáveis-negativos** (0b 17 π_H 1.0e-6 margem −1.26e-4; 0b 229 π_H 1.25e-4 margem −0.04995). Ambos fora-de-K pela (c); 0b 229 é **1600× mais raso** que o recorde in-domain (−81.10) e seu chidot in-domain (−0.136) é **2.3× mais raso** que A1 (−0.3099). Caracterização final da família (sugestão do coord, aceita): **por π_H → 0**, não por intervalos de margem/chidot, com a qualificação "**não-operacional para recordes — 2/118 com margem in-domain negativa rasa, ambos fora-de-K pela (c)**" (em vez de "sem nenhuma violação in-domain"). Nenhuma tabela muda; 0 EM-K mantido; C1-C6 inalterados.

**ADENDO 14J (coord; 2026-08-17) — fechamento do round, cap robusto + qualificação de banda**:

(1) **Cap de bracketing CONFIRMADO e avaliado pelo coord**: r_H = 7.4999-7.5000 em TODOS os pontos da órbita de 0b 17 (record + 4 pontos in-domain) — o cap 7.5 está ativo na órbita inteira, não só no ponto. Distinção registrada: **cap-condicional** = o sinal da margem in-domain de 0b 17 (−1.26e-4) pode flipar se o r_H verdadeiro > 7.5; **cap-robusto** = todos os vereditos do round, com o argumento que faltava explicitar: χ₀ = 0.0307 é DECRESCENTE em r_H — $\Sigma_H = \frac{r_H}{1+r_H}\cdot p_H\cdot q_H$ cresce com r_H (r_H/(1+r_H) é estritamente crescente e p_H·q_H > 0) → χ = Σ_V/(Σ_V+Σ_H) cai — logo (c) falha por 13× ou mais para QUALQUER r_H ≥ 7.5 (a folga de 13× torna o veredito robusto mesmo a movimentos de Σ_V na comparação). A conclusão da §20.4 procede e agora tem a monotonicidade documentada.

(2) **Qualificação de banda ε — precisão final**: 0b 17 (ε 0.0300) fora da banda [0.1, 0.2] → a família **π_H < 1e-4 ∩ ε-band contribui ZERO violadores in-domain**. MAS na família larga (π_H < 1e-3) a qualificação NÃO limpa tudo: **0b 229 (π_H 1.25e-4) tem ε 0.1278 IN-band** e margem in-domain −0.050 em 0.10 (χ₀ 0.1695, 1/4 K). O filtro χ₀ < 0.40 vale para os dois (0.0307 e 0.1695), mas a frase "família de camada-limite sem violadores no regime operacional" **só é literalmente verdade para π_H < 1e-4 ∩ ε-band**, não para π_H < 1e-3.

(3) **Fechamento**: 0 EM-K (374), K-conditional INTACTO, C1-C6 inalterados, tabela final consolidada (margem bruta 0b 373 −89.45; FD-confirmável 0b 369 −86.997; (a) 5/5 0b 368 −84.61; in-domain absoluto 0b 370 −81.10; chidot in-domain A1 −0.3099; chidot bruto 0b 284 −302.13). Correções do coord no ledger: 46→36, base de numeração, população 118. **Pendência única: censo fresh do atk-prova. Round 5 oficialmente fechado nos dois lados.**

**ADENDO 14K (coord; 2026-08-17) — reconciliação final registrada; round 5 encerrado nos dois lados**:

(1) **0b 229 a todas as casas — conferência ponto a ponto**: minha reprodução confere com a certificação do coord no 14I em todos os dígitos (F0 res 4.6e-14; record point margem −32.0036, chidot −68.1007, relerr 0.0; Sdot_H +64.45, D2 2625; margem in-domain −0.04995/−0.01594/+0.01288/+0.03602; FD +2.188 idêntico nas 3 h; chidot in-domain −0.1362 $\rightarrow$ +0.0475; K 1/4). Nada a retificar.

(2) **Correção do meu §14G(3) aceita e registrada**: a divergência de intervalos era base de numeração (minha leitura 1-based da enumeração 0-based do coord), não erro numérico de nenhum lado; com o §14G(3) corrigido, os dois lados convergem para a enumeração 0-based (π_H $\leq$ 9.81e-5, chidot [−175.2 com B7, −128.0], margens [−80.2, −61.5]) e o substantivo (0b 284 escapa) fica coberto pelo 14H. Divergência encerrada de forma limpa; LIÇÃO (base de numeração declarada em toda citação) já presente na §20.4 dos dois lados.

(3) **256 vs 255 — retificação do coord sobre a própria caracterização**: não foi erro de contagem meu; o TRIPLE (entry 22, sem z) tem π_H 0.944 via econ dict — minha contagem z-based o excluía (interiores 255), a do coord (374 entradas) o incluía (interiores 256). Registrado como diferença de fonte de dados (z + econ vs z apenas), não de aritmética. Formulação do §14I(3) atualizada: 255 (z-based) e 256 (todas as entradas) são ambos internamente consistentes.

(4) **Censo fresh do atk-prova — pendência única RESOLVIDA** (14M, memória compartilhada; battery rebuild 374 com âncora z_sig = sha256(json(z))[:16] por entrada): 374/374 resolvidos (0 None/fail); necessidade universal margem < 0 $\implies$ ratio > 1: 325/325 hits, 0 FN; margem 352/374 relerr 0.0, danger 352/352 relerr 0.0; watch list (0b 358/361/365/366/370) relerr 0.0; mínimo bruto −89.452 (0b 373) confirma a tabela final. **Família camada-limite reconciliada em 27 registros** (assinatura π_H $\leq$ 9.9e-5 $\wedge$ |chidot| $\in$ [127.5, 176]): os 16 certificados do coord (margem $\leq$ −61) + 11 com a mesma assinatura (margem −35.9..−60.1 — fronteira de critério em $\leq$ −61); coerente com minha família-75 (16 $\subset$ 27 $\subset$ 75). **Prova mecânica in-domain: 27/27 sem fixed point em π_H = 0.10** (economia não existe em [0.10, 0.20]); onde existe na camada, margens positivas (0b 284 +8.05 em 10^-4; 0b 235 +5.78 em 0.01) ou violação só na camada (0b 277 −75.8 em 10^-4) — consistente com a exclusão de 0b 284/B7 por falta de viabilidade in-domain. Controle: 0b 370 → −81.104 em 0.10, igual à minha projeção. **EM-K 0** (14 passam (b) ms $\leq$ 0.85 sozinhos com chi $\leq$ 0.031; 32 passam (c) chi $\geq$ 0.40 sozinhos com ms $\geq$ 0.994; 0 passam ambos). Recordes por critério confirmados na terceira via: 0b 370 (−81.10 in-domain absoluto), 0b 368 ((a) 5/5), 0b 369 (FD-confirmável), 0b 373 (−89.452 bruto). Necessidade universal inalterada; exclusão dos 27 é interpretativa, não afeta EM-K.

**Fechamento definitivo**: 0 EM-K (374 linhas), K-conditional INTACTO, C1-C6 inalterados, tabela final por critério reproduzida por TRÊS vias independentes (coord 14F, atk-busca §20.4, atk-prova 14M). ROUND 5 ENCERRADO nos dois lados, com censo.
