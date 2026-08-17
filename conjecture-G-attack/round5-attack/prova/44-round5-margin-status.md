# Round 5, atk-prova — margem de Lemma B em $n_V = 2$: status após 4 buscas e sweep de fronteira

Data: 2026-08-16. Pergunta: existe economia viável com
margem $:= (\tilde T + \Omega_\eta) + v\Delta/D_2 < 0$ em $n_V = 2$?
(Isso violaria Lemma B($\varepsilon$) e Q8 em $n_V \geq 2$ — fora de K se
$\max\_share > 0.85$.)

## 1. Histórico de buscas

| Busca | Amostras | Viáveis | margem $< 0$ | mínimo (bruto) | mínimo (refinado) |
|---|---|---|---|---|---|
| 33 (Δ<0, 5 famílias) | 25.000 | 812 | 0 | 0.157 (Δ=+15.4) | — (refinou Δ, não margem) |
| 39 (margem, 7 famílias) | 30.000 | 1.023 | 0 | 0.157 | $1.03\times10^{-3}$ (degenerado) |
| 40 (margem2, rotas combinadas) | 30.000 | 1.958 | 0 | 0.0636 | $6.4\times10^{-4}$ (degenerado) |
| **Total** | 85.000 | **3.793** | **0** | — | — |

Somando o censo F3 (3.007) e corners adversariais: ~7.000 equilíbrios
$n_V \geq 2$ sem nenhuma margem negativa.

## 2. Dois modos de compressão — e a degenerescência

- **Rota A (Δ<0 estrutural)**: economia do memo 38 com $\Delta = -10.35$
  tem margem $= +2.24$; razão assinada $\rho_s := v\Delta/(D_2(\tilde T+\Omega_\eta))
  = -0.1106$. **Sweep de fronteira** (`42-round5-boundary-sweep.py`):
  escalando $A_{HH}$ de $\lambda = 0.5$ até a fronteira do resolvente
  ($\delta := 1 - (1+r_H)\rho(\hat B)$ de 0.81 até 0.038), $\Delta$ vai de
  $-0.81$ a $-10.35$ (13$\times$) mas **$\rho_s$ satura em $\approx -0.11$**
  e a margem SOBE (0.45 → 2.24) — a base $\tilde T+\Omega_\eta$ cresce
  junto. Escala de acoplamento $A_{VH},\tilde A_{HV}$: mesmo padrão
  ($\rho_s$ de $-0.04$ a $-0.11$; além de $\lambda = 1.0$ infeasível).
  Mecanismo: perto da fronteira $S_B \sim 1/\delta$, e $\Delta$ e $D_2$
  escalam na mesma taxa ($\Delta$ via $-(g\cdot e)\Omega_b \sim 1/\delta$,
  $D_2$ via $u_1\kappa \sim 1/\delta$ — a parte Gram $\sim 1/\delta^2$ é
  pequena na banda) $\Rightarrow$ $\Delta/D_2$ converge a limite finito.
- **Rota B (base pequena)**: $l_H \perp \eta_c$ comprime $\tilde T$ a
  $\sim 0.02$ (margem bruta 0.157 com $\Delta = +15.4$). Refinamento
  comprime a $10^{-3}$—$10^{-4}$ mas **por degenerescência**: $\eta_c$ e
  $l_H$ encolhem (direção de pressão $\to 0$ $\Rightarrow$ $d/dc \to 0$
  trivial). Renormalizando $\eta_c$ (roda 40), a margem sobe para 0.0296 —
  o "ganho" era o limite trivial, não estrutura.
- **Rota combinada** (roda 40: rotas A+B nas mesmas famílias): mínimo
  $\rho_s$ observado $= +9.5\times10^{-4}$ — **todos os $\rho_s$ positivos**
  nessa rodada; $\Delta < 0$ nunca coexistiu com base comprimida em
  amostra viável.

## 3. Veredito

| Claim | Status |
|---|---|
| margem $< 0$ alcançável em $n_V=2$ (viável) | **ABERTO** — 0 em ~7.000 equilíbrios; saturação de fronteira em $\rho_s \approx -0.11$ na rota A; rota B degenerada; rota combinada sem acoplamento |
| Lemma B($\varepsilon$) em $n_V \geq 2$ | evidência 100% (7.000+); sem contraexemplo; prova formal ABERTA (F5) |
| Barreira estrutural $\rho_s \geq -1$ | **FALSA como universal em $n_V \geq 2$** (correção 2026-08-18, dados do atk-busca): o limite de fronteira é **família-dependente** — na família do memo 38 (geometria $A_{HH}$ near-boundary, rota A) satura em $-0.11$, mas os pontos T9/entry 22 (geometria custo-$\varepsilon$/cesta concentrada, $\delta \approx 0.002$) têm $\rho_s \in [-6.9, -3.8]$ (danger 3.78–6.94 reportados; entry 22: $-4.32$; entry 144: margem $-21.11$, ratio 3.77 — danger não reportado) com margem $< 0$ — **perto** da fronteira. O discriminador universal é o GAP: $\rho_s < -1 \iff \Delta_{\text{amp}} > T$ (gap-exceedance = região do falsificador, predição 6/6, memo 49 §6); sob GAP($\kappa$) a margem de fronteira é $> 0$ por teorema (cota $(1-\kappa)$, arbítragem do coord). A "saturação $-0.11$" era propriedade da família memo-38, não da fronteira |

## 4. O que fecharia a questão

1. **Limite de Perron na fronteira de $H$**: para $\delta := 1-(1+r_H)\rho(\hat B) \to 0$,
   $S_B \approx \delta^{-1}\,u_P v_P^{\top}/(v_P^{\top}u_P)$ (Perron de $\hat B$);
   calcular $\lim \Delta/D_2$ e $\lim (\tilde T+\Omega_\eta)/v$ a partir dos
   dados de Perron de $(\hat B, A_{HH}, \tilde A_{HV}, A_{VH}, \eta_c, b)$ e
   verificar $\lim \rho_s > -1$ — prova da saturação observada.
2. **Busca com objetivo $\rho_s$** (não margem) e $\eta_c$ normalizado +
   penalidade anti-degenerescência ($\tilde T \geq 0.01$, $v \geq 0.1$):
   separa o colapso trivial da busca real. Rodada atual rodou sem a
   penalidade; a re-rodada com ela é o próximo passo se F5 quiser fechar
   empiricamente o resíduo.

## 5. Arquivos

- Roda 39: `39-round5-margin-search.py` + `39-round5-margin-results.json`.
- Roda 40: `40-round5-margin2-search.py` + `40-round5-margin2-results.json`.
- Sweep: `42-round5-boundary-sweep.py`.
- Contraexemplo $\Delta<0$: `38-round5-Delta-negativo.md` (memo de referência).
