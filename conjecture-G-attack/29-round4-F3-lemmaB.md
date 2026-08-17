# Round 4, F3 — Lemma B($\varepsilon$) no sistema efetivo: redução exata e estado da prova

Data: 2026-06-11. Script de verificação: `29-round4-F3-lemmaB.py` (gate PASS no censo amplo; adversarial idêntico modulo tolerância numérica de I1 em $1.9\times10^{-12}$).

## 1. Enunciado-alvo

No sistema canônico (WA, Convention B, cesta linear $b = b^{\min} + c\,\eta_c$; o caso operacional segue pelo multiplicador rank-um de F2), em equilíbrio na banda $\varepsilon \in [0.1, 0.2]$:

$$\textbf{Lemma B}(\varepsilon):\qquad \frac{d}{dc}\left(\frac{\Sigma_H}{L_H}\right) < 0.$$

## 2. Redução exata (transferência de thm:lambdaH-b-eigenvalue)

Objetos no equilíbrio ($S_B = (I-(1+r_H)\hat B)^{-1}$, $\tilde M = (I-\tilde B)^{-1}$, $W = \hat B - \tilde B$, $g = p_V A_{VV} R_V$, $m = \tilde A_{HV} R_V e$, $\delta = \frac{r_H}{1+r_H}$):

$$v = p_H\eta_c,\quad \tilde T = l_H \tilde M \eta_c,\quad \Omega_\eta = p_H W \tilde M \eta_c,\quad \Omega_b = p_H S_B W \tilde M b,$$
$$u_1 = p_H S_B b,\quad u_2 = g A_{VH} S_B b,\quad \text{phm} = p_H S_B m,\quad \kappa = \varepsilon(1+r_H)\,g A_{VH} S_B m + g\cdot e,$$
$$D_2 = u_1\kappa - (1+r_H)\,u_2\,\varepsilon\,\text{phm}.$$

**Identidades exatas** (verificadas simbolicamente em F1 e numericamente a $\leq 2\times10^{-12}$):

- **I-1 (série mista)**: $r_H S_B \tilde M = (1+r_H)S_B - \tilde M - (1+r_H)S_B W \tilde M$ — corolário da identidade-mestre de F1.
- **I-2 ($\delta\sigma$ mista)**: $\delta\, p_H \tilde M \eta_c = v - \tilde T - \Omega_\eta$ (análogo da Identity 2 de $\varepsilon=0$; a correção $-\Omega_\eta$ entra na direção favorável).
- **I-3 (colapso do bracket)**: $\frac{p_H \tilde M b}{1+r_H} + \delta\, p_H S_B \tilde M b = u_1 - \Omega_b$ — o cancelamento central de $\varepsilon = 0$ (série) **transfere verbatim**, com correção $-\Omega_b$.

**Teorema de redução** (combinação de I-1/I-2/I-3 com as fórmulas fechadas de $(\dot r_H, \dot r_V)$ de F1; verificado contra o solver a $3.9\times10^{-15}$ — identidade algébrica exata):

$$\boxed{\;\frac{d}{dc}\!\left(\frac{\Sigma_H}{L_H}\right) = -(\tilde T + \Omega_\eta) \;-\; \frac{v\,\Delta}{D_2}\;}$$

$$\Delta := \varepsilon\,\text{phm}\,(g A_{VH} \tilde M b) + \varepsilon(1+r_H)\Big[\text{phm}\,(g A_{VH} S_B W \tilde M b) - (g A_{VH} S_B m)(p_H S_B W \tilde M b)\Big] - (g\cdot e)\,\Omega_b.$$

**Corolário imediato**: sob $D_2 > 0$ (600/600 em F1; prova estrutural em F5) e $\Delta \geq 0$, vale Lemma B com margem explícita $\geq \tilde T + \Omega_\eta > 0$, **dimension-free e sem cláusulas de K**.

## 3. Estado do residual $\Delta \geq 0$

**Evidência**: $\Delta \geq 0$ em 3.007/3.007 equilíbrios (censo amplo + corners adversariais com max_share até 0.999, $\chi_0$ até 0.006, Canal B $\rho_{VV}$ até 0.99). O termo de troca (determinante de Gram) flutua de sinal; o total nunca cruza zero.

**Estrutura ($\varepsilon$-expansão)**: com $g = \varepsilon\, p_H G$, $G := \tilde A_{HV} R_V A_{VV} R_V$, e $W\tilde M b = \varepsilon \tilde A_{HV} R_V z'$, $z' := r_V A_{VV} W_V\, y'$, $y' := A_{VH} \tilde M b$:

$$\Delta = \varepsilon^2\Big[(Pe)(p_H G y') - (p_H G e)(Pz')\Big] + \varepsilon^3(1+r_H)\Big[(Pe)(Qz') - (Qe)(Pz')\Big]$$

**ERRATA (2026-08-16, autorizada pelo coord; ver `round5-attack/prova/38-round5-Delta-negativo.md` §5):** a versão original deste memo escrevia o termo de troca (determinante de Gram) com fator $\varepsilon^2(1+r_H)$; o expoente correto é $\varepsilon^3(1+r_H)$ (cada fator $\tilde A_{HV}$ e $A_{VH}$ de $W$ traz $\varepsilon$, e $g = \varepsilon p_H G$ absorve um). Numérica na economia fechada do round 5: expansão do memo (errada) $-10.619$ vs forma fechada $-10.349$, rel $2.6\times10^{-2}$; com o expoente corrigido, acordo $<10^{-12}$. Não load-bearing: a prova $n_V=1$ não usa a expansão (colinearidade do termo de troca), e o termo de Gram é $O(\varepsilon^3)$, uma ordem abaixo dos dominantes $O(\varepsilon^2)$ na banda.

com $P := p_H S_B \tilde A_{HV} R_V$, $Q := p_H G A_{VH} S_B \tilde A_{HV} R_V$ (funcionais sobre $\mathbb{R}^{n_V}$).

**Caso $n_V = 1$: PROVADO.** $e$ e $z'$ são colineares $\Rightarrow$ determinante de troca $\equiv 0$; o resto fatora com fator comum positivo, e
$$\Delta \geq 0 \iff 1 - \frac{r_V\, a}{1-a} \geq 0 \iff (1+r_V)\,\rho(A_{VV}) \leq 1,$$
que **vale automaticamente em todo equilíbrio** ($r_V < r_V^{\min} = 1/\rho - 1$ pela própria existência do resolvente positivo). Logo, em $n_V = 1$: Lemma B incondicional modulo $D_2 > 0$. Em $n_V = 1$, $D_2/g = u_1 + \varepsilon(1+r_H)\det[(p_H S_B; A_{VH}S_B)](b, m)$, com a estrutura especial $p_H(\varepsilon m) = 1 = p_H b$ (F4 faz de $\varepsilon m$ um segundo vetor numéraire-normalizado) — alvo de F5.

**Caso $n_V \geq 2$: ABERTO (alvo F5).** Caminho: versão matricial de $(1+r_V)\rho(A_{VV}) \leq 1$ — o operador $r_V A_{VV} W_V$ tem raio espectral $\frac{r_V\rho}{1-\rho} < 1$ automaticamente; precisa-se da comparação Perron-ponderada $e \succeq r_V A_{VV} W_V$-imagem + controle do determinante de troca (que mede desalinhamento de $e$ vs $z'$ através do MESMO canal $\tilde A_{HV} R_V$ — sob $A_{VV}$ acíclica de índice $k$, $R_V$ é polinômio de grau $< k$ e o espaço relevante colapsa). Fallback aprovado: certificação intervalar/SOS da desigualdade nos escalares $(Pe, Pz', Qe, Qz', p_H G y', p_H G e)$ sob as restrições de realizabilidade.

## 4. Consequência para Q8 (estado após F3)

Com a redução acima e o multiplicador operacional de F2:

- $n_V = 1$, banda, qualquer $n_H$: Lemma B fechado (modulo $D_2 > 0$, F5); Lemma A tem rotação $\equiv 0$ (F4 trivial); $\Rightarrow$ **Q8 teorema** no caso $n_V = 1$.

**DEMONSTRAÇÃO da rotação $\equiv 0$ (anotação 2026-08-18, fechando T16; ver
`round5-attack/prova/45-round5-lemmaA-nV1-teorema.md` sec. 3, Passo 4).** A
"rotação" é o termo cruzado de $\dot p_H \tilde a$ na deflação
$\text{term\_defl} = \varepsilon(R_V - W_V)(a_H q_H)(\dot p_H \tilde a)$, com
$\dot p_H \tilde a = \dot r_H^{\text{ov}}(p_H S_B \tilde a) + (1+r_H)\dot r_V g (a_H S_B \tilde a)$
e $\dot r_H^{\text{ov}} = -\alpha_H v \kappa/D_2$,
$\kappa = \varepsilon(1+r_H)g(a_H S_B m) + g$. Como em $n_V = 1$ os objetos
são escalares e $\text{phm} = R_V(p_H S_B \tilde a)$ (F4/F1), o termo
$-\kappa(p_H S_B \tilde a)$ cancela a parte
$+\varepsilon(1+r_H)\,\text{phm}\,g\,(a_H S_B \tilde a)$ **exatamente**
(escalares comutam), sobrando
$\text{term\_defl} = -\frac{R_V - W_V}{R_V}\cdot\text{term\_wide}$ —
identidade verificada a $2.6\times10^{-15}$ em 800 equilíbrios $n_V = 1$
(script 45) e 0 violações de Lemma A em 400 equilíbrios do canto falsificador
(varredura do coord, 2026-08-18). A "rotação" não é zero por simetria: é o
colapso de dois termos que só comuta em $n_V = 1$ — em $n_V \geq 2$ a razão
$\text{term\_defl}/\text{term\_wide}$ deixa de ser $-(R_V - W_V)/R_V$ e o
$\Delta < 0$ consegue morder (é o mecanismo do F07).
- $n_V \geq 2$: Q8 $\Leftarrow$ $D_2 > 0$ $\wedge$ $\Delta \geq 0$ $\wedge$ Lemma A (F4). Todos com evidência 100% e estrutura identificada.

Margem quantitativa de Lemma B: $|\dot\Sigma_H|/(\alpha_H L_H) \geq \tilde T + \Omega_\eta$, com $\tilde T = l_H \tilde M \eta_c$ — interpretável: o conteúdo-trabalho efetivo da direção de pressão.
