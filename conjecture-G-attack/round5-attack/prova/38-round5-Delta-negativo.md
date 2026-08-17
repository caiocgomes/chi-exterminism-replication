# Round 5, atk-prova — $\Delta < 0$ construído em $n_V = 2$: residuo de F5 refutado; Lemma B sobrevive

Data: 2026-08-16. Alvo 3 da missão (resíduo $\Delta \geq 0$ para $n_V \geq 2$):
**CONSTRUÍDO contraexemplo com $\Delta < 0$ via otimização dirigida**. Verificação
independente completa (`37-round5-Delta-verify.py`). Busca: `33-round5-Delta-search.py`
(25.000 amostras, 812 viáveis, 5 famílias dirigidas + refinamento local).

## 1. Veredito por claim

| Claim | Status | Evidência |
|---|---|---|
| $\Delta \geq 0$ universal para $n_V \geq 2$ | **REFUTADO** | economia concreta com $\Delta = -10.34909538$ (2/812 amostras brutas com $\Delta<0$, mínimo bruto $-0.0426$; refinamento $-$10.35) |
| Evidência do censo F3 ("3.007/3.007") | artefato de sampler | samplers do censo não geram a combinação near-boundary $A_{HH}$ + acoplamento cruzado assimétrico (ver §4) |
| Lemma B($\varepsilon$) nesta economia | **VALE** (margem $+2.2429$) | verificação end-to-end por diferenças finitas $7.4\times10^{-11}$ (§3) |
| margem $< 0$ alcançável em $n_V=2$ | ABERTO (alvo agudo) | razão de perigo $0.11$ na economia construída; censo amplo margem mínima $0.14$; ninguém cruzou zero ainda |
| $\varepsilon$-expansão do memo F3 (sec. 3) | **ERRO DE TRANSCRIÇÃO** | termo de troca é $\varepsilon^3(1+r_H)$, não $\varepsilon^2(1+r_H)$ (§5) — não load-bearing (forma fechada exata é a usada em tudo) |
| Driver do $\Delta<0$ | termo $-(g\cdot e)\Omega_b$, NÃO o Gram | $\text{term\_pos}=+11.62$, $\text{exch}=-0.048$, $\text{term\_neg}=-21.92$ — a narrativa do memo F3 culpava o determinante de Gram |

## 2. A economia (spec completa, convenção F0 canônica: WA, Convention B, cesta linear, $\eta=0$, $\varepsilon=0.15$)

$n_V = 2$, $n_H = 2$, $L_H = 1.0$, $\alpha_H = 0.613740$, $\pi_H = 0.255820$,
$\eta_c = (0.391543, 0.605835)$.

$$A_{VV} = \begin{pmatrix} 0.343724 & 0.008496 \\ 0.009779 & 0.226943 \end{pmatrix}, \quad
A_{HH} = \begin{pmatrix} 0.813377 & 0.315216 \\ 0.283341 & 0.122655 \end{pmatrix},$$

$$A_{VH} = \begin{pmatrix} 0.000672 & 0.001482 \\ 0.239893 & 0.365692 \end{pmatrix}, \quad
\tilde A_{HV} = \begin{pmatrix} 0.016585 & 0.123490 \\ 0.051443 & 0.021181 \end{pmatrix},$$

$$l_H = (0.044700, 0.479141), \quad b_{\min} = (0.050766, 0.093591).$$

Equilíbrio: $\chi_0 = 0.4012$, $r_H = 0.0181$, $r_V = 1.7477$,
$\Sigma_V/\Sigma_H = 0.670$, $\rho(A_{HH}) = 0.9247$ (near-boundary — a chave),
$\rho(A_{VV}) = 0.3444$. Gates F0: TODOS passam ($\chi \in (0,1)$, $r > 10^{-6}$,
razão sem setor-fantasma; $r_H, r_V > 10^{-6}$).

Objetos de Lemma B no equilíbrio: $v = 3.360$, $\tilde T = 1.871$, $\Omega_\eta = 0.650$
($\tilde T + \Omega_\eta = 2.522$), $D_2 = 124.709$, $u_1 = 33.13$, $\text{phm} = 29.48$,
$\Omega_b = 80.64$ (grande por causa de $S_B$ com $\rho((1+r_H)\hat B)$ perto de 1).

**ERRATA DE RÓTULO (2026-08-18, flag do memo 46 sec. 6, CONFIRMADA pelo coord):**
os auxiliares acima ($\tilde T$, $\Omega_\eta$, $u_1$, phm, $\Omega_b$) vêm de outro
ponto do sweep (provável $\varepsilon$ ou iteração), não desta economia. Os
valores corretos aqui: $ge = 5.101$, $\Omega_b = 4.297$, $u_1 = 24.46$,
$\text{phm} = 165.0$, $\tilde T = 1.961$, $\Omega_\eta = 0.560$, com o fechamento
$ge\cdot\Omega_b = 21.9181 = -\text{term\_neg}$ **exato** (relerr 0.0). Os objetos
do veredito ($v = 3.360$, $D_2 = 124.709$, $\Delta = -10.3491$, margem
$= 2.2429$, $\rho_s = -0.1106$) batem a 4 algarismos nas duas versões — sem
mudança de veredito; a decomposição da linha abaixo (11.6166 − 0.0476 − 21.9181)
usa o fechamento correto desde o início.

$$\Delta = \varepsilon\,\text{phm}(gA_{VH}\tilde M b) + \varepsilon(1+r_H)\big[\dots\big] - (g\cdot e)\Omega_b
= 11.6166 - 0.0476 - 21.9181 = -10.3491.$$

## 3. Verificação (script 37)

1. **Recomputação independente** (fórmulas do md sec. 2 implementadas do zero com
   `np.linalg` cru sobre o output do solver F0): acordo máximo com o módulo F3:
   **0.0** (idêntico). $\Delta$ não é bug de transcrição entre as duas vias.
2. **Cadeia de identidades**: I-1 $6.5\times10^{-15}$, I-2 $7.5\times10^{-15}$,
   I-3 $1.8\times10^{-15}$, redução vs forma fechada F2 $4.8\times10^{-16}$.
3. **Diferenças finitas end-to-end** (único caminho sem nenhuma identidade):
   resolve o sistema de cesta linear em $\pi_H(1\pm 10^{-4})$ e mede
   $d(\Sigma_H/L_H)/dc$ numericamente com $c = \pi_H\alpha_H$:
   num $= -2.24288567$, predição da redução $= -2.24288567$, acordo relativo
   **$7.4\times10^{-11}$**. A redução é exata NESTA economia, inclusive com $\Delta<0$.
4. **Razão de perigo**: $|v\Delta|/[D_2(\tilde T+\Omega_\eta)] = 0.1106$ — a
   contribuição negativa consome 11% da base positiva. margem $= 2.2429 > 0$.

## 4. Por que o censo F3 não viu isso

O censo (600 econ + 600 adversariais, 3.007 equilíbrios) nunca teve $\Delta<0$ e o
termo de troca flutuou de sinal ($773^+/721^-$ e $714^+/799^-$). A combinação que
cruza zero: (i) $A_{HH}$ near-boundary ($\rho \approx 0.92$) para inflar
$S_B \Rightarrow \Omega_b$ e o termo $-(g\cdot e)\Omega_b$; (ii) setores de H
assimétricos em uso de V ($A_{VH}$ linha 1 $\sim$ 300$\times$ linha 0) e em trabalho
($l_{H,2} \sim 10\times l_{H,1}$); (iii) cesta concentrada desalinhada. Nenhum
sampler do censo (uniforme/plano adversarial) gera a tripla simultaneamente;
minhas famílias dirigidas pegaram 2/812. **O claim "3.007/3.007" era verdadeiro
para os samplers, não como teorema.**

## 5. Erro de transcrição no memo F3 (sec. 3) — $\varepsilon$-expansão

Com $g = \varepsilon\,p_H G$ (D1) e $W\tilde M b = \varepsilon \tilde A_{HV}R_V z'$
(por $R_V - W_V = r_V W_V A_{VV}R_V$), a expansão exata é:

$$\Delta = \varepsilon^2\Big[(Pe)(p_H G y') - (p_H G e)(Pz')\Big]
+ \varepsilon^3(1+r_H)\Big[(Pe)(Qz') - (Qe)(Pz')\Big].$$

O memo F3 escreve $\varepsilon^2(1+r_H)$ no termo de troca (determinante de Gram);
o correto é **$\varepsilon^3(1+r_H)$** (cada fator $\tilde A_{HV}$ e $A_{VH}$ traz
$\varepsilon$ de $W = \varepsilon\tilde A_{HV}(R_V-W_V)A_{VH}$, e $g = \varepsilon p_H G$
absorve um). Numérica: expansão do memo dá $-10.619$ vs forma fechada $-10.349$
(rel $2.6\times10^{-2}$); com o expoente corrigido, bate a $<10^{-12}$.
Consequências: (i) o determinante de Gram é $O(\varepsilon^3)$, UMA ordem abaixo
dos dois termos dominantes $O(\varepsilon^2)$ — na banda $\varepsilon = 0.15$ ele é
irrelevante (aqui $\text{exch} = -0.048$); (ii) a prova $n_V=1$ não é tocada
(termo de troca $\equiv 0$ por colinearidade, independe do expoente); (iii) a
narrativa "o determinante de Gram flutua de sinal e o total nunca cruza zero"
explica mal o mecanismo: o que derruba $\Delta$ é o termo $-(g\cdot e)\Omega_b$
(comparação Perron-ponderada de $e$ vs $z'$ com pesos $(P, p_H G)$, não o Gram).

## 6. Consequências para F5 / Q8

- **F5 não pode provar $\Delta \geq 0$** (refutado em $n_V=2$). O corolário do
  memo F3 ("sob $D_2 > 0$ e $\Delta \geq 0$") morre como rota; sobra a rota de
  margem: provar $v\Delta/D_2 > -(\tilde T + \Omega_\eta)$, ou um bound
  estrutural em $\Delta/D_2$ (ambos os lados crescem com $S_B$; na economia
  construída o quociente ficou em $-0.083$ com margem folgada).
- **Q8 $n_V \geq 2$**: NÃO violado por esta economia ($D_2 = 124.7 > 0$,
  margem $> 0$, Lemma A intacto). A rota para violar Q8 agora é **margem $< 0$**:
  precisa $|v\Delta|/[D_2(\tilde T+\Omega_\eta)] > 1$ — fator $\sim 9$ além do
  encontrado. Busca dirigida à margem em curso (`39-round5-margin-search.py`).
- Censo F3 precisa de re-run com famílias dirigidas para recalibrar a evidência
  empírica (coordenar com atk-amostral).

## 7. Arquivos

- Economia: `33-round5-Delta-results.json` → `refined_record.econ` (self-contained).
- Verificação: `37-round5-Delta-verify.py` (reprodutível; 5 checagens).
- Busca de margem: `39-round5-margin-search.py` (em background).
