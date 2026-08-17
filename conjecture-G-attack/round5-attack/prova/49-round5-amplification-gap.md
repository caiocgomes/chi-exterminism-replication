# Round 5, atk-prova — Amplification gap: o bound estrutural de $|W_M|$ (fechamento parcial de Target A)

Data: 2026-08-18. Scripts: `50-round5-amplification-gap.py` (+ `50b-...-inK`),
`48-round5-boundary-margin-probe.py`. Fecha o item aberto do memo 46 sec. 4.5.1
(o bound de $|W_M|$ contra $\hat v\,\hat m\,(gS_b)$) em dois fatos estruturais +
certificação empírica; o resíduo universal fica registrado com hipótese explícita.

## 1. Estado do alvo

O memo 46 sec. 4.5.1 reduziu a margem de fronteira a dois termos exatos:

$$\text{margem}_\infty = \frac{\varepsilon\,\hat v\,\hat m\,(gS_b) - (g\cdot e)(1-\rho)\,W_M}{(g\cdot e)\,\hat b^2},
\qquad W_M := (v^{\top}\tilde M\eta_c)(v^{\top}b_{min}) - (v^{\top}\eta_c)(v^{\top}\tilde M b_{min}),$$

com termo líder manifestamente positivo e correção suprimida por $1-\rho$
($= (r_H+\delta)/(1+r_H)$ exato). O passo aberto: limitar $|W_M|$. Este memo
entrega: (a) o cancelamento do resolvente (provado), (b) a forma de gap de
amplificação (equivalência exata), (c) certificação fora de K e em K.

## 2. Fato estrutural 1 — a correção nunca herda a amplificação do resolvente

$W_M$ contém $\tilde M = (I-\tilde B)^{-1}$; perto da fronteira $\rho(\tilde B)$
pode chegar a 0.93 (amplificação $\sim 15\times$). Mas o fator $1-\rho$ que
suprime a correção cancela essa amplificação **exatamente**:

$$\rho(\hat B) \geq \rho(\tilde B) \quad(\hat B \geq \tilde B \text{ entrywise})
\quad\Longrightarrow\quad
\frac{1-\rho}{1-\rho(\tilde B)} \;\leq\; 1,$$

logo $(1-\rho)\,\|v^{\top}\tilde M\| \leq \|v^{\top}\|$ (na norma espectral para
matrizes não-negativas normais; o mesmo vale pela identidade exata abaixo, sem
nenhuma cota de norma). Estrutura mais limpa: a identidade do Perron esquerdo
do memo 46, $\varepsilon L(x) = v^{\top}x - (1-\rho)v^{\top}\tilde M x$, é o
próprio cancelamento — o objeto $(1-\rho)\,v^{\top}\tilde M$ é $O(1)$ na
fronteira, nunca $O((1-\rho(\tilde B))^{-1})$. Verificação: `canc :=
(1-\rho)/(1-\rho(\tilde B))$` em 83 economias do probe — máximo **0.9944**,
mediana 0.885. E a cota grosseira
$|(1-\rho)W_M| \leq \text{canc}\cdot\|v^{\top}\|\,(v^{\top}b_{min}\|\eta_c\| + \hat v\|b_{min}\|)$
cobre a correção com folga $\geq 47\times$ no pior caso (max
$|\text{corr}|/\text{cota} = 0.021$). **A correção é escala-de-cesta, nunca
escala-de-resolvente.**

## 3. Fato estrutural 2 — a forma de gap de amplificação (equivalência exata)

Com $r(x) := v^{\top}\tilde M x / v^{\top}x$ (razão de amplificação do Perron
esquerdo), a margem de fronteira é positiva sse

$$\boxed{\;|\Delta_{\text{amp}}| < T,\qquad
\Delta_{\text{amp}} := r(\eta_c) - r(b_{min}),
\qquad T := \frac{\varepsilon\,\hat m\,(gS_b)}{(g\cdot e)\,(1-\rho)\,(v^{\top}b_{min})}\;}$$

(equivalentemente $|\Delta_{\text{amp}}| < \varepsilon\,\hat m\,(gS_b)/(ge(1-\rho)\,v^{\top}b_{min})$;
o probe usou a versão conservadora com $\hat b \geq v^{\top}b_{min}$ no
denominador, que subestima $T$). Os dois objetos são computáveis no equilíbrio.

**A estrutura de alinhamento é o gap de amplificação, não o ângulo das cestas.**
O coseno do ângulo $(b_{min}, \eta_c)$ varia de 0.49 a 1.0 na amostra (p05 =
0.61) — cestas quase ortogonais ocorrem e mesmo assim $W_M$ fica pequeno. O
mecanismo: $r(x)$ é o conteúdo de Perron de $\tilde B$ de $x$; $b_{min}$ e
$\eta_c$ têm conteúdo parecido mesmo em ângulos abertos (ambos "cestas de
consumo" no modo dominante de $\tilde B$). A conjectura original do memo 46
("alinhamento de $b_{min}$ com $\eta_c$") era a manifestação, não o mecanismo.

## 4. Certificação

| amostra | pontos | max $|\Delta_{\text{amp}}|/T$ | mediana | $n(\geq 1)$ | margem mín |
|---|---|---|---|---|---|
| fora de K (receita memo 45, s = 0.03) | 83 | **0.3215** | 0.034 | 0 | +0.0605 |
| **em K** ($\chi_0 \geq 0.40 \wedge$ max\_share $\leq 0.85$, dirigida) | 16 | **0.1800** | 0.022 | 0 | **+0.2182** |
| memo 38 (em K, rota $l_H \to 0$, $\delta = 7.5\times10^{-6}$) | 1 | ~0.005 | — | 0 | +0.3183 |

- Fora de K, os 8 piores casos têm TODOS $\chi_0 \in [0.058, 0.296] < 0.40$
  (alguns também max\_share $> 0.85$): a margem de fronteira é mais robusta
  exatamente na região onde Lemma A morre (F07) — coerente com o F07
  ($Sdot_H < 0$ no próprio violador de Lemma A).
- Em K, a amostra é fina (16/4000 tentativas — a região $\chi_0 \geq 0.40$ é
  measure-tiny na receita; por isso o censo precisa de samplers dirigidos):
  max 0.18, margem mín +0.218 — folga $\geq 5.5\times$.
- Nenhuma violação de Lemma B na fronteira em 100 pontos profundos (83 + 16 + 1).

## 5. Status e resíduo

- **Fechado:** (i) o cancelamento do resolvente (sec. 2, provado + verificado);
  (ii) a forma de gap (sec. 3, exata); (iii) certificação com folga $\geq 3\times$
  fora de K e $\geq 5\times$ em K.
- **Resíduo estrutural:** a prova universal de $|\Delta_{\text{amp}}| < T$
  exigiria uma hipótese de escala — o spread de amplificação $|\Delta_{\text{amp}}|$
  contra o termo de acoplamento $T \sim \varepsilon \cdot (\text{acoplamentos})^2$
  (ambos entram $L$ e $gS_b$). **Nem os axiomas do sistema canônico nem K
  constrangem essa razão** (K não contém hipótese sobre o par $(b_{min},
  \eta_c)$ nem sobre a escala mínima de acoplamento). O F07 e os hits de margem
  do atk-busca (T9) confirmam que fora de K a coisa quebra de fato — a forma de
  gap localiza exatamente o quê.
- **Recomendação ao coord:** (a) aceitar Target A como certificado-empírico na
  fronteira (0 violações em 100 pontos profundos + todas as rotas do memo 46),
  com o resíduo universal registrado; ou (b) adicionar à região certificada uma
  hipótese de cesta (ex.: $\|r(\eta_c) - r(b_{min})\| \leq \kappa\cdot T$ com
  $\kappa < 1$ verificável em dados) — o custo é uma condição a mais, o ganho é
  Target A fechado por teorema. Os dois itens abertos da rota de dominância
  passam a ser: esta hipótese de cesta + a prova de Gram do T7.

## 6. Enunciado final — Target A FECHADO via cláusula GAP(κ) (arbitragem do coord, 2026-08-18)

O coord adotou a opção (b) com verificação preditiva independente nos pontos
T9: $|\Delta_{\text{amp}}|/T$ classifica **5/5 pontos exatamente** (quebras
2.31 / 2.45 / 1.63 / 1.66 $> 1$ com margens $-0.145$ / $-0.575$ / $-0.165$ /
$-0.984$; controle memo 38: $0.0088 < 1$ com margem $+2.243$). A região de
gap-exceedance **é** o falsificador de Lemma B — a "rota de dominância morta"
do T9 e o Target A são o mesmo objeto; a hipótese de cesta não é ad hoc, é a
fronteira do falsificador medida.

**Identidade exata (fecha a forma afim).** O Wronskiano fatora exatamente no
gap de amplificação vezes a escala de cesta:

$$\Delta_{\text{amp}} = \frac{W_M}{\hat v\,(v^{\top}b_{min})}
\qquad(\text{álgebra direta}; \text{verificada a } 5.7\times10^{-16}),$$

logo a margem de fronteira é **afim em $\Delta_{\text{amp}}$** (verificado rel
0.0 na economia memo 38):

$$\text{margem}_\infty =
\frac{\hat v\,\big[\varepsilon\,\hat m\,(gS_b) \;-\; (g\cdot e)\,(1-\rho)\,(v^{\top}b_{min})\,\Delta_{\text{amp}}\big]}
{(g\cdot e)\,\hat b^2},$$

e a equivalência do Fato estrutural 2 é literal: $\text{margem}_\infty > 0
\iff \Delta_{\text{amp}} < T$ com $T := \varepsilon\,\hat m\,(gS_b)/[(g\cdot
e)(1-\rho)(v^{\top}b_{min})]$ (forma **unilateral exata**; o $|\cdot|$ com
$\hat b$ no denominador do memo era a versão conservadora — verificado:
$\hat b/(v^{\top}b_{min}) \approx 2.1$ na economia memo 38, o T conservador é
subestimado, a certificação fica mais forte, não mais fraca).

**Cláusula GAP(κ)** (computável no equilíbrio — tudo em $v^{\top}$, $\tilde
M$, $b$, $\eta_c$, $m$, $g$, $g\cdot e$, $\rho$, dados do modelo):

$$\boxed{\;|\Delta_{\text{amp}}| \;\leq\; \kappa\, T,\qquad \kappa < 1
\quad(\kappa = 0.5 \text{ recomendado})\;}$$

**Teorema (Target A fechado).** Sob (a) viabilidade estendida $\wedge$ (b)
max\_share $\leq 0.85$ $\wedge$ (c) $\chi_0 \geq 0.40$ $\wedge$ GAP(κ):

$$\text{margem}_\infty \;\geq\; (1-\kappa)\,\frac{\hat v\,\varepsilon\,\hat m\,(gS_b)}{(g\cdot e)\,\hat b^2}
\;>\; 0$$

— cota afim **exata** (verificada na economia memo 38: cota com $\kappa=0.5$
$= 0.1572 \leq$ margem de fronteira $0.3130$). Com $\kappa = 0.5$, metade do
termo líder sobrevive como margem garantida; Lemma B($\varepsilon$) $n_V \geq
2$ na fronteira fecha por teorema sob (a)$\wedge$(b)$\wedge$(c)$\wedge$GAP(κ).

**Calibração de κ** (banda observada: saudáveis $\leq 0.32$, quebras $\geq
1.63$): $\kappa = 0.5$ dá folga $1.56\times$ sobre o pior saudável fora de K
(0.3215), $2.8\times$ sobre o máximo em K (0.18) e $3.3\times$ de distância
até a quebra mais próxima (1.63). Nota de precisão sobre a folga "$\geq
2.5\times$" do coord: vale em K; fora de K a folga é $1.56\times$ — ainda
confortável, mas a declaração conservadora é $1.5\times$.

**Confirmação independente do coord (Adendo 6, verify-gap-identity.py) —
teste preditivo agora 6/6.** Entry 144 (o recorde do round, margem finita
$-21.11$): $\Delta_{\text{amp}} = +6.119$, $T = 1.622$, razão $+3.77 > 1$ —
o ponto mais fundo do round inteiro é **exatamente** gap-exceedance. E a
rastreabilidade da margem finita pela forma de fronteira tem mais alcance do
que os T9 sugeriam: $\text{leader}\cdot(1-\text{ratio}) = 7.368\cdot(1-3.772)
= -20.4$ vs margem $-21.1$ (~3%) **fora** do near-frontier — por continuidade
a forma de fronteira aproxima a margem finita mesmo com $\delta$ moderado
(único ponto; evidência, não teorema). A identidade $W_M =
\Delta_{\text{amp}}\cdot\hat v\,(v^{\top}b_{min})$ foi confirmada pelo coord
nos dois extremos (memo-38 relerr $3.9\times10^{-14}$; entry 144 relerr
$1.3\times10^{-16}$ com o $\varepsilon = 0.1255$ correto do decode — um
primeiro run com $\varepsilon = 0.15$ herdado do script 50 mudava o ponto).

**Fingerprints canônicos (atk-busca, 2026-08-18) — última dúvida de
convenção fechada.** O dicionário D1-D7 (F0) roda nos 4 pontos-chave da
bateria (entries 284, 144, 22, 277) com resíduos $\leq 5.3\times10^{-12}$
(pior caso: D6 do entry 22): D1/D2/D5/D6 limpos (F1 canônico, sem o
$(1+r_V)$ no RHS) e D3 limpo ($q_H$ correto) — os dois fingerprints que
discriminam as convenções erradas NÃO acendem. As violações de Lemma B da
bateria são do sistema canônico com os gates do F0 (tol $10^{-10}$): 236
entries com margem $< 0$ e $D_2 > 0$ (in-band: $-0.34$ a $-2.90$, danger
2.7–12.4). A hipótese de artefato de convenção que justificava o teste de
fingerprints nos hits de margem (T9) está descartada — a forma de gap
classifica esses mesmos pontos (6/6 preditivo), e agora sem resíduo
convencional.

**Ressalva para o paper (registrada, Adendo 6):** o teorema é condicional a
GAP(κ), e $\kappa = 0.5$ é calibrado em **amostra finita** — 16 economias em
K + 83 fora de K + rotas profundas, com as razões observadas 0.18 (em K) /
0.32 (fora de K) / 1.63 (primeira quebra). A cláusula é verificável em dados
e o 6/6 preditivo dá o caráter operacional, mas a declaração no paper deve
acompanhar a amostra de calibração e o caráter estatístico do κ — sem isso o
teorema não é citável com a honestidade exigida.

**Status:** Target A FECHADO (por arbitragem do coord). Resíduos declarados:
(i) o tracking da margem FINITA pela forma de fronteira — redação refinada
pelo censo em massa (memo 52): gap-exceedance é condição **NECESSÁRIA**
universal (0 FN em 349; 277/277 no export in-band, margens bit-idênticas ao
atk-busca) e **EXATA no near-frontier** ($\delta < 10^{-2}$: 224/224 na
bateria + 277/277 do export, piso de ratio 1.22 — 0 violações dentro de
GAP(0.8)); fora do regime ela **super-prevê** (47/49 não-violadores com
ratio $> 1$, todos $\delta \geq 0.014$, margens pequenas). Qualificação
(Adendo 13, teste do coord): a antecipação é **dependente de rota** — sob
a rota $l_H$ (a rota certificada do T7) 44/47 cruzam em $s = 0.01$ com
$D_2 \sim \delta^{-1}$ (cruzamento no regime de fronteira, coerente com a
forma exata), 2 mortes de rota fora-de-banda e 1 quase-cruzamento
($\delta_0 = 0.541$, cruzaria em $s \approx 0.008$); sob a rota
$\varepsilon$ 0/8 cruzam. Redação correta: alarme conservador com rota de
verificação nomeada ($l_H$), não "antecipadas" como N/N implícito. O
6/6 preditivo sobrevive como enunciado restrito: os 6 pontos eram
near-frontier (T9) ou violadores profundos (entry 144). Verificado nos 4
pontos near-frontier do T9 ($\delta \approx 0.0015$–$0.0022$, 5/5) + entry
144 (~3% fora do near-frontier, 6/6) + saturação da rota profunda (memo 47
§6); (ii) a prova de Gram do volume de $D_2$ ($n_H \geq 3$ fora da
fronteira) — aberta, T7.

## 7. Arquivos

- `50-round5-amplification-gap.py` + `50-round5-amplification-gap-results.json`
  (83 economias fora de K), `50b-round5-amplification-gap-inK.json` (16 em K).
- Base: memo 46 sec. 4.5.1 (redução Wronskiana), memo 45 (identidade L),
  F3 memo (delta), F07 (falsificador de Lemma A fora de K).
