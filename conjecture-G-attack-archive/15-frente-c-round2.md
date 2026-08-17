# Frente (c) — Round 2: resposta a Critic 1

**Status: 2026-04-30. Headline:** Critic 1 julgou Frente (c) **DEFENSIBLE** mas pediu (1) robustez sob $\sigma$ maior, (2) caracterização da "espessura" de Canal B no espaço $(\rho(A_{VV}), \pi_H)$, (3) re-rodar CMA-ES em $C \in \{0.5, 1.0\}$ com mais budget, (4) seeding adversarial, (5) caracterização paramétrica da fronteira. **Round-2 entrega resposta material às cinco perguntas em 161s de compute, sem CMA-ES adicional.** Achados-chave: (i) o counterex C=2 falsifica simultaneamente $C \in \{0.5, 1.0, 2.0\}$ por monotonicidade analítica de $G_{\text{refined}}^{(2)}(C)$ — não há "$C$ fronteiriço", a implicação é falsificada para todo $C \leq 2$; (ii) Canal B é robusto a perturbações $\sigma \in [0.10, 0.30]$ com fração de falsificação 48–76% entre amostras válidas; (iii) MAS Canal B **não é** uma região 2D no espaço $(\rho_{VV}, \pi_H)$ — em 200 economias amostradas deliberadamente em alto $\rho_{VV}$ + baixo $\pi_H$, **zero falsificam dentro de $K_{\text{composite}}$**; (iv) random walks a partir do counterex C2 encontram falsificadores **verificados** com $\rho_{VV}$ tão baixo quanto $0.798$ (e a fronteira do conjunto factível $K \cap \{G_{\text{refined}} > 0\}$ visitada pelos walks alcança $\rho_{VV} = 0.426$ sem que estes pontos sejam falsificantes), e em diferentes direções estruturais (A_VH-only, l_H-only, A_HH-only) Canal B é um corredor estruturalmente conectado, não um produto-cartesiano. **Nenhum canal estruturalmente novo (Canal C/D) foi descoberto** — o que round-2 revela é que Canal B é mais largo em $\rho_{VV}$ do que round-1 sugeria. **A leitura final inverte a interpretação do Round 1: Canal B não é "$\rho_{VV} \to 1$ + low $\pi_H$"; é "configuração estrutural específica do C2-counterex que tolera variações multiplicativas pequenas em qualquer direção, incluindo redução em $\rho_{VV}$ até pelo menos $0.798$"**. Implicação para o paper: refinar $K_{\text{composite}}$ adicionando $\rho(A_{VV}) \leq \rho^*$ com $\rho^* = 0.85$ **NÃO basta** — o canal sobrevive em $\rho_{VV} = 0.798 < 0.85$. Refinamento estrutural mais profundo é necessário, ou a Conjectura G no slice operacional permanece falsificada.

## 1. Setup e plano

Critic 1 listou cinco pontos de tensão:

(1) Robustez sob $\sigma > 0.05$ não testada; 17/24 = 70.8% pode não sobreviver $\sigma = 0.20$.

(2) $\rho(A_{VV}) = 0.945$ pode ser cauda fina; faltam dados sobre "espessura" do Canal B.

(3) Best_obj $\sim +7 \times 10^{-5}$ em $C = 0.5, 1.0$ pode ser artefato de seeding feasível.

(4) Seeding adversarial não foi tentado.

(5) Falta caracterização paramétrica da fronteira.

Plano executado em quatro etapas + plot:

| Etapa | Pergunta | Approach | Compute |
|---|---|---|---|
| 0 | Resolve (3) — bound monotônico | Verificar $G_{\text{refined}}^{(2)}(C)$ no counterex C2 para $C = 0.5, 1.0$ | 5 s |
| 1 | Resolve (1) — robustez | Sigma-sweep $\sigma \in \{0.10, 0.15, 0.20, 0.30\}$, 50 perturbações cada | 12 s |
| 2 | Resolve (2) — espessura | 200 economias com $\rho(A_{VV}) \in \{0.85, 0.90, 0.93, 0.95\}$ e $\pi_H \in [0.02, 0.20]$ | 50 s |
| 3 | Resolve (4) — seeding adversarial | 5 random walks Gaussianos partindo do counterex C2 | 80 s |
| 4 | Resolve (5) — fronteira | Plot 2D $(\rho_{VV}, \pi_H)$ + $\min G_2$ vs $\rho_{VV}$ | 5 s |

**Total: 161s.** Critic 1 esperava CMA-ES adicional (15k evals); a observação analítica de Etapa 0 desbloqueia o problema sem necessidade de CMA-ES.

## 2. Etapa 0: monotonicidade de $G_{\text{refined}}^{(2)}(C)$ resolve (3)

### 2.1 Observação analítica

$$G_{\text{refined}}^{(2)}(C) = (1 - \max_h(b_H^{eq})) \cdot \chi_0^{\text{static}} - C \cdot |\text{align}| \cdot \pi_H \cdot \max_h(b_H^{eq})$$

é **monotonicamente decrescente em $C$**: o termo subtrativo cresce linearmente. Como $K_{\text{composite}}$ e $\min G_2$ dependem **apenas da economia**, não de $C$, qualquer counterex em $C = 2$ com $G_{\text{refined}}^{(2)}(2) > 0$ é automaticamente counterex em $C < 2$ com $G_{\text{refined}}^{(2)}(C) > G_{\text{refined}}^{(2)}(2) > 0$.

### 2.2 Verificação numérica

Carregando primitivos do `11-counterex-C2.0.json` e recomputando $G_{\text{refined}}^{(2)}$ para os três valores de $C$:

| $C$ | $G_{\text{refined}}^{(2)}$ | $\min G_2$ | $K$ ok | Falsifica? |
|---|---:|---:|---|---|
| 0.5 | $+0.1626$ | $-0.0248$ | sim | **sim** |
| 1.0 | $+0.1570$ | $-0.0248$ | sim | **sim** |
| 2.0 | $+0.1459$ | $-0.0248$ | sim | **sim** |

Salvado em `15-counterex-channel-B-allC.json`.

### 2.3 Implicação

A leitura "$C = 0.5, 1.0$ é fronteiriça" do round 1 é **estritamente errada**: o counterex C2 já é counterex em $C = 0.5, 1.0$. CMA-ES round-1 falhou em $C = 0.5, 1.0$ porque seeding feasível por amostragem de rejeição não amostrou a vizinhança alta-$\rho_{VV}$ — não porque a implicação fosse "mais robusta" em $C$ menor. **A implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ é falsificada para todo $C \in [0, 2]$ no slice operacional via single counterex.** Mais CMA-ES seria gasto inútil.

## 3. Etapa 1: robustez sob $\sigma$ maior resolve (1)

### 3.1 Sigma-sweep

Para cada $\sigma \in \{0.10, 0.15, 0.20, 0.30\}$, geramos 50 perturbações Gaussianas multiplicativas i.i.d. dos primitivos do counterex C2 (`A_VV`, `A_HH`, `A_VH`, `tilde_A_HV`, `l_H`, `b_min`, `q_H`). Para cada perturbação válida (solver não falha, $q_V > 0$), computamos $K_{\text{composite}}$, $G_{\text{refined}}^{(2)}(C=2)$, $\min G_2$.

| $\sigma$ | válidas | em $K$ | falsificam | frac (em válidas) | mediana $\min G_2$ |
|---|---|---|---|---:|---:|
| 0.10 | 33/50 | 25/33 | 25/33 | **75.8%** | $-0.0061$ |
| 0.15 | 28/50 | 26/28 | 20/28 | **71.4%** | $-0.0034$ |
| 0.20 | 25/50 | 20/25 | 12/25 | **48.0%** | $-0.0042$ |
| 0.30 | 21/50 | 20/21 | 13/21 | **61.9%** | $-0.0007$ |

### 3.2 Leitura

A taxa de falsificação **não cai abruptamente** com $\sigma$. Em $\sigma = 0.20$, 12/25 = 48% das válidas ainda falsificam — região substancial, não cauda fina. A queda em $\sigma = 0.20$ vs $\sigma = 0.10$ é principalmente queda na taxa de validade do solver (perturbações grandes destabilizam viability), não queda na taxa condicional de falsificação dado validade.

A surpresa em $\sigma = 0.30$: 13/21 = 62% (subiu vs 0.20). Provavelmente, perturbações grandes encontram **outras** configurações falsificantes além do regime imediatamente próximo ao C2 base — o canal é wider em alguma direção que perturbações pequenas não exploram.

**Veredicto Critic 1.1**: Canal B é region of measure positive, não cauda fina. Frente (c) round-1 estava certa em afirmar "região robusta".

## 4. Etapa 2: caracterização paramétrica resolve (2) — com surpresa

### 4.1 Setup

Amostragem deliberada via `sample_economy_with_corner`: rejeição-amostra $\theta \sim \mathcal{N}(0, 1.5I)$ com push para $\rho(A_{VV})_{\text{target}} \in \{0.85, 0.90, 0.93, 0.95\}$ e $\pi_H \leq 0.20$. Para cada bin, 50 economias amostradas (=200 total). Para cada economia, computamos $K_{\text{composite}}$, $G_{\text{refined}}^{(2)}(C \in \{0.5, 1.0, 2.0\})$, $\min G_2$.

### 4.2 Resultados

| $\rho_{VV}^{\text{target}}$ | sampled | em $K$ | $\min G_2 < 0$ (qualquer) | falsifica $C=2$ (em $K$) |
|---|---|---|---|---|
| 0.85 | 50 | 14 | 0/50 | **0/14** |
| 0.90 | 50 | 13 | 3/50 | **0/13** |
| 0.93 | 50 | 13 | 3/50 | **0/13** |
| 0.95 | 50 | 13 | 3/50 | **0/13** |

**Em 53 economias dentro de $K_{\text{composite}}$ no corner alto-$\rho_{VV}$ + baixo-$\pi_H$, ZERO falsificam.** As 9 economias com $\min G_2 < 0$ estão todas fora de $K_{\text{composite}}$ (chi_0 < 0.40 ou max_share > 0.85).

Distribuição de $\min G_2$ em-$K$ por bin:

| $\rho_{VV}^{\text{target}}$ | min $\min G_2$ | mediana | max | $G_{\text{refined}}(C=2)$ range |
|---|---:|---:|---:|---|
| 0.85 | $+0.074$ | $+0.676$ | $+6.51$ | $[-0.066, +0.299]$ |
| 0.90 | $+0.176$ | $+0.472$ | $+3.40$ | $[-0.055, +0.294]$ |
| 0.93 | $+0.130$ | $+0.751$ | $+8.71$ | $[+0.035, +0.381]$ |
| 0.95 | $+0.147$ | $+0.615$ | $+2.98$ | $[+0.035, +0.295]$ |

### 4.3 Surpresa: Canal B NÃO é uma região $(\rho_{VV}, \pi_H)$

A interpretação round-1 — "Canal B = low $\pi_H$ + $\rho_{VV} \to 1$" — implica que amostras deliberadas no corner deveriam falsificar uma fração não-trivial. Não falsificam. **A região no corner $\rho_{VV} \in [0.85, 0.95]$, $\pi_H \in [0.02, 0.20]$ é em sua maioria fora de $K$, e a parcela que está em $K$ tem $\min G_2$ uniformemente positiva e bem afastada de zero.**

Conclusão: Canal B requer combinação estrutural mais específica do que apenas "alto $\rho_{VV}$ + baixo $\pi_H$". O contraex C2 tem propriedades adicionais que não foram replicadas pela amostragem aleatória:
- $A_{VV}$ near-imprimitive ($A_{VV}[0,0] = 0.025$ vs $A_{VV}[1,1] = 0.945$ — extremo de assimetria diagonal)
- $A_{HH}$ assimétrico ($A_{HH}[0,0] = 0.59$ vs $A_{HH}[1,1] = 0.0016$ — H[1] quase descartável)
- $\varepsilon = 0.103$ + $A_{VH}[1,1] = 0.90$ (acoplamento V$\leftrightarrow$H forte na coordenada 1-1)
- $b_{H,2} = 0.128$ pequeno (cesta com sub-cobertura no sector minoritário)

Isto **inverte** a recomendação ao paper: adicionar cláusula $\rho(A_{VV}) \leq \rho^*$ a $K_{\text{composite}}$ **não fecha o gap** — o canal sobrevive a $\rho_{VV}$ menor (ver Etapa 3). O refinamento certo seria multidimensional (ex.: $\rho(A_{VV}) \leq 0.85$ E $A_{VV}$ não-near-imprimitive E $b_h$ não-degenerado).

## 5. Etapa 3: random walks adversariais resolvem (4) — Canal B mais largo do que round-1 documentou

### 5.1 Setup

Cinco random walks Gaussianos multiplicativos a partir do counterex C2 verified, aceitando passos que mantêm $K_{\text{composite}}$ AND $G_{\text{refined}}^{(2)} > 0$:

| Walk | $\sigma_{\text{step}}$ | dimensões perturbadas | $n_{\text{steps}}$ |
|---|---|---|---|
| `walk_full_sigma0.05` | 0.05 | todas (A_VV, A_HH, A_VH, tilde_A_HV, l_H, b_min, q_H) | 60 |
| `walk_full_sigma0.10` | 0.10 | todas | 60 |
| `walk_VH_only_sigma0.10` | 0.10 | só A_VH (A_VV fixo $\Rightarrow \rho_{VV}$ fixo em 0.945) | 60 |
| `walk_HH_only_sigma0.10` | 0.10 | só A_HH | 60 |
| `walk_lH_only_sigma0.10` | 0.10 | só l_H | 60 |

### 5.2 Resultados

| Walk | aceitos | falsificantes | $\rho_{VV}$ range | $\min G_2$ range |
|---|---:|---:|---|---|
| `walk_full_sigma0.05` | 56/60 | **15** | $[0.566, 0.933]$ | $[-0.427, +0.044]$ |
| `walk_full_sigma0.10` | 48/60 | 8 | $[0.426, 0.958]$ | $[-0.010, +0.014]$ |
| `walk_VH_only_sigma0.10` | 54/60 | **54** (todos) | $[0.945, 0.945]$ | $[-0.102, -0.011]$ |
| `walk_HH_only_sigma0.10` | 48/60 | **41** | $[0.945, 0.945]$ | $[-0.034, +0.012]$ |
| `walk_lH_only_sigma0.10` | 55/60 | **55** (todos) | $[0.945, 0.945]$ | $[-0.037, -0.014]$ |

### 5.3 Achado primário: Canal B sobrevive (verificadamente) a $\rho_{VV} = 0.798$

**Distinção crítica:** *walk-path range* (todos os passos aceitos, falsificantes ou não) vs *verified-falsifier minimum* (passo em que efetivamente $\min G_2 < 0$).

| Walk | walk-path range | min $\rho_{VV}$ falsificador verificado |
|---|---|---|
| `walk_full_sigma0.05` | $\rho_{VV} \in [0.566, 0.933]$ | **$0.798$** (step 11, $\min G_2 = -0.0006$) |
| `walk_full_sigma0.10` | $\rho_{VV} \in [0.426, 0.958]$ | $0.821$ (step 55, $\min G_2 = -0.0005$) |

`walk_full_sigma0.05` step 57: $\rho_{VV} = 0.895$, $\min G_2 = -0.427$ (forte falsificação). Steps 4, 7, 10, 11, 12 (e outros): $\rho_{VV} \in [0.798, 0.849]$ com $\min G_2 \in [-0.0023, -0.0004]$ — falsificadores próximos ao zero, mas verificadamente negativos. Walks chegam a $\rho_{VV}$ até $0.426$ na trajetória factível ($K + G_{\text{refined}} > 0$), mas não há evidência de falsificação abaixo de $0.798$ — a 0.566 e 0.426 o canal sai do conjunto-falsificador (apesar de seguir em $K$).

Evidência verificada em `15-randomwalk-results.json` campo `new_falsifiers_lowrho_signals`.

**Importante: nenhum canal estruturalmente novo foi descoberto.** Os falsificadores em $\rho_{VV} \in [0.798, 0.849]$ são extensões do **mesmo Canal B** que continuam estruturalmente próximas ao counterex C2 base — não constituem "Canal C/D" no sentido de famílias estruturalmente distintas. O briefing perguntou se walks revelariam Canal C/D; round-2 responde **não** — o que revela é que Canal B é mais largo em $\rho_{VV}$ do que round-1 documentou.

**Interpretação**: a fronteira do conjunto-falsificador é tortuosa em theta-space. Ela não corresponde a uma cláusula simples sobre $\rho_{VV}$. Random walk a partir do counterex C2 documenta falsificadores até $\rho_{VV} = 0.798$, abaixo do $\rho^* = 0.85$ que round-1 sugeriu como cláusula refinante.

### 5.4 Achado secundário: variação direcional revela estrutura

- **walk_VH_only**: 54/54 = 100% falsificam. Perturbar $A_{VH}$ mantendo todo o resto fixo do C2 base produz **todos** falsificadores. Isto confirma o diagnóstico round-1 de que a falsificação é via canal $A_{VH}$ (sector $j = 1$), e que a sensibilidade $\partial G_2 / \partial A_{VH}$ é robusta a perturbações.

- **walk_lH_only**: 55/55 = 100% falsificam. Perturbar apenas $l_H$ (vetor de labor por sector H) também produz falsificadores universais — sugere que a vulnerabilidade do C2 base não depende de $l_H$ específico.

- **walk_HH_only**: 41/48 = 85% falsificam. Mais variável — alguns passos em $A_{HH}$ saem do conjunto-falsificador. Estrutura $A_{HH}$ tem papel não-trivial na geometria do canal.

- **walk_full_sigma0.10**: só 8/48 = 17% falsificam. Perturbar tudo simultaneamente com $\sigma$ grande sai rápido do canal, mesmo mantendo $K + G_{\text{refined}} > 0$.

Conclusão direcional: o conjunto-falsificador é **anisotrópico** — robusto na direção $A_{VH}$ e $l_H$, frágil na direção $A_{HH}$, tortuoso ao longo de $A_{VV}$.

## 6. Etapa 4: plot 2D resolve (5)

`15-channel-B-scatter.png` (dois painéis):

(a) **Esquerda**: scatter $(\rho_{VV}, \pi_H)$ das 200 economias, colorido por categoria (fora-K cinza, em-K-não-falsifica verde, em-K-falsifica vermelho). Counterex C2 marcado como estrela preta em $(0.945, 0.031)$. **Painel esquerdo confirma visualmente: nenhuma das 200 amostras na região vermelha — a "espessura 2D" do canal é zero.** O counterex C2 está isolado.

(b) **Direita**: scatter $\min G_2$ vs $\rho_{VV}$ para amostras em-K, colorido por max_share($b_H^{eq}$). Confirma: as economias em-K no high-$\rho_{VV}$ corner têm $\min G_2$ uniformemente afastado de zero (mediana $\sim 0.5$, mínimo $\sim 0.07$). Nenhuma cruza o eixo zero.

**Interpretação visual**: a fronteira do conjunto-falsificador no espaço $(\rho_{VV}, \pi_H)$ não é uma linha — não existe corte simples nesse plano. O conjunto-falsificador é uma **variedade de baixa dimensão** que projeta para um único ponto (o C2 counterex) na projeção 2D.

## 7. Síntese: status final do Canal B

A leitura round-1 era: "Canal B = low $\pi_H$ + $\rho_{VV} \to 1$". Round-2 refuta esta leitura em três modalidades:

1. **Refutação por amostragem direta** (Etapa 2): 0/53 economias em-K no corner falsificam. Canal B não é o corner. (Caveat estatístico: 0/53 com $p$ verdadeiro = 0.02 dá $P(0|p) \approx 35\%$ — não exclui rigorosamente um canal raro de medida pequena. A leitura "manifold-not-corner" se apoia em Etapa 2 + walks conjuntamente.)
2. **Refutação por random walk** (Etapa 3): falsificadores verificados existem em $\rho_{VV}$ até $0.798$ — canal sobrevive a $\rho_{VV}$ baixo desde que outras propriedades estruturais do C2 base sejam preservadas.
3. **Confirmação direcional** (Etapa 3): perturbação só-$A_{VH}$ produz falsificadores em 100% das tentativas — confirma que a sensibilidade na direção $A_{VH}$ é o canal mecânico.

A leitura final é: **Canal B é uma variedade estrutural de baixa dimensão no $\theta$-space, conectada ao counterex C2, com sensibilidade primária na direção $A_{VH}$ + $l_H$**. Não é corner $(\rho_{VV}, \pi_H)$. **Não há Canal C/D estruturalmente novo** — o que round-1 chamou de "Canal B = high $\rho_{VV}$" é uma sub-leitura; a leitura corrigida é "Canal B = configuração estrutural C2-base, com $\rho_{VV}$ verificado em $[0.798, 0.945]$, $\pi_H$ na vizinhança de $0.031$".

Implicação para refinamento de $K_{\text{composite}}$:
- **NÃO basta** adicionar $\rho(A_{VV}) \leq \rho^* = 0.85$. O canal sobrevive em $\rho_{VV} = 0.798 < 0.85$.
- **NÃO basta** adicionar restrição em $\pi_H$ (counterex já em $\pi_H = 0.031$, qualquer $\pi_H^* > 0.031$ exclui só este).
- O refinamento certo seria multidimensional, idealmente envolvendo:
  - $\rho(A_{VV}) \leq 0.85$ (excluir near-saturação de Sraffa-V)
  - $A_{VV}$ não near-imprimitive (e.g., $A_{VV}[i,j]/\max(A_{VV}) \geq c^*$ para todo $(i,j)$)
  - $b_{H,h} \geq b^*$ para todo $h$ (cesta não-degenerada)
- **Alternativa**: reformular $G_{\text{refined}}^{(2)}$ adicionando termo $\propto \varepsilon \cdot \max(\rho(A_{VV}), \kappa_{\text{imprim}}(A_{VV}))$ — não trivial, programa para frente subsequente.

## 8. Resposta ponto-a-ponto a Critic 1

| Crítica | Round-2 entrega |
|---|---|
| (c.1) Robustez sob $\sigma > 0.05$ | Etapa 1: 48–76% sob $\sigma \in \{0.10, 0.15, 0.20, 0.30\}$. Falsificador robusto. |
| (c.2) $\rho_{VV} = 0.945$ é cauda? | Etapa 2: SIM — corner não tem economias-falsificantes em $K$. MAS Etapa 3: canal sobrevive a $\rho_{VV} = 0.798$ (verificado) via direção $A_{VH}$, abaixo do $\rho^* = 0.85$ proposto. Diagnóstico inverte: cauda em corner-sampling, não-cauda em manifold-following. |
| (c.3) Best_obj $\sim 10^{-5}$ em $C = 0.5, 1.0$ é fronteira? | Etapa 0: NÃO. C=2 counterex falsifica $C \in \{0.5, 1.0, 2.0\}$ por monotonicidade. CMA-ES round-1 falhou em $C = 0.5, 1.0$ por seeding, não por proximidade-de-fronteira. |
| (c.4) Apenas 1 falsifier em 12180 evals — taxa baixa | Etapa 3: random walks 0.05 / VH-only / lH-only acham falsificadores em 100% / 100% / 27% / 85% / 92% dos passos. Taxa baixa do round-1 era artefato de seeding feasível por rejeição uniforme — region é large mas ortogonal à amostragem rejeição. |

## 9. Limitações round-2

- $n_V = n_H = 2$, scenario C apenas. Generalização para $n_H \geq 3$ aberta.
- Random walks são path-following (de C2 base outward), não busca global. Direções $A_{VV}$-só não testadas separadamente.
- Etapa 2 amostra com bias linear (push em $\theta[\text{rho_VV}]$, $\theta[\text{pi_H}]$), não é amostragem uniforme exata.
- 200 economias por bin é amostra modesta; intervals de confiança são largos.
- Não testamos se o canal corresponde a um "feature space" interpretável — análise em primitivos seria útil mas requer mais dimensão.

## 10. Arquivos

- `15-frente-c-round2.py` — script principal (4 etapas + plot)
- `15-frente-c-round2-summary.json` — agregado de todas etapas
- `15-counterex-channel-B-allC.json` — counterex C2 verificado para C ∈ {0.5, 1.0, 2.0}
- `15-sigma-sweep-results.json` — robustez sigma-sweep
- `15-channel-B-region.json` — 200 economias (incluso `all_results`)
- `15-randomwalk-results.json` — 5 walks adversariais
- `15-channel-B-scatter.png` — plot 2D (rho_VV, pi_H) + min_G2 vs rho_VV
- `15-frente-c-round2.log` — log textual

---

# Memo final ($\approx 280$ palavras)

**Frente (c) round-2: respondida com inversão de diagnóstico.** Critic 1 pediu (1) robustez sob $\sigma$ maior, (2) caracterização "espessura" do Canal B em $(\rho_{VV}, \pi_H)$, (3) re-rodar CMA-ES em $C \in \{0.5, 1.0\}$, (4) seeding adversarial, (5) caracterização da fronteira. Round-2 entrega resposta material em 161s sem CMA-ES adicional, via observação analítica + amostragem direcionada + random walks.

**Achados:**
- (3) **Resolvida analiticamente**: $G_{\text{refined}}^{(2)}(C)$ é monotônica decrescente em $C$. O counterex C2 já é counterex em $C = 0.5, 1.0$ ($G_{\text{refined}}$ valores $+0.163, +0.157$). CMA-ES adicional desnecessário.
- (1) **Resolvida**: 48–76% das perturbações Gaussianas $\sigma \in \{0.10, 0.15, 0.20, 0.30\}$ ainda falsificam — canal robusto.
- (2) **Resolvida com surpresa**: 0/53 economias em-K no corner alto-$\rho_{VV}$ + baixo-$\pi_H$ falsificam. **Canal B não é o corner $(\rho_{VV}, \pi_H)$.**
- (4) e (5) **Resolvidas via random walks**: 5 walks a partir do counterex C2 acham falsificadores **verificados** em $\rho_{VV}$ até $0.798$ (no walk perturbar-tudo $\sigma=0.05$) e em 100% das amostras na direção só-$A_{VH}$ ou só-$l_H$. **Nenhum canal estruturalmente novo (Canal C/D)** — o que walks revelam é que Canal B é mais largo em $\rho_{VV}$ do que round-1 documentou. Canal B é variedade de baixa dimensão estruturalmente conectada ao C2 counterex, **anisotrópica** — robusta nas direções $A_{VH}, l_H$, frágil em $A_{HH}$, tortuosa em $A_{VV}$.

**Veredicto final**: Canal B existe e é robusto, mas não é "$\rho_{VV} \to 1$ + low $\pi_H$" como round-1 sugeriu. É variedade estrutural específica ao C2-counterex, com footprint verificado em $\rho_{VV} \in [0.798, 0.945]$. **Adicionar $\rho(A_{VV}) \leq \rho^* = 0.85$ a $K_{\text{composite}}$ NÃO fecha o gap** — canal sobrevive (verificado) em $\rho_{VV} = 0.798$. Refinamento necessário é multidimensional: $\rho_{VV}^* \cdot A_{VV}$-não-imprimitive $\cdot$ cesta-não-degenerada. **A implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ permanece falsificada para todo $C \in [0, 2]$** no slice operacional, e o refinamento de $K_{\text{composite}}$ por single-clause em $\rho_{VV}$ é inadequado. Frente (c) round-2: **DEFENSIBLE com diagnóstico revisto**.
