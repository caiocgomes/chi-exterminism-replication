# RELATORIO — adversarial (round 5)

Data: 2026-08-16. Autor: adversarial. Escopo: (1) fragilidades do round 4 por claim (com file:line); (2) auditoria das violações reportadas pelas frentes; (3) fragilidade estrutural de cada claim independente de violação. Nenhuma violação foi reportada pelas frentes até o fechamento deste relatório; a seção (2) registra a auditoria prévia dos solvers das frentes e a régua de adjudicação.

Artefatos de verificação independente deste relatório (todos no bloco canônico F0, `25-round4-F0-dictionary.py::solve_wa_convB`):
- `adversarial_probes.py` + `adversarial_probes_results.json` (seed 20260816): P1 reconstrução do corner da violação histórica; P2 censo re-run seed novo; P3 sharpness re-run seed novo; P4 sonda imprimitiva cíclica; P5/P6/P7 agregados D2/Delta/ghost.
- `historical_falsifiers_probe.py` + `historical_falsifiers_probe_results.json`: re-execução PONTO-A-PONTO dos falsificadores históricos no sistema canônico.
- `piH_zero_probe.py` + `piH_zero_probe_results.json`: região $\pi_H \to 0$ (o registro $-$0.019 do paper, nunca amostrado pelo round 4) — **cobertura da PROJEÇÃO $\pi_H$ sobre o suporte do sampler do round 4** (alpha_H $\geq 0.2$, A_VH $\leq 0.6$); a conjunção 3D (alpha_H pequeno $\wedge$ A_VH alto) não é coberta e contém o violador F07 (seção 2.2).
- `verify_F07.py` + `verify_F07_results.json`: verificação independente do F07 pela régua completa (FD central própria em 4 h's, cesta operacional por FD direto, gates, vizinhança com seed próprio) — CONFIRMADA.
- `corner_reconstruction_search.py` + `corner_reconstruction_results.json` (seed 20260818): busca genética do corner do registro $-$4.5$\times10^{-5}$ no canônico (max\_share $\geq 0.97$, chi0 $\leq 0.02$, eps = 0.193): 3.105 economias de corner avaliadas, **0 violações**, mínimo chidot $+7.6\times10^{-4}$ FD-verificado.

Veredito de balanço: **nenhum claim do round 4 foi quebrado** por esta auditoria; todos sobrevivem com qualificações de escopo. Duas lacunas de escopo não declaradas foram encontradas (direção $\pi_\VV$ da Q8 do paper; região $\pi_\HH \approx 0.02$ do registro degenerado $-$0.019 do paper) — ambas testadas por mim sem violação até o orçamento gasto, mas com cobertura que precisa constar nos claims.

---

## (1) Fragilidades do round 4 por claim

### C1 — Censo: 3.000 economias, 1.264 equilíbrios, 0 violações

Evidência confere com o JSON (`27-round4-F2-census-results.json`: counts K 495 / nonK 769; `accepted_econ` 3000; violações 0/0/0 nos dois buckets; `margins_K.ratio_defl_over_pos` em $[-0.487, -0.119]$ — bate com o "[0.12, 0.49]" do md em `27-round4-F2-census.md:24`). Gate A0 e multiplicador operacional conferem (`27-round4-F2-census.md:16,22` vs JSON `worst_relerr 4.37e-9`, `operational_multiplier_worst 3.37e-9`).

**Fragilidades:**

- **(F1) Morte do censo.** 1.264/9.000 tentativas econ$\times\varepsilon$ = 14% viáveis. Os claims vivem sobre o conjunto viável, e a cobertura dele não é caracterizada: o filtro de viabilidade pode excluir sistematicamente a região de violação (coord T1). A causa de morte por (economia, eps) é o trabalho certo do atk-amostral (que instrumentou o solver com teste diferencial — ver seção 2).
- **(F2) Rótulo "accepted" enganoso, não bug.** `27-round4-F2-census.py:294` incrementa `accepted` incondicionalmente por economia processada, não por economia viável; `accepted_econ = 3000` significa "3.000 economias processadas", o que é exatamente o que o md diz ("3.000 economias"). Sem viés, mas o nome sugere seleção que não houve.
- **(F3) Gate mais fraco que o claim.** O gate do script (`27-round4-F2-census.py:320-324`) exige $K.n \geq 300$ e zero violações **em K**; violações fora de K são contadas mas não gateadas. O headline "0 violações dentro E fora de K" depende de leitura manual do JSON.
- **(F4) Q8 testada é metade da Q8 do paper.** O paper define Q8 como $\partial\chi/\partial\pi_\HH > 0$ **e** $\partial\chi/\partial\pi_\VV < 0$ sob cesta endógena $\bm{b}_\HH(\pi_\HH, \pi_\VV)$ (`paper-en-part1.tex:55`), e a cesta operacional do paper tem canal $\pi_\VV$ (`paper-en-part1.tex:709-711`, eq:bH-endogenousus). O sistema canônico do round 4 usa $\pi_\VV \equiv 0$ (`25-round4-F0-conventions.md:11`). Todas as derivadas fechadas e todos os censos do round 4 são na direção $\pi_\HH$ com $\pi_\VV = 0$ **congelado**. "Zero violações de Q8" = "zero violações de $\partial\chi/\partial\pi_\HH$ no slice $\pi_\VV = 0$". A direção $\partial\chi/\partial\pi_\VV < 0$ não tem UMA avaliação sequer no sistema canônico.
- **(F5) Cobertura do sampler.** `f0.sample_economy` (`25-round4-F0-dictionary.py:290-309`) tem $\pi_H \in [0.05, 0.9]$, $A_{VH} \in [0.05, 0.5]$ (a manifold histórica do Canal A tem $A_{VH} \sim 1.5$ — inalcançável), matrizes positivas (nunca imprimitivas nem redutíveis). Regiões fora do suporte só são cobertas pela sonda C2, e nem C2 cobre tudo (ver C2-F3/F4/F5).

**Verificação adversarial:** re-run com seed independente (20260816), 600 economias: 263 equilíbrios (K 115 / nonK 148), **0 violações**, $D_2^{min} = 0.26$, margem mínima de Lemma B 0.67. C1 sobrevive.

### C2 — Sonda de sharpness: 30k/2.535/0 + refinamento em $+1.1\times10^{-6}$

Evidência confere (`28-round4-F2b-sharpness-results.json`: n_viable 2535; viol 0/0/0; `refined_min_chidot` 1.123e-6; chi0 min 0.00606; max_share max 0.9989).

**Fragilidades:**

- **(F1) "Estaciona" é overclaim.** O refinamento é descida aleatória multiplicativa (20 candidatos $\times$ 200 passos, $\sigma = 0.08$, `28-round4-F2b-sharpness.py:156-175`) sobre ~24 dimensões — 4.000 avaliações. "Estaciona" deveria ser "mínimo encontrado". Coord T6 cobre (CMA-ES é o falsificador adequado).
- **(F2) Corner "Canal B" é mislabel: é diagonal-dominante, não imprimitivo.** `28-round4-F2b-sharpness.py:52-58` constrói $A_{VV} = \mathrm{diag}(\text{pequenos}) + a_{22} = \rho_t$ — near-**reducible**, não near-**imprimitive**. O caso imprimitivo (cíclico/permutação) nunca foi amostrado pelo round 4, e é justamente o caso em que a hipótese estrutural de F3 (§3, "sob $A_{VV}$ acíclica de índice $k$, $R_V$ é polinômio de grau $< k$", `29-round4-F3-lemmaB.md:47`) se aplica. **Sonda adversarial própria (P4)**: 6.000 amostras com $A_{VV} = \rho P$ cíclica ($\rho \in [0.85, 0.99]$, 2- e 3-ciclos, cesta concentrada), só 60 viáveis no canônico (a região é majoritariamente morta — achado em si), e entre as viáveis: **0 violações**, margem mínima 0.397, composite até 0.97, $\Delta > 0$ sempre. Round 4 sobrevive; o rótulo do corner precisa correção.
- **(F3) Região $\pi_H \approx 0.02$ nunca amostrada; minha cobertura era de projeção.** O corner sampler tem $\pi_H \in [0.3, 0.95]$ (`28-round4-F2b-sharpness.py:85-86`); o censo tem $\pi_H \geq 0.05$. O paper documenta a violação degenerada $\partial\chi/\partial\pi_\HH = -0.019$ em $\pi_\HH \approx 0.021$, $\chi_0 = 0.322$, max\_share 0.980 (`paper-en-part2.tex:382,693`) — fora do alcance dos dois samplers. O md 27:31 ("o corner inteiro foi varrido... e não existe violação") refere-se ao registro $-4.5\times10^{-5}$ ($\pi_H = 0.622$), não a este. **Sonda adversarial própria (`piH_zero_probe.py`)**: 6.000 amostras $\times$ 2 cestas (linear e operacional), $\pi_H \in [0.005, 0.1]$ em corners concentrados: 3.564 equilíbrios viáveis, **0 violações**, chidot mínimo +0.0144. **CORREÇÃO DE ESCOPO (2026-08-18, ver seção 2.2)**: a sonda herdou o suporte do sampler — alpha_H $\in [0.2, 1.5]$, A_VH $\leq 0.6$. A conjunção com alpha_H $\sim 0.01$ e A_VH $\sim 0.7$ não foi amostrada e contém o violador verificado F07 ($\pi_H = 0.0785$, alpha_H = 0.0112, A_VH = 0.697, max\_share 0.920, eps = 0.1). O registro correto é "projeção $\pi_H$ limpa sobre o suporte do sampler", não "região limpa".
- **(F4) Canal A fora do sampler; evidência pontual agora existe.** O falsificador histórico $-2.31$ (economia `near_miss_C_2x2.json`, `best_obj = -2.308`) tem $A_{VH}[0,0] = 1.496$ — inalcançável pelo sampler. **Re-execução ponto-a-ponto no canônico** (minha): chidot $= +7.03\times10^{-4}$ em $\varepsilon = 0.193$, idêntico via FD em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$; positivo em todo $\varepsilon \in [0.1, 0.3]$ e todo $\pi_H \in [0.05, 0.98]$; $D_2 > 0$, $\Delta > 0$. O artefato $-2.31$ está confirmado em nível pontual (não só por sweep). A economia vive na fronteira espectral (composite $= 1.0$ a 4 casas) — a faixa que a bissecção V do solver nunca explora por construção (`25-round4-F0-dictionary.py:119`, `hi = r_V_min(1-1e-9)`) — e mesmo lá não viola.
- **(F5) O registro $-4.5\times10^{-5}$: economia perdida, claim em nível de corner — agora reforçado por busca dirigida (P8).** As matrizes da economia da violação $-4.5\times10^{-5}$ (`revalidate_K_summary.json`) NÃO foram salvas (só agregados: max\_share 0.9902, chi0 0.00996, eps 0.193, pi_H 0.622, r_V 1.523); `quick_stress_summary.json` (deletado, recuperado do git) contém apenas agregados de stress com `baseline_dchi = -2.65` (família do artefato F1). A reprodução ponto-a-ponto é impossível com os artefatos atuais. P1 (4.000 amostras i.i.d., filtro estrito) era subdimensionado: sob amostragem direta o evento conjunto (max\_share $\geq 0.97$ E chi0 $\leq 0.02$) é raro (P8 Stage B: 768 viáveis em 10.000, 0 no corner). P8 resolve com busca genética (Stage A): a região é **alcançável** no canônico (pi_H varre $[0.23, 0.95]$, cobrindo o 0.622 histórico; chi0 varre $[0.002, 0.02]$, cobrindo o 0.00996 histórico) e **3.105 economias de corner avaliadas: 0 violações** de Lemma A/B/Q8; mínimo chidot $+7.6\times10^{-4}$ (FD-verificado idêntico em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$, $D_2^{min} = 2.15$, $\Delta < 0$ nunca, margem mínima 0.053) — profundidade no corner maior que a do registro histórico (chi0 até $9.5\times10^{-4}$, max\_share até 0.9977) sem violação. O md 27:31 deveria dizer "não encontramos no corner, com orçamento 30k + 4k + busca dirigida de 3.105 pontos de corner" e não "não existe": a cobertura do conjunto viável perto do corner continua sem caracterização formal (morte do censo), mas a região específica do artefato agora tem evidência dirigida, não só sweep.
- **(F6) Record refinado é $\chi_0 \approx 10^{-4}$ com margem 4 ordens menor que o censo.** Verifiquei o record: chidot $+1.123\times10^{-6}$ FD-verificado identicamente em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$ (margem numérica real, não ruído); economia passa o gate de não-degeneração (share mínima de quantidade 5.4% em H — não é ghost). Mas em $\chi_0 = 8.9\times10^{-5}$, Q8 cola em Lemma A ($\dot\chi \approx \dot\Sigma_V/\Sigma_H$); o sinal de Q8 na borda $\chi_0 \to 0$ é decidido por Lemma A, que não tem prova. Coord T4/T15.

**Verificação adversarial:** re-run 10k amostras, seed novo: 884 viáveis, **0 violações**, chidot mínimo 0.0212, $D_2^{min} = 0.236$. C2 sobrevive.

### C3 — Lemma B($\varepsilon$) provado para $n_V = 1$ (mod $D_2 > 0$)

**A álgebra do caso $n_V = 1$ confere** (verificação à mão): com $e, z'$ colineares o determinante de troca é idêntico a zero e $\Delta = \varepsilon^2 P\, p_H G\,(y' - z')$ com fatores positivos, logo $\mathrm{sign}(\Delta) = \mathrm{sign}(1 - r_V a/(1-a))$, e $1 - r_V a/(1-a) \geq 0 \iff (1+r_V)\rho(A_{VV}) \leq 1$, que vale em equilíbrio pela existência do resolvente positivo. A identidade $p_H(\varepsilon m) = 1$ (F4 via D1) também confere.

**Fragilidades:**

- **(F1) A redução ($*$) é verificada numericamente, não provada.** "verificado contra o solver a $3.9\times10^{-15}$ — identidade algébrica exata" (`29-round4-F3-lemmaB.md:25`). Evidência fortíssima (máquina de precisão em milhares de pontos), mas o claim "PROVADO" apoia-se nela mais do que em prova simbólica. I-1 eu provei à mão (é exata, corolário da identidade-mestre); I-2/I-3 e ($*$) são candidatas naturais a sympy — fechar isso é trabalho do atk-simbolico (coord T12 cobre o dicionário, não a cadeia da redução).
- **(F2) $D_2 > 0$ é censo, não prova.** 600/600 (`26-round4-F1-results.json`), e em $n_V = 1$ o próprio md nota que $D_2/g = u_1 + \varepsilon(1+r_H)\det[(p_H S_B; A_{VH} S_B)](b, m)$ tem determinante de Gram de sinal indefinido (`29-round4-F3-lemmaB.md:45`) — alvo de F5, que **não existe**. O md é honesto ("modulo $D_2 > 0$"), mas o claim da equipe ("Lemma B PROVADO para $n_V=1$") não carrega a condição com o mesmo peso. Meus agregados: $D_2 > 0$ em todos os pontos (min 0.24), incluindo cíclicos e fronteira — consistente, mas continua sem prova estrutural.
- **(F3) "$\Rightarrow$ Q8 teorema no caso $n_V = 1$" é overclaim (`29-round4-F3-lemmaB.md:53`).** A linha exige Lemma B (mod $D_2$, F5) **e** Lemma A — e "Lemma A tem rotação $\equiv 0$ (F4 trivial)" é **afirmado, não demonstrado**; F4 não existe. No estado atual: Q8 em $n_V=1$ é condicional a $D_2 > 0$ (F5) $\wedge$ Lemma A (F4). A frase deveria ser "candidato a teorema".
- **(F4) Domínio da banda.** "vale automaticamente em todo equilíbrio" vale para $(1+r_V)\rho \leq 1$; em $\varepsilon \to 0$ o equilíbrio degenera ($p_V \to$ Perron). O claim é da banda; coord T8 já registra.

### C4 — $\Delta \geq 0$ (3.007/3.007), aberto para $n_V \geq 2$

Evidência confere (1.494 + 1.513 = 3.007; `Delta_negative_count` 0; termo de troca com 721 negativos em 1.494; margem mínima 0.373 no adversarial).

**Fragilidades:**

- **(F1) É o único elo 100% censitário da cadeia.** Tudo o mais tem estrutura (identidades exatas) ou prova parcial; $\Delta \geq 0$ em $n_V \geq 2$ é puramente amostral, sobre amostras de conveniência com cobertura não caracterizada, e o termo de troca (determinante de Gram) flutua de sinal — a margem está na compensação entre termos, não numa dominância estrutural. Uma violação $\Delta < 0$ com $|v\Delta/D_2| > \tilde T + \Omega_\eta$ derruba Lemma B em $n_V \geq 2$.
- **(F2) Mesmo seed nas duas execuções (555)**, samplers de conveniência; nenhuma re-execução multi-seed do censo de $\Delta$ existe no round 4. Meus agregados (P567, incl. cíclicos e composite até 0.9926): $\Delta < 0$ nunca observado, margem mínima 0.408.
- **(F3) A margem adversariais (0.373) é dominada por $\tilde T + \Omega_\eta$ (0.340 + 0.032); $v\Delta/D_2 = 1.1\times10^{-3}$.** Ou seja, $\Delta$ pode oscilar muito sem efeito — o risco real é $\Delta$ negativo **grande**; a amostra nunca viu (coord T9; a função-objetivo $\Delta$ ou $v\Delta/D_2$ é o falsificador certo).
- **(F4) Fronteira $(1+r_V)\rho \to 1$ e $n_V \geq 3$ subcobertas.** A bissecção V para em $r_V = r_V^{min}(1-10^{-9})$ (`25-round4-F0-dictionary.py:119`); a faixa final nunca é explorada. CANAL_A e CANAL_B_C20 moram nela (composite 0.953–1.000) e têm $\Delta > 0$ — evidência pontual a favor, mas não sistemática. Corners $n=2$; censo $\Delta$ em $n \in \{2,3\}$ sem decomposição por $n$.

### C5 — Dicionário efetivo D1-D7 exato

**Veredito: o claim "exato" é legítimo.** Verifiquei D6 e D7 à mão: D6 sai de D1 + $R_V - W_V = r_V R_V A_{VV} W_V$; D7 sai de F2 multiplicada por $q_H$. As 7 identidades são álgebra exata das equações do sistema — a validação numérica a $\leq 5.5\times10^{-13}$ (`25-round4-F0-dictionary-results.json`, 1.500 equilíbrios = 500 econ $\times$ 3 eps, bate com o md) é confirmatória, não constitutiva.

**Fragilidades:**

- **(F1) Escopo $\eta = 0$, banda, no equilíbrio — não declarado nos resumos.** D1-D7 valem aí; fora da banda ou com $\eta > 0$ não são afirmadas. Sem problema de conteúdo, só de declaração.
- **(F2) D6 é load-bearing** ($\Sigma_V = p_H W q_H$ é a ponte para Lemma A e para todo o dicionário de derivadas): se um atacante achar violação de D6 fora do domínio declarado, a cascata atinge C1/C2/C6 (coord T14).
- **(F3) Sem certificação simbólica das 7.** São algébricas — sympy deve fechá-las como provas (coord T12), e também I-1/I-2/I-3/(*) da redução C3-F1.

### C6 — Hipótese Q8-sem-K (banda)

**Veredito: hipótese razoável, evidência boa, mas é o claim com escopo mais frágil.**

- **(F1) "Sem K" $\neq$ "no cone positivo inteiro".** A evidência é a união de (amostra de conveniência + corners $n=2$ + regiões que eu testei: $\pi_H \to 0$, cíclicos, pontos históricos, fronteira espectral). "Não encontramos" é o registro correto; "não existe" exigiria cobertura provada do conjunto viável — e a morte do censo (14%) impede essa prova. O próprio md 27:33 é honesto ("hipótese de trabalho"), mas o resumo da equipe ("Q8 vale sem K no sistema canônico") não carrega a qualificação.
- **(F2) A cadeia tem dois elos futuros e um censitário**: Q8 $\Leftarrow$ $D_2 > 0$ (F5, inexistente) $\wedge$ $\Delta \geq 0$ (C4, censitário) $\wedge$ Lemma A (F4, inexistente). O record refinado ($+1.1\times10^{-6}$, fora de K) mostra que a margem real pode ser 4 ordens menor que o censo.
- **(F3) Q8 do paper é bidirecional; a direção $\pi_\VV$ não tem evidência nenhuma no canônico** (ver C1-F4). Se o round 5 achar violação em $\partial\chi/\partial\pi_\VV < 0$, ela não contradiz C1-C6 (que são $\pi_\VV = 0$), mas contradiz o teorema alvo do paper — e o canal $\pi_\VV \cdot \alpha_\VV \cdot (\Sigma_\VV/L_\HH)$ do paper (`paper-en-part1.tex:709-711`) é o mais promissor para isso (feedbacks por $\Sigma_\VV$ não estudados no canônico).

---

## (2) Auditoria das frentes

**Nenhuma violação reportada até o fechamento deste relatório** (dirs `busca/` e `amostral/` em andamento; `prova/` e `simbolico/` vazios). Auditoria prévia dos solvers:

| Frente | Verificação | Status |
|---|---|---|
| atk-busca (`30-r5-busca-solver.py`) | `solve_canonical` chama o bloco F0 (`f0.solve_wa_convB`, linha 161) — não reimplementa; audit residual F1-F6 escrito conforme as convenções F0 (F2 WA com $(1+r_H)$ no RHS, F1 sem fator) — confere com `25-round4-F0-conventions.md:9-10`; FD centrais em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$; gates: ghost ratio $> 10^{-3}$, $r > 10^{-6}$, resíduo $< 10^{-9}$; espaço de busca alcança $A_{VH} \sim 1.5$ e carrega os falsificadores históricos como constantes (CANAL_A == economia do $-2.31$, confirmado por mim contra `near_miss_C_2x2.json`) | **CONFORME** |
| atk-amostral (`lib_instrument.py`, `01-census-coverage.py`) | Cópia byte-a-byte com causa de morte + teste diferencial (2.000 economias, seed 777) — **rodei eu mesmo: 0 mismatches** | **CONFORME** |
| atk-prova, atk-simbolico | sem artefatos ainda | — |

**Régua de adjudicação que aplicarei a qualquer violação reportada** (alinhada ao coord, VEREDITO.md:9-16): (i) reproduzir no bloco F0; (ii) $\geq 2$ seeds; (iii) FD centrais em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$; (iv) economia não-degenerada (inclui shares de quantidade $> 10^{-3}$); (v) sinal estável entre detector fechado e FD. Série de artefatos a lembrar: $-2.31$, $+2.67$, $-4.5\times10^{-5}$ — desconfiar primeiro da convenção.

**Rótulos obrigatórios para violações das frentes:**
- Violação achada via `solve_wa_convB_piV` (canal $\pi_\VV$) é contra a Q8 **do paper**, não contra os claims do round 4 ($\pi_\VV = 0$) — rotular como tal; não entra no ledger C1-C6 sem re-execução no slice $\pi_\VV = 0$.
- "Não encontramos" vs "não existe": o segundo só se sustenta com orçamento + cobertura documentados (a lição do censo: 14% de viabilidade sem caracterização do complemento).

### 2.1 Primeira violação auditada (2026-08-18): $d\chi/d\pi_\VV > 0$ em 51/51 — CONFIRMADA, nível PAPER (G1)

**Status adjudicado pelo coord** (VEREDITO.md, log 2026-08-18): FINDING DE NÍVEL PAPER, consistente com a rotulação G1 deste relatório — os claims C1-C6 do round 4 (slice $\pi_\VV = 0$) não são tocados. Registrado como "não estabelecido" a favor do paper, não como teorema.

**Achado**: com a cesta operacional completa do paper (eq:bH-endogenousus, $\alpha_\VV = 1$), o sistema canônico WA dá $d\chi/d\pi_\VV > 0$ em 51/51 economias do atk-busca (`busca/piV-results.json`: canal_B_C20 + 50 rand, n2/n3; mínimo $+0.009$, máximo $+1.42$; passo pequeno concorda a $\leq 10^{-8}$). A segunda cláusula da Q8 do paper ($\partial\chi/\partial\pi_\VV < 0$, `paper-en-part1.tex:55`) é **falsa no canônico com a cesta do próprio paper**.

**Verificação independente (minha, régua completa):**
- **Implementação**: `solve_wa_convB_piV` (`30-r5-busca-solver.py:249+`) é cópia estrutural do ponto fixo externo do bloco F0, com a cesta estendida — auditei o loop externo (max\_outer 400, tol 1e-13): itera a circularidade $b_H \to q_H \to \Sigma_\VV \to b_H$; gate residual F1-F6 $\leq 10^{-9}$ escrito conforme as convenções F0 (F2 WA). NÃO é avaliação one-shot.
- **canal_B_C20 (eps 0.1)**: FD forward minha converge a $+0.06677$ em $h = 10^{-4}$ — bate com o record da frente ($0.06676$); FD central minha em $\pi_\VV = 0.1$: $+0.0833$ idêntico em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$.
- **Caso escalar $n=1$** (registro de teorema declarado do paper, `paper-en-part1.tex:857(i)`): censo meu, 10 economias escalares viáveis (FD central $h = 10^{-4}$, cesta operacional): **10/10 positivos**, $+0.016$ a $+1.48$, chi0 varrendo $[0.07, 0.76]$.
- **Não-degeneração**: chi0 dos 51 registros varre $[0.031, 0.99]$; $r_\VV$ varre $[0.009, 5.45]$ (inclui fronteira espectral, canal_B: $\rho(A_{\VV\VV}) \approx 0.99$); nenhum registro flagrado como ghost.

**Nota de severidade (a mais do que a adjudicação já registra)**: o status "(i) Scalar (theorem)" do paper (`paper-en-part1.tex:857`) é **internamente inconsistente com a própria equação de cesta** no regime canônico. O texto da prova afirma $\partial\chi/\partial\pi_\VV < 0$ via "direct reduction of $\mu_\VV$" e "without re-feeding $q_H$ along the same path" — mas a eq:bH-endogenousus tem o termo $\pi_\VV \cdot \alpha_\VV \cdot (\Sigma_\VV/L_H) \cdot \eta$ **positivo**, e no equilíbrio canônico $b_H$ realimenta $q_H$ (F5), que realimenta $\Sigma_\VV$ (via $A_{\VV\HH} q_H$): o "re-feeding" que o paper declara ausente está presente, e o canal negativo ($\mu_\VV$) não está no bloco. Ou seja: o reparo não é só "restringir Q8 ao slice $\pi_H$" — é reconciliar o texto do teorema com a equação da cesta (sinal do termo $\pi_\VV$ ou extensão de sistema com os canais da Parte III, $\tau_\VV^*$/$\mu_\VV$, fora do bloco). Registro próprio do paper já classifica Q8 como asserção "directional-political assertion of qualitatively different type" (`paper-en-part1.tex:864`, rem:eight-breaks-hierarchy) e "directional contradiction within the political space, not in the categorical apparatus" (`paper-en-part1.tex:813`) — a cláusula $\pi_\VV$ nunca teve status de teorema no aparato. (Citações verificadas pelo coord no ledger, 2026-08-18.)

### 2.2 Segunda violação auditada (2026-08-18): F07 — Lemma A + Q8 fora de K — CONFIRMADA (régua completa, verificação independente)

**Status**: adjudicado pelo coord como CONFIRMADO (primeira violação verificada de Lemma A e Q8 no sistema canônico WA, fora de K). Minha verificação independente concorda integralmente — e corretamente aponta que o ponto vive **fora do suporte de todos os samplers do round 4 e das minhas sondas** (o risco que C1-F1/C6-F1 deste relatório apontavam como a fronteira mais frágil dos "0 violações" foi realizado exatamente aí).

**Economia** (serializada integralmente em `amostral/06-negative-verification.json` — a lição do registro $-4.5\times10^{-5}$ foi aprendida): n = 2, eps = 0.1, $\rho(A_{VV}) = 0.181$ (regular, NÃO Canal B), A_VH[1,1] = 0.697 (acima do teto 0.6 de TODOS os samplers), alpha_H = 0.0112 (18x abaixo do piso 0.2), pi_H = 0.0785 (abaixo do piso 0.3 do corner), b_min concentrado (max\_share 0.920).

**Verificação independente minha (régua completa, `verify_F07.py`):**
- Equilíbrio canônico exato: residual 6.66e-16 (f0.solve_wa_convB, cesta linear).
- Formas fechadas: Sdot_V = $-3.953\times10^{-6}$ (Lemma A VIOLADO), Sdot_H = $-1.264\times10^{-4}$ (Lemma B vale), chidot = $-7.692\times10^{-7}$ (Q8 VIOLADO) — idênticas ao protocolo 06 da frente.
- **FD central própria** (meu driver e grid, não o helper do round 4), $h \in \{10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}\}$: Sdot_V e chidot idênticos a $10^{-9}$ rel, sinal estável nas 4 ordens de $h$.
- **Cesta operacional do paper (FD direto pelo solver, basket="operational")**: chidot = $-7.01\times10^{-7}$ idêntico em $h \in \{10^{-3}, 10^{-4}, 10^{-5}\}$ — a violação é do objeto Q8 do PRÓPRIO paper (mais forte que a transferência via multiplicador do F07 md, que também conferi: $\lambda_b = -9.9\times10^{-6}$, $1-\lambda_b = +1.0000$).
- Gates de não-degeneração: TODOS passam (r_V = 4.20, r_H = 3.25 > 1e-6; share mínima de quantidade 1.06% > 0.1%; chi0 = 0.0248 em (0,1); $\rho = 0.181$; b_min sem zeros; pi_H/alpha_H fora dos clips).
- Região gorda com **meu seed**: 200/200 vizinhos multiplicativos a sigma = 0.005 viáveis, 200/200 com chidot $< 0$ E Sdot_V $< 0$; pior vizinho chidot $-1.28\times10^{-6}$.
- K: in_K = false (max\_share 0.920 $> 0.85$; chi0 0.0248 $< 0.40$; composite 0.940).

**Estrutura do achado**: a violação é pequena em magnitude (chidot $\sim -8\times10^{-7}$ vs margem do censo em K $\sim 0.26$ e em nonK $\sim 0.02$) mas robusta: FD em 4 h's, vizinhança 100% violadora em duas sementes independentes, transferência operacional direta. Decomposição: chidot $\cdot \Sigma^2 =$ Sdot_V$\cdot\Sigma_H - \Sigma_V\cdot$Sdot_H $= -3.60\times10^{-6} + 2.92\times10^{-6} < 0$ — Lemma A falha (Sdot_V $< 0$) e o colchão de Lemma B (Sdot_H $< 0$, $\Sigma_H$ caindo) quase salva $\chi$, mas não o suficiente. O sinal quebra via canal de preço (epsilon$\cdot$A_HV), consistente com a memória de separação feedback/preço.

**Por que ninguém viu (cobertura, não sorte)**: alpha_H $< 0.2$ não existe em NENHUM sampler do round 4 (censo 27: alpha_H $\geq 0.2$, A_VH $\leq 0.5$, rho $\leq 0.6$; corners 28: pi_H $\geq 0.3$, alpha_H $\in [0.2, 1.5]$, A_VH $\leq 0.6$) — e minhas sondas P1-P8 herdaram esses suportes. O conjunto viável se estende para além do suporte dos samplers (morte do censo: 14%), e o violador mora nessa faixa invisível. A sequência do atk-amostral (sonda 04 $\rightarrow$ descida 05 sigma 0.08 $\rightarrow$ protocolo 06) atingiu a região por descida a partir do falsificador histórico C2.

**O que NÃO é tocado** (confiro item a item): teorema K-condicional (ponto fora de K); Lemma A algébrico em $\varepsilon = 0$ (ponto tem eps = 0.1); Lemma B (vale no ponto); teorema static-slice copositivity (objeto diferente); a segunda cláusula $\pi_\VV$ (objeto diferente, seção 2.1).

**Consequência para os claims do round 4** (registro corrigido): C1 e C2 como afirmações EXAUSTIVAS ("0 violações dentro E fora de K") estão FALSIFICADOS — valem apenas como cobertura da união dos suportes amostrados; C6 como universal está falsificada (existe equilíbrio canônico fora de K com chidot $< 0$); o registro correto de Q8 no canônico é "K-condicional (sobrevive) + falsa fora de K na região de alpha_H pequeno/A_VH alto". A Conjectura G fora de K fica mais fraca que o reportado pelo round 4 — e mais fraca do que minhas sondas sugeriam, porque a faixa invisível tinha exatamente esta forma.

---

## (3) Onde cada claim é mais frágil (independente de violação)

1. **C1**: a fronteira do filtro de viabilidade. O teste decisivo é o censo instrumentado do atk-amostral (morte por região) + CMA-ES no canônico (atk-busca) com função-objetivo chidot, não só $\dot\chi$ — minimizar também $v\Delta/D_2$ e $Sdot_V$ separadamente (Lemma A é o elo sem prova; coord T16). **Risco REALIZADO em 2026-08-18**: o violador F07 vive fora do suporte de todos os samplers (alpha_H $< 0.2$, A_VH $> 0.6$) — a morte do censo era o sintoma; a faixa invisível continha exatamente o primeiro violador verificado (seção 2.2).
2. **C2**: a margem $+1.1\times10^{-6}$ na borda $\chi_0 \to 0$ — Q8 ali é Lemma A. O corner imprimitivo real (cíclico) foi testado por mim (60 viáveis, 0 violações) mas com viabilidade de 1%: a região é majoritariamente morta no canônico; caracterizar por que (estrutura de $(I-\rho P)^{-1}$) é trabalho para atk-prova, e a cobertura da parte viva para atk-busca.
3. **C3**: $D_2 > 0$ e Lemma A (F4) — os únicos elos sem prova; "Q8 teorema em $n_V=1$" é condicional a ambos. A prova n_V=1 de $\Delta$ usa colinearidade trivial; o caso $n_V \geq 2$ (comparação Perron-ponderada) é onde a estrutura real está.
4. **C4**: $\Delta \geq 0$ é o único elo 100% censitário; termo de troca de sinal indefinido; margem do Lemma B dominada por $\tilde T + \Omega_\eta$. Risco: $\Delta$ negativo grande em $n_V \geq 2$, não visto na amostra.
5. **C5**: sólido como álgebra; D6 é o ponto único de falha em cascata.
6. **C6**: frágil por escopo, não por evidência — e as duas fragilidades de escopo foram REALIZADAS em 2026-08-18: (a) a cobertura não provada do conjunto viável produziu F07 (violador fora do suporte dos samplers, seção 2.2) — "Q8 vale sem K" está falsificada como universal e sobrevive apenas como K-condicional + cobertura da união dos suportes amostrados; (b) a direção $\pi_\VV$ do paper foi testada e a cláusula $\partial\chi/\partial\pi_\VV < 0$ falha no canônico com a cesta do próprio paper (seção 2.1); (c) dois elos futuros na cadeia (F4/F5) permanecem.

## Anexo: série de artefatos — status atualizado

| Artefato | Status | Evidência |
|---|---|---|
| $-2.31$ (F1, fator $(1+r_V)$) | CONFIRMADO artefato, agora em nível pontual | economia `near_miss_C_2x2.json` no canônico: chidot $+7.0\times10^{-4}$, FD $h \in \{10^{-3},10^{-4},10^{-5}\}$ idêntico |
| $+2.67$ ($q = Mb$ sem $L_H$) | artefato (histórico, rounds anteriores) | documentado na memória do projeto |
| $-4.5\times10^{-5}$ (F2 não-WA + Conv A) | PROVÁVEL artefato — reforçado por busca dirigida (P8): 3.105 economias de corner no canônico, 0 violações, chidot mínimo $+7.6\times10^{-4}$ FD-verificado | matrizes da economia não salvas (reprodução pontual impossível); P8 mostra que a região é alcançável no canônico (pi_H $\in [0.23, 0.95]$, chi0 $\in [0.002, 0.02]$) e mesmo assim não viola |
| $-0.019$, $\pi_H \approx 0.021$ (paper-en-part2.tex:382) | NÃO ENDEREÇADO pelo round 4; projeção $\pi_H$ testada por mim sem violação — mas a conjunção 3D fora do suporte do sampler VIOLA (F07: $\pi_H = 0.0785$, alpha_H = 0.0112, A_VH = 0.697, chidot $-7.7\times10^{-7}$, seção 2.2) | 3.564 evals viáveis em $\pi_H \in [0.005, 0.1]$, 2 cestas, chidot mínimo $+0.0144$ (suporte do sampler: alpha_H $\geq 0.2$, A_VH $\leq 0.6$) |
