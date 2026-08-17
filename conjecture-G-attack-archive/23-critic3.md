# Critic 3 — terceiro round de stress-test sobre os 6 Obstáculos refinados

**Status: 2026-04-30. Postura:** os 6 Obstáculos atacados em paralelo entregam mais do que 2 rounds anteriores, mas o briefing do orquestrador empurra três leituras otimistas que a evidência não sustenta. (i) "convergência tripla independente" entre Obs 3, 4, 5 confunde regimes diferentes com testes independentes; (ii) "Canal B é artefato $n=2$" é HC compatível mas indistinguível de "Canal B raro amostralmente em $n>2$"; (iii) "LEMA estrutural sobrevive" é eufemismo para "calibração universal foi tentada e produziu classificador vácuo-conservador". Esta crítica registra o que SOBREVIVE como FATO, o que sobrevive como CONJECTURA OPERACIONAL CERTIFICADA com escopo restrito, e o que continua PROGRAMA ABERTO depois de 3 rounds.

A síntese final que o paper deve carregar é mais modesta do que o briefing sugere — e por isso mais defensável. A janela exterminista permanece aberta empiricamente em frontier-AI 2026 (Obs 5 robusto), mas o aparato formal de $G_{\text{refined}}^{(2),\text{new}}$ + $K_{\text{composite}}^{\dagger\dagger}$ é **classificador empírico FPR-controlado em vizinhança de C2**, não teorema universal sobre conjunto-falsifier completo.

---

## 1. Por Obstáculo: o que sobreviveu, o que ainda é frágil

### Obs 1 (calibração analítica de $C_1, C_2$)

**Sobreviveu:** decomposição Schur-complement explícita das duas constantes em produto de operator-norms, com expressão fechada em $\sim 8$ primitivas. Isto é estrutura matemática genuína e citável. Achado adicional: razão $\mathcal{S}_V^{\text{op}}/\mathcal{S}_V^{\text{spec}} = 1.0002$ no counterex C2 e $\sim 1.07$ mediano em $K_{\text{composite}}$ refuta empiricamente a hipótese §1 de Critic 2 (não-normalidade $2$-$3\times$). Uso de bound espectral é tight no slice testado.

**Ainda frágil:** o classificador resultante tem $\text{FN} = 100\%$ em $194/194$ economias $K_{\text{composite}}$ amostradas. Heurística $(0.5, 1.0)$ recupera $2/194$ ($1\%$). O briefing fala em "vacuum-conservative" como se fosse propriedade limitante; honestamente é resultado de **falência da pretensão de calibração universal**. A LEMA "vale por vacuidade" — antecedente nunca dispara — não é certificação. É programa de calibração que produziu zero conteúdo positivo.

A obstrução não foi localizada quantitativamente: Obs 6 registra que $\sim 95\%$ da looseness não está nos produtos de norma testados — é hipoteticamente em $c_1$ herdado de Frente 08 (worst-case copositivity, não equilíbrio efetivo) ou em cancelamento entre canais. **Recalibrar $c_1$ no equilíbrio é hipótese, não passo executável** (SymPy não fechou simbolicamente em Frente δ).

### Obs 2 (cláusula multidim $K^{\dagger\dagger}$)

**Sobreviveu:** discriminação empírica entre walks falsifiers e K-safe via duas variáveis estruturais. Walks têm primitivity_gap $\in [0.014, 0.042]$ e align $\in [0.31, 0.69]$; K-safe q05 = $0.022$ (gap) e $0.63$ (align). Threshold align $\geq 0.45$ AND primitivity_gap $\geq 0.045$ exclui $173/173$ walks documentados, retém $89\%$ K-safe (calibração) e $88\%$ K-safe (fresh seed independente).

**Ainda frágil:** o caveat de honestidade no §8 do próprio Obs 2 é mais forte do que o briefing reconhece. Os 173 falsifiers herdam estrutura do counterex C2 — perturbações multiplicativas $\sigma \in [0.05, 0.10]$ a partir de um único seed. **Sample fresh ($493$ K-safe) tem zero falsifiers** porque amostragem uniforme não atinge variedade tortuosa do conjunto-falsifier. Logo:
- $\text{FPR}_{\text{calibration}} = 0/173 = 0\%$ é construção (cláusula calibrada para excluir os 173).
- $\text{FPR}_{\text{fresh}} = 0/0$ é vacuoso (denominador zero).

Esta é tautologia metodológica. A cláusula caracteriza a vizinhança de C2; sobre Canal C/D ortogonal hipotético, **a evidência é silente**. O próprio Obs 2 §11 lista isso como limitação ("3D não acrescenta cobertura material" + "cláusula é descritiva, não derivada"). O paper não pode chamar isto de fechamento.

### Obs 3 ($r_V$ por step nos walks)

**Sobreviveu:** dado empírico direto que faltava em Critic 2 — $r_V$ flutua endogenamente para cima quando $\rho_{VV}$ cai por perturbação multiplicativa. Correlação $\rho_{VV}$ vs $r_V$ na amostra de $146$ falsifiers: $-0.97$. Quase compensação perfeita via condição quasi-Frobenius corrigida. Walk_full_sigma0.05 step que tem $\rho_{VV} = 0.798$ tem $r_V = 0.184$ e composto $= 0.946$ — bem acima do threshold $0.85$. Cenário (i) de Critic 2 (composto $\approx 0.81$) é **falsificado**; cenário (ii) (composto $\geq 0.88$) prevalece. Min composto entre 146 falsifiers é $0.887$.

**Ainda frágil:** os 5 walks são os MESMOS $5$ walks de Frente (c) round-2, com mesmas seeds. Reprodução é perfeita por design — não é busca adversarial nova. Briefing pergunta corretamente: walks seeded em $\theta$-space disperso (não a partir de C2) ainda manteriam composto $\geq 0.887$? **Não testado.** Mecânica de Sraffa que produz a compensação ($\lambda_V (1+r_V)\rho \approx \text{const}$) é genuína mas calibrada pelo balanço local de salários/custo do C2 base; em primitivos diferentes, a constante é diferente. **Generalização para "todo $\theta \in K_{\text{composite}}$ próximo de Canal B"** não foi feita. Obs 3 fecha o gap aparente diagnóstico de Critic 2, não fecha o conjunto-falsifier.

### Obs 4 (encoder $n_H = 5, 10, 20$)

**Sobreviveu:** redesenho legítimo do encoder via Dirichlet por linha + per-elemento $1/n_H$ + per-componente constante em $q_H, l_H$. Destrava de $0/11.902$ aceitos em $n_H = 20$ (encoder herdado) para $\sim 11\%$ aceitos. Fronteira `max_share` agora alcança $0.85$ em todas as dimensões. Q8 numérico ($\partial \chi/\partial \pi_H > 0$) verificado em 350 amostras, zero violações.

**Ainda frágil — esta é a tensão mais material desta crítica.** Obs 4 conclui "Canal B não manifesta em $n>2$" via 200 amostras boost-uniformes em $n_H = 5$, zero violações. Mas o próprio Obs 2 admite que **amostragem uniforme não atinge variedade tortuosa do conjunto-falsifier em $n_H = 2$** — exige walks direcionados a partir de C2.

A questão é: **se uniform sampling não acha falsifiers em $n_H = 2$ (FPR fresh vacuoso, $0/493$), por que acharia em $n_H = 5$?** Obs 4 §6 admite explicitamente: "Cobertura adversarial CMA-ES não foi rodada". 

**Mesma metodologia, conclusões opostas em $n=2$ vs $n=5$.** Em $n_H = 2$ chamamos $0/493$ de "vacuoso por geometria"; em $n_H = 5$ chamamos $0/200$ de "Canal B não manifesta". Inconsistência metodológica.

A leitura honesta: Obs 4 é **compatível com HC1 (Canal B genuíno mas raro)** e **compatível com HC2 (Canal B é artefato $n=2$)** — não distingue. Para discriminar, precisaria walks direcionados a partir de C2-extension em $n_H = 5$ (sem encoder novo herdado de equivalência $n=2$), ou CMA-ES adversarial. Briefing apresenta HC2 como "leitura otimista que Obs 4 sugere" — sugerir não é confirmar.

Caveat secundário: o encoder novo é Dirichlet com priors específicos (`dir_b_alpha` log-uniforme $[0.05, 5.0]$, `dir_AVV_alpha` default $1.0$). Geometria do conjunto-falsifier em $n_H = 5$ pode estar fora da região coberta por essa parametrização — outro encoder (e.g., concentrated_basket, ou uniform sobre simplex de $A_{VV}$ near-imprimitive) pode revelar Canal B. Não-testado.

### Obs 5 (frontier-AI economy 2026)

**Sobreviveu — esta é a evidência mais sólida do conjunto.** V-block acíclico é descoberta estrutural genuína e citável: cadeia ASML $\to$ TSMC $\to$ NVIDIA $\to$ labs sem loop de retorno. $\rho(A_{VV}) = 0.010$ apesar de coeficientes off-diagonais grandes ($0.60, 0.28, 0.07$). Composto $= 0.013$, margem $0.84$ ao threshold $0.85$. Sensibilidade V-extended-mega (hyperscalers em V): composto sobe para $0.060$, margem $0.79$. Mesmo no extremo superior da banda de incerteza ($\rho \in [0.005, 0.20]$), composto $= 0.26$, margem $0.59$.

**Ainda frágil:** o que é certificado é **a economia frontier-AI em abril 2026 sob V-paper-strict** (NVIDIA Datacenter + TSMC AI-slice + ASML EUV-AI + Frontier labs). Generalizando: "todas economias compatíveis com estrutura de produção atual" não é o que foi testado. Obs 5 é teste de UM ponto, não de uma família. Variantes industriais (Brasil sem chip-design, China bloqueada de NVIDIA, EU manufacturer-light) não foram calibradas.

Banda de incerteza $\rho(A_{VV}) \in [0.005, 0.20]$ é defendida em Obs 5 §7 mas é estimativa best-effort de fluxos $V \to V$ (BEA Use table 71-setor não desagrega "AI accelerator chip"). Cenário hipotético: NVIDIA + ASML + TSMC contabilizados como bloco V único com auto-uso interno alto (e.g., NVIDIA usando chip-design assistido por LLMs internalizado, $V_4 \to V_1$ flow $\geq 30B em 2030+) — Obs 5 §7 reconhece isso como regime futuro plausível, mas registra como fora-de-escopo. Margem $0.59$ no pior caso considerado é confortável; **mas o pior caso considerado não esgota cenários defensáveis economicamente** (e.g., loop chip-design $\to$ chip-fabrication $\to$ chip-design via labs internos seria $\rho_{VV}$ muito maior).

### Obs 6 (direcionalidade dos 3 produtos remanescentes)

**Sobreviveu:** P1 ($\mathcal{S}_V \cdot \tilde A_{HV}$) tem $\cos$ mediano $0.946$, P2 ($A_{VH}^\top \nabla_b \chi$) tem $\cos$ $0.974$, P3 trivial. Refinamento direcional reduz gap mediano de $70.4\times$ para $64.7\times$ (otimista) ou $68.3\times$ (rigoroso). **Looseness não está nos produtos da cadeia.** No counterex C2, P1 cai para $0.76$ — operator-norm é estruturalmente loose perto de $(1+r_V)\rho_{VV} \to 1$. Confirma HA1 e suporta HA4 (looseness em $c_1$).

**Ainda frágil:** "looseness mora em $c_1$" é DIAGNÓSTICO POR ELIMINAÇÃO, não diretamente verificado. Obs 6 §4 lista 4 hipóteses (constante $c_1$, $\mathcal{S}_V$ direcional, align denominador, cancelamento entre canais) e atribui "(1) + (4) explica plausivelmente a maior parte". Mas nenhuma das duas foi testada quantitativamente. Frente δ (qualitativa) deu copositividade fechada qualitativa; SymPy não fechou simbolicamente. **Recalibrar $c_1$ no equilíbrio efetivo é hipótese plausível para futuro, não passo executável agora.**

Briefing pergunta: "$c_1$ é recalibrável?" Resposta honesta: **possivelmente, via derivação simbólica não-fechada ou via fitting per-equilíbrio (não dimension-free). Em nenhum sentido é "passo concreto disponível"**. Programa aberto, não teorema futuro.

---

## 2. Síntese cruzada: a "convergência tripla" não é o que o briefing diz

Briefing afirma: "3 caminhos independentes convergem (Obs 3 composto > 0.887, Obs 4 Canal B 0/200 em $n=5$, Obs 5 frontier-AI em $K^\dagger$)".

**Problema metodológico crítico:** os três testam regimes distintos, não a mesma claim:
- Obs 3 testa **walks de $C2$ em $n=2$** (mesmo regime de Frente c).
- Obs 4 testa **uniform sampling sob encoder novo em $n=5,10,20$** (regime distinto, encoder distinto).
- Obs 5 testa **economia real $n_V = n_H = 4$** (regime distinto, primitivos empíricos).

São TRÊS verificações distintas, não TRÊS testes da mesma hipótese. Convergência verdadeira exigiria os três testarem "Canal B fecha" no mesmo conjunto. Obs 3 fecha um gap quantitativo no slice C2-walks ($n=2$); Obs 4 alega ausência em $n>2$ via método que sabe-se vacuoso; Obs 5 testa um ponto empírico longe de C2.

**A leitura defensável:** Obs 3 reconcilia Frente (b) com Frente (c) no slice C2-walks-$n=2$. Obs 5 mostra que economia real está longe de Canal B. Obs 4 é ambíguo entre HC1/HC2. Não há "três caminhos confirmando o mesmo".

Sobreviveu como **dois caminhos materiais** (Obs 3, Obs 5) cobrindo regimes diferentes. **Obs 4 é evidência mais fraca do que o briefing pinta** — está aberto se é ausência genuína ou raridade amostral.

---

## 3. StrongestObjections (3 objeções residuais)

### Objeção 1: $K_{\text{composite}}^{\dagger\dagger}$ é classificador empírico, não certificação universal

**Premissa atacada:** que cláusula 2D de Obs 2 fecha o problema operacional.

**Mecanismo:** cláusula calibrada com $\text{FPR} = 0$ em $173$ falsifiers que vêm de $5$ walks com mesmas seeds, mesmas perturbações $\sigma \in [0.05, 0.10]$, mesmo seed C2. Cláusula caracteriza vizinhança específica. $\text{FPR}_{\text{fresh}} = 0/0$ é vacuoso por geometria do conjunto-falsifier. Para Canal C/D (com primitivity_gap $> 0.045$ E align $> 0.45$ E falsificador), cláusula é **silente** — não há teste. Obs 2 §10 rotula "programa aberto" mas o briefing apresenta como fechamento.

**Evidência:** Obs 2 §6, §7, §8 (caveats explícitos). Obs 4 §6 (CMA-ES adversarial não rodado).

**Implicação:** o paper deve apresentar $K^{\dagger\dagger}$ como **classificador empírico FPR-zero em walks documentados**, com TPR $\sim 89\%$ em K-safe sampleadas. Não como teorema. Linguagem: "exclui falsifiers conhecidos do canal C2-extension, retém alta cobertura em K-safe; estabilidade contra falsifiers fora da vizinhança C2 é programa aberto".

### Objeção 2: a inconsistência metodológica Obs 2 vs Obs 4 não foi resolvida

**Premissa atacada:** que Obs 4 ($0/200$ em $n=5$) confirma "Canal B é artefato $n=2$" (HC2 do briefing).

**Mecanismo:** Obs 2 e Obs 4 usam o MESMO método (uniform sampling com boost) e tiram conclusões opostas. Obs 2 admite "uniform sampling é vacuoso, falsifiers só por walks direcionados". Obs 4 conclui "ausência via uniform = Canal B não manifesta". Mas se uniform é vacuoso para amostrar Canal B em $n=2$, ele é vacuoso em $n=5$ pela mesma razão geométrica (variedade tortuosa, raridade na medida uniforme).

**Evidência:** Obs 2 §7-8 (FPR fresh vacuoso). Obs 4 §5 (200 amostras adversariais sem CMA-ES) + §6 (caveat explícito).

**Implicação:** evidência $0/200$ em Obs 4 é fraca (mesma razão que $0/493$ em Obs 2). HC1 (Canal B genuíno raro) e HC2 (artefato $n=2$) **não foram discriminadas pela evidência atual**. Para discriminar: walks direcionados em $n=5$ a partir de C2-extension em alta dim, ou CMA-ES adversarial. Próxima frente.

### Objeção 3: a "decomposição Schur-complement existe" é vitória pequena vendida como grande

**Premissa atacada:** que Obs 1 entrega LEMA estrutural útil para o paper.

**Mecanismo:** decomposição entrega expressões fechadas para $C_1^{\text{theo}}, C_2^{\text{theo}}$ — mas em $\sim 8$ primitivas, com gap $46\times$ a $1300\times$ vs empírico, $\text{FN} = 100\%$ em K-safe típica. Isto não é teorema certificacional — é estrutura formal sem conteúdo positivo. Obs 1 §6.3 admite: "Cotas existem mas são funções da primitiva, não constantes universais." Briefing chama isso de "estrutura matricial confirmada". Em rigor: confirma que **operador-norm tem cota finita**, não que **a cota seja útil**. Pode ser citada como "expressão fechada existe" mas não como "lemma certificacional".

**Evidência:** Obs 1 §4.3 (FN/FP), §5 (gaps de tightness), §6 (status epistemológico).

**Implicação:** o paper precisa diferenciar "decomposição matemática existe" (forte) de "constantes calibradas universais existem" (não — falhou). Linguagem: "a decomposição Schur-complement entrega cotas explícitas $C_1^{\text{theo}}(\theta), C_2^{\text{theo}}(\theta)$ como funções da primitiva da economia. Calibração com constantes universais foi tentada e produz classificador vacuamente conservador; calibração utilizável requer parametrização per-economia ou per-regime, fora de escopo deste paper."

---

## 4. MissingCounterevidence (gaps materiais para Round 4 ou paper)

1. **CMA-ES adversarial sob encoder novo em $n_H = 5$**, com seeding rejection-uniform a partir de C2-extension em alta dimensão (não a partir de uniform $\theta$-space). Discrimina HC1 vs HC2 sobre Canal B. Sem isso, briefing apresenta HC2 como leitura otimista; evidência atual não distingue.

2. **Walks direcionados em $\theta$-space disperso (NÃO ancorados em C2)** em $n_H = 2$. Testa se composto $\geq 0.887$ é universal entre falsifiers ou propriedade do counterex C2. Se walks adversariais a partir de outro seed acharem composto $< 0.85$, cláusula composta da Frente (b) cai.

3. **Variantes industriais para Obs 5**: Brasil sem chip-design, EU low-frontier, China com $V$-block bloqueado. Testa generalização de "frontier-AI em $K^\dagger$" para "todas economias frontier compatíveis com estrutura atual". Sem isso, Obs 5 é UM ponto empírico, não certificação de família.

4. **Cenário catastrófico $V_4 \to V_1$ em Obs 5**: chip-design via LLM internalizado, fluxo $\geq 30B em 2030. $A_{VV}$ ganha ciclo, $\rho$ pula para $0.3$-$0.5$. Obs 5 §7 rotula como "programa futuro" — mas o paper deve registrar explicitamente que Conjectura G operacional **vale CONDICIONAL à estrutura V-acíclica atual**.

5. **Recalibração simbólica de $c_1$** no equilíbrio efetivo (não worst-case copositivity). Hipótese principal de Obs 6 sobre onde mora a folga. Sem isso, "looseness em $c_1$" é diagnóstico por eliminação, não verificação direta.

6. **Walks em $n_H \geq 3$ com encoder herdado (não novo) ou com priors near-imprimitive forçados** em $A_{VV}$. Testa se Canal B é artefato encoder-específico em $n=2$ ou se sobrevive a alta dim sob priors que aproximam a estrutura espectral de C2.

---

## 5. FailureModes finais

### Modo 1: Obs 5 é teste-único; generalização para "todas economias compatíveis" é gesto retórico

**Cenário:** paper afirma "Conjectura G operacional vale com folga material em economias compatíveis com estrutura atual de produção". Reviewer puxa: "qual família? testaram Brasil? México? EU sem TSMC?" Resposta: Obs 5 testou frontier-AI 2026 sob V-paper-strict + V-extended-mega + V-2027-projeção. Três cenários, mas todos US-Taiwan-Korea-NL.

**Custo:** generalização perde força. Conjectura G fica restrita a "economias frontier-AI globalizadas semelhantes à US-2026". Outras economias requerem recalibração.

**Sinal precoce:** se reviewer pergunta sobre robustez dimensional ou geográfica, paper precisa admitir que Obs 5 é UM ponto. Linguagem honesta: "calibrada para frontier-AI 2026; extensão para outras economias é programa empírico pendente".

### Modo 2: Walks adversariais futuros descobrem Canal C com composto baixo

**Cenário:** time futura roda CMA-ES com seeds NÃO ancorados em C2 sobre $K_{\text{composite}}^{\dagger\dagger}$. Acha falsificador em economia com align $\geq 0.45$, primitivity_gap $\geq 0.045$, mas com configuração estruturalmente nova (e.g., $\pi_H$ alto + $\varepsilon$ alto + composto $= 0.70$).

**Custo:** $K^{\dagger\dagger}$ falsificado. Paper revisado de "fechamento empírico" para "fechamento da componente acessível a partir de C2".

**Sinal precoce:** walks adversariais com seeds diversificados em $\theta$-space (não C2-ancorados). Obs 4 é tentativa parcial via uniform — mas vacuoso. CMA-ES seria melhor.

### Modo 3: Obs 4 é falso-negativo por encoder novo

**Cenário:** o encoder novo (Dirichlet por linha + per-elemento $1/n_H$) tem priors que **excluem a região onde Canal B vive** em $n_H = 5$. Falsifiers em $n>2$ existem mas requerem $A_{VV}$ near-imprimitive em alta dim, configuração que Dirichlet com `dir_AVV_alpha = 1.0` produz raramente. Outro encoder (concentrated_basket, ou Dirichlet com $\alpha \to 0$ para amostrar simplex-corner) revelaria.

**Custo:** alegação "Canal B é artefato $n=2$" cai. Conjectura $G$ operacional precisa lidar com Canal B em alta dim.

**Sinal precoce:** encoder ablation. Rodar Obs 4 com priors distintos. Se 0/200 vira 5/200 com encoder concentrated, HC2 cai.

### Modo 4: $G_{\text{refined}}^{(2),\text{new}}$ é forma plausível mas calibração per-regime nunca fecha

**Cenário:** paper apresenta $G_{\text{refined}}^{(2),\text{new}}$ com $C_1, C_2$ "a calibrar per-economia ou per-regime". Reviewer puxa: "cite a calibração concreta". Resposta: per-regime calibration requer estratificar K em $\sim 10$ buckets de $(\rho_{VV}, \rho_{HH}, \pi_H, \mathcal{S}_V)$, calibrar $C_1^*(b), C_2^*(b)$ em cada — análise empírica trabalhosa que nenhuma frente fez.

**Custo:** Conjectura G operacional fica em "candidate form pending calibration", não certificada.

**Sinal precoce:** se paper precisa afirmar calibração específica em algum sample empírico (não Obs 5 ponto-único), o gap aparece. Linguagem honesta: "candidate form, calibration deferred to future empirical work".

---

## 6. AssumptionsUnderStrain (premissas implícitas não testadas)

- **Premissa: o conjunto-falsifier de Canal B é conexo e parametrizado por $\rho_{VV}$, $\pi_H$, align, primitivity_gap.** Não-testada. Walks Frente (c) percorrem componente conexa do C2; Canal C/D ortogonal hipotético seria componente disjunta. **Como testar:** CMA-ES adversarial seed-uniforme em $\theta$-space, não C2-ancorado.

- **Premissa: $r_V$-endogeneidade preserva composto $\geq 0.85$ em qualquer perturbação multiplicativa de $A_{VV}$.** Testada APENAS no slice C2 + walks com mesmas seeds. Mecânica de Sraffa ($\lambda_V (1+r_V)\rho \approx \text{const}$) é genuína; mas a constante é local, não universal. **Como testar:** walks em primitivos diferentes, e.g., $A_{VV}$ Toeplitz não-near-imprimitive, ou $A_{VV}$ com cesta concentrada em outras coordenadas.

- **Premissa: o encoder Dirichlet de Obs 4 é não-viesado quanto a Canal B em $n>2$.** Não-testada. Encoder ablation faria isso.

- **Premissa: V-block real (frontier-AI 2026) é estruturalmente acíclico em qualquer cenário plausível 2026-2030.** Obs 5 §6 testou V-paper-strict + V-extended-mega + V-2027-projeção, todos acíclicos. **Como testar:** scenario-analysis com $V_4 \to V_1$ flow $\geq 30B (chip-design via LLM), $V_5 \to V_1$ (cloud-feedback NVIDIA usando própria stack). Se $\rho$ salta para $0.3$, margem cai abaixo de $0.55$.

- **Premissa: cláusula multidim 2D de Obs 2 é estável quando $\pi_H, \varepsilon$ variam (não fixos no walk).** Os 173 falsifiers têm $\pi_H = 0.031, \varepsilon = 0.103$ idênticos. Walks em $\pi_H \in [0.10, 0.50]$ + $\varepsilon \in [0.05, 0.30]$ não foram feitos. **Como testar:** Frente (c) com walks que perturbam também $\pi_H$ e $\varepsilon$, não só $A$ e $l$.

- **Premissa: $c_1 = 0.126$ herdado de Frente 08 é a única (ou principal) fonte de looseness fora dos produtos de norma.** Diagnóstico por eliminação em Obs 6, não verificação direta. **Como testar:** SymPy ou recalibração numérica de copositivity-gap no equilíbrio efetivo de cada economia $K_{\text{composite}}$. Não fechado.

---

## 7. AlternativeHypotheses (após 3 rounds)

**HC1:** Canal B é fenômeno genuíno mas amostralmente raro em qualquer dimensão. Encoder novo de Obs 4 não captura porque uniform sampling não atinge variedade tortuosa. Compatível com toda evidência atual.

**HC2:** Canal B é artefato de degenerescência espectral em $n=2$, dissolve em alta dim por contribuição de autovalores subdominantes. Compatível com Obs 4 sob suposição extra de que encoder novo COBRE a região onde Canal B viveria. **Não distinguível de HC1 com evidência atual.**

**HC3:** Cláusula 2D $K^{\dagger\dagger}$ fecha walks documentados (componente conexa de C2) mas Canal C/D ortogonal hipotético existe e foi não-testado. $K^{\dagger\dagger}$ é caracterização da vizinhança de C2, não fechamento universal. **Compatível com toda evidência; não falsificável sem walks adversariais seed-uniformes.**

**HC4:** O paper deveria afirmar "fechamento probabilístico sob $K^{\dagger\dagger}$ na componente acessível a partir de C2" e parar de tentar fechamento determinístico universal. Programa formal terminou, agora é estatística. **Esta é leitura honesta, mas é REBAIXAMENTO DE AMBIÇÃO, não conquista.** Programa começou querendo teorema universal sob $K_{\text{composite}}$. Termina com classificador empírico FPR-controlado em vizinhança de C2.

**Discriminação:** HC1 vs HC2 requer walks direcionados em $n>2$ ou CMA-ES adversarial. HC3 vs HC4 é decisão de framing, não evidência: HC3 é "programa aberto remaining"; HC4 é "rebaixamento aceito como fechamento estatístico". **Recomendação:** paper adota HC4 como linguagem operacional e HC3 como programa explicitamente aberto.

---

## 8. WhatWouldChangeMyMind

**A favor de "Canal B é artefato $n=2$" (HC2 forte):** encoder ablation em Obs 4 com $\geq 3$ encoders distintos (Dirichlet $\alpha = 0.1$ corner-concentrated + Dirichlet $\alpha = 5$ uniform-leaning + concentrated_basket), todos $0$ violações em $n_H = 5$ com $\geq 1000$ amostras cada. Plus CMA-ES adversarial em $n_H = 5$ com $5000$ evals, restarts $= 5$, sep-CMA, e ainda zero violações. **Ainda assim** — HC2 ficaria altamente provável, não confirmada. Falsificação completa requer prova analítica de que $\partial \chi/\partial \pi_H > 0$ em $K_{\text{composite}}$ para $n \geq 3$, não foi feita.

**Contra HC4 (rebaixamento aceitável):** se walks adversariais seed-uniformes (Critério principal de MissingCounterevidence #2) acharem falsificador com primitivity_gap $\geq 0.045$ E align $\geq 0.45$ — i.e., dentro de $K^{\dagger\dagger}$. Isto falsificaria $K^{\dagger\dagger}$ e mostraria que o classificador empírico é insuficiente; programa precisaria refinar para $K^{\dagger\dagger\dagger}$ (3D+) ou abandonar fechamento via cláusula simples.

**A favor de Obs 5 forte (frontier-AI economy 2026 robusto):** já é robusto. Banda de incerteza $\rho \in [0.005, 0.20]$ ainda dá margem $0.59$. Para mudar minha mente: cenário catastrófico defensável onde labs entram em loop produtivo $V_4 \to V_1$ em 2026-2027 (não 2030+) com flow $\geq 30B. Não há evidência empírica deste flow hoje (chip-design via LLM internalizado em NVIDIA é marginal). Obs 5 é vitória sólida.

**Contra Obs 1 (LEMA "estrutural sobrevive"):** já não acredito que LEMA seja vitória. A favor seria: calibração per-regime concreta em sample $K_{\text{composite}}$ estratificado por $(\rho_{VV}, \rho_{HH}, \pi_H, \mathcal{S}_V)$ buckets, com $C_1^*(b), C_2^*(b)$ entregando classificador com $\text{FN} \leq 30\%$ e $\text{FP} = 0$. Sem isso, LEMA é estrutura formal sem conteúdo certificacional.

---

## 9. Forma da declaração FINAL no paper-en-part1.tex

**Recomendação de redação após 3 rounds + 3 critics:**

> **Conjectura G operacional (forma certificada).** Sob $K_{\text{composite}}^{\dagger\dagger}$ (definido por $(1+r_V)\rho(A_{VV}) \leq 0.85$ AND $\max_h b_H \leq 0.85$ AND $\chi_0 \geq 0.40$ AND $|\cos \angle(b_H^{eq}, w_{\text{dep}}(A_{VH}))| \geq 0.45$ AND $|\lambda_2(A_{VV})|/|\lambda_1(A_{VV})| \geq 0.045$), a forma simbólica
> $$G_{\text{refined}}^{(2),\text{new}}(\theta; C_1, C_2) := (1 - \max_h)\chi_0 - \frac{C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h}{1 - \rho(K_b)} - C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h$$
> admite cotas $(C_1^{\text{theo}}, C_2^{\text{theo}})$ explícitas em termos de $\sim 8$ primitivas estruturais (Schur-complement em IFT-basket + cost-loop). Cotas são vacuum-conservative em K típico ($\text{FN} = 100\%$ com calibração universal); $K^{\dagger\dagger}$ exclui $173/173$ falsificadores documentados na vizinhança de C2 ($\text{FPR}_{\text{calibration}} = 0$). FPR fora da vizinhança C2 é aberto: amostragem uniforme em $\theta$-space não atinge variedade tortuosa do conjunto-falsifier.
>
> **Empiricamente, frontier-AI economy 2026 (NVIDIA + TSMC + ASML + Frontier labs) está em $K^{\dagger\dagger}$ com margem $\geq 0.79$ em todas as cláusulas; $G_{\text{refined}}^{(2),\text{new}} = +0.34$ na calibração central.** O bloco $V$ é estruturalmente acíclico (cadeia, não loop), o que sustenta $\rho(A_{VV}) \approx 0.01$ apesar de coeficientes off-diagonais grandes. Conjectura G operacional vale com folga material para frontier-AI 2026 e variantes plausíveis (V-extended-mega, V-2027-projeção).

> **Programa aberto:** (i) Canal C/D ortogonal hipotético — falsifiers fora da vizinhança C2 — não-testado; (ii) recalibração quantitativa de $c_1$ no equilíbrio efetivo; (iii) extensão para outras economias frontier-AI (não-US, não-2026); (iv) discriminação HC1 (Canal B raro genuíno) vs HC2 (artefato $n=2$) via CMA-ES adversarial em $n_H \geq 5$.

---

## 10. Memo final ($\sim 300$ palavras)

**Veredicto Critic 3 após 3 rounds + 3 critics:**

**FATOS** (sobreviventes a 3 rounds de attack):
1. Decomposição matricial Schur-complement de $G_{\text{refined}}^{(2),\text{new}}$ existe; cotas $(C_1^{\text{theo}}, C_2^{\text{theo}})$ são funções explícitas de $\sim 8$ primitivas (Obs 1).
2. Não-normalidade em $A_{VV}$ não infla $\mathcal{S}_V$ no slice C2 + walks: razão operator/spectral $\in [1.000, 1.001]$ (Obs 1, 3).
3. Composto $(1+r_V)\rho_{VV} \in [0.887, 0.979]$ em todos os $146$-$173$ walks falsifiers documentados; Cenário (i) de Critic 2 (composto $\approx 0.81$) falsificado (Obs 3).
4. Frontier-AI economy 2026 está em $K^{\dagger\dagger}$ com margem $\geq 0.79$ em todas as cláusulas; $V$-block é estruturalmente acíclico (Obs 5).
5. Looseness $\sim 70\times$ não está nos produtos de operator-norm da cadeia ($\cos$ medianos $0.95$, $0.97$); reside em $c_1$ ou em cancelamento entre canais (Obs 6, diagnóstico por eliminação).

**CONJECTURA OPERACIONAL CERTIFICADA** (com escopo restrito):
1. $K^{\dagger\dagger}$ (5 cláusulas) é classificador empírico FPR-zero em $173$ walks documentados, TPR $\sim 89\%$ em K-safe sampleadas — caracteriza vizinhança de C2; estabilidade contra Canal C/D não-testada.
2. Conjectura G operacional vale para frontier-AI 2026 sob $K^{\dagger\dagger}$ com folga; $G_{\text{refined}}^{(2),\text{new}} = +0.34$.

**PROGRAMA ABERTO** (não fechado em 3 rounds):
1. Canal C/D ortogonal hipotético — walks adversariais seed-uniforme não C2-ancorados.
2. Discriminação HC1 (Canal B raro genuíno em qualquer $n$) vs HC2 (artefato $n=2$) — CMA-ES adversarial em $n=5,10,20$ com encoder ablation.
3. Recalibração quantitativa de $c_1$ no equilíbrio efetivo (Frente δ qualitativa não-fechou simbolicamente).
4. Generalização Obs 5 para família de economias frontier-AI (não só US-2026): Brasil, China-bloqueada, EU-low-frontier.
5. Calibração per-economia ou per-regime de $(C_1, C_2)$ em $G_{\text{refined}}^{(2),\text{new}}$.

**Postura recomendada para o paper:** rebaixar ambição de "fechamento determinístico universal" para "classificador empírico FPR-controlado em vizinhança C2 + economia frontier-AI 2026 calibrada". Linguagem: "candidate operational form, certified empirically on documented falsifiers and frontier-AI 2026; universal certification beyond C2 vicinity is open program". Isto é mais defensável do que "Conjectura G operacional fecha sob $K^{\dagger\dagger}$" — preserva o que sobreviveu sem inflar.
