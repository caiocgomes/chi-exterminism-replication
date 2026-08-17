# Critic 2 — Stress-test do round-2 das Frentes (a), (b), (c)

**Status: 2026-04-30. Postura:** os três relatórios round-2 convergem para uma síntese aparentemente limpa: refatorar $G_{\text{refined}}^{(2)}$ adicionando termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h$ (Critic-H4), com cláusula composta $(1+r_V)\rho(A_{VV}) \leq \rho_{\text{compose}}^{*}$ em $K_{\text{composite}}$. Minha tarefa: tensionar a convergência. Onde a refatoração quebra? O que ainda fica em aberto após dois rounds e dois critics?

---

## 1. Tensão central: $G_{\text{refined}}^{(2),\text{new}}$ resolve Canal B ou só relocaliza a obstrução?

Aproveito a pergunta (1) do briefing — testar se o termo $\varepsilon \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h$ na nova forma de fato cobre os falsifiers $\rho_{VV} = 0.798$ que Frente (c) round-2 verificou.

**Aritmética no falsifier $\rho_{VV} = 0.798$ (walk_full_sigma0.05 step 11).** Assumindo $r_V$ aproximadamente preservado pela perturbação multiplicativa $\sigma = 0.05$ ($r_V \approx 0.02$, ordem do counterex C2): composto $\approx 1.02 \cdot 0.798 = 0.814$. Bound espectral $\mathcal{S}_V \geq 1/(1 - 0.814) \approx 5.4$ (cota inferior; valor real pode ser maior por anisotropia matricial). Outros parâmetros aproximados pela perturbação $\sigma = 0.05$: $\varepsilon \approx 0.10$, $\mathrm{align} \approx 0.49$, $\max_h \approx 0.74$. Termo $\varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h \approx 0.10 \cdot 5.4 \cdot 0.49 \cdot 0.74 \approx 0.196$.

$G_{\text{refined}}^{(2),\text{new}}$ neste ponto, usando os $C_1, C_2$ propostos por Frente (b): $C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h \cdot 1/(1 - \rho(K_b))$ com $\pi_H \approx 0.031$, $\rho(K_b) \approx 0.013$ gera $\approx 0.0114 \cdot C_1$. Total para $C_1 = 0.5, C_2 = 1$: $0.16 - 0.006 - 0.196 = -0.042 < 0$.

**Boa notícia para a refatoração:** o lado esquerdo de $G_{\text{refined}}^{(2),\text{new}} > 0 \Rightarrow G_2 > 0$ é falso neste falsifier — a implicação não é falsificada porque o antecedente nunca dispara. Estruturalmente, o canal $\varepsilon \mathcal{S}_V$ absorve o efeito do walk em $\rho_{VV} = 0.798$.

**Mas o trade-off material aparece em $K_{\text{composite}}$ típico.** O sweep da Frente (b) round-2 reportou $\mathcal{S}_V$ mediana $\approx 18.9$ no bin $[0.92, 0.96)$ (composto), e mediana global $\approx 11$ no sweep agregado. Em economia $K_{\text{composite}}$ típica fora do counterex: $\varepsilon \approx 0.05$ (mediana operacional típica), $\mathrm{align} \approx 0.4$, $\max_h \approx 0.5$. Termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h \approx 0.05 \cdot 18 \cdot 0.4 \cdot 0.5 = 0.18$ — **comparável a $G_{\text{refined}}^{(2)}$ original ($\sim 0.15$ típico)**. Para $C_2 = 1$, a nova forma rejeita uma fração significativa de $K_{\text{composite}}$ típicas onde $G_2$ seria positivo. **Isto faz $G_{\text{refined}}^{(2),\text{new}}$ um classificador mais conservador, mas também menos informativo.**

A pergunta operacional: existe $C_2 \in (0, 1]$ tal que (i) o counterex C2.0 e seus walks-extensão (até $\rho_{VV} = 0.798$) tenham $G_{\text{refined}}^{(2),\text{new}} \leq 0$, e (ii) pelo menos 90% das economias $K_{\text{composite}}$ típicas (que satisfazem $G_2 > 0$) tenham $G_{\text{refined}}^{(2),\text{new}} > 0$? Sem calibração explícita, **não sabemos**. Frente (a) round-2 admite "$C_2 = 1$ é grande demais em $K_{\text{composite}}$ típico"; Frente (b) defere a calibração para frente subsequente.

**Caveat material sobre o cálculo de $\mathcal{S}_V$.** Usei $\mathcal{S}_V \geq 1/(1 - \text{composto}) \approx 5.4$ no walk em $\rho_{VV} = 0.798$ — bound espectral. Para matrizes não-normais (counterex C2 é near-imprimitive: $A_{VV}[0,0] = 0.025$, $A_{VV}[1,1] = 0.945$ — assimetria diagonal extrema), $\|(I - (1+r_V)A_{VV})^{-1}\|_2$ pode ser **2-3x o bound espectral** dependendo da estrutura de Jordan. Se $\mathcal{S}_V$ real $\approx 12-15$ no walk, termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h \approx 0.43-0.54$, dominando $G_{\text{refined}}^{(2)} \approx 0.16$ por **3x** mesmo com $C_2 = 0.3$. Neste cenário, $C_2$ pode ser muito menor que $1$ e ainda absorver Canal B, abrindo espaço para tradeoff favorável.

**Conclusão da tensão (com nuance):** a refatoração pode estar trocando uma forma falsificada por uma forma vácua-conservadora **se a aproximação espectral subestima $\mathcal{S}_V$ pouco**. Se subestima muito (não-normalidade material), há mais espaço para $C_2$ pequeno. **Sem calibração de $C_2$ que use $\mathcal{S}_V$ exato (não bound espectral), o tradeoff fica indefinido.** $G_{\text{refined}}^{(2),\text{new}}$ é candidato a "shape correto"; ainda não confirmado como "implicação válida" no slice operacional, mas a leitura "vácua-conservadora" não é forçada — depende crucialmente da magnitude de $\mathcal{S}_V$ real em $K_{\text{composite}}$ típico.

---

## 2. Frente (a) Round-2: insight novo ou re-empacotamento de Frente $\delta$ + $\beta_2$?

A pergunta (2) do briefing tensiona se Frente (a) round-2 entrega conteúdo novo. Round-2 confirma $G_2^{\text{static}} > 0$ em todas 4 entries do counterex C2.0 + $26/26$ no ball $\sigma = 0.05$ — quebra é puramente operacional.

**Onde isto era previsível.** Frente $\delta$ (closed copositivity no static slice) já mostrou que o slice estático tem estrutura de copositivity fechada sob hipóteses razoáveis. Frente $\beta_2$ (separação $G_1$ vs $G_2$) já fez o trabalho de isolar o canal operacional como ortogonal ao slice básico de $G_1$. A descoberta "quebra é puramente operacional" é confirmação numérica desses dois trabalhos no counterex específico, não descoberta nova.

**Onde ainda há valor residual.** A magnitude do termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h = 1.14$ no counterex que esmaga $G_{\text{refined}}^{(2)}$ original ($0.146$) por 8x é informação quantitativa nova. Diz que a obstrução não é gradual — é dominante. Isso justifica a refatoração estrutural (separar termos) em vez de calibração quantitativa do mesmo $C$.

**Veredicto:** Frente (a) round-2 entrega 70% reafirmação de Frentes $\delta + \beta_2$ + 30% diagnóstico novo (magnitude do canal $\varepsilon \mathcal{S}_V$). Round-1 era reivindicação maior do que a verdade; round-2 com downgrade honesto + isolamento numérico do canal de quebra é defensável **se o paper reportá-la como "diagnóstico do canal de quebra" e não como "novo teorema"**.

---

## 3. Frente (b) Round-2: $\rho(K_b) = 0.013$ no counterex — útil ou red-herring?

A pergunta (3) do briefing tensiona se a observação "$\rho(K_b)$ é trivialmente pequeno no counterex" simplifica ou complica o paper.

**Lendo material:** Frente (b) round-2 mostrou que IFT-basket é benigno no counterex ($\rho(K_b) = 0.013$). Isso significa que toda a maquinaria de Schur-complement / IFT-inverse round-1 (com bound $1/(1-\rho(K_b))$) **não é relevante para Canal B**. O canal de quebra é puramente $\varepsilon \mathcal{S}_V$.

**Implicação 1 (simplificadora):** se Canal B não envolve IFT-basket, o paper pode contar uma história mais limpa — "dois canais analíticos distintos" (basket-feedback via IFT, $\varepsilon$-feedback via $\mathcal{S}_V$), e mostrar que counterex Canal B é puramente do segundo tipo. Isso facilita exposição.

**Implicação 2 (complicadora):** o "LEMA" round-1 da Frente (b) é estruturalmente sobre o canal basket. Se Canal B não passa por basket, o LEMA é **irrelevante para Canal B**, mesmo se válido. A Frente (b) acaba defendendo um teorema que não fecha o problema central; o problema central tem que ser fechado pela parte $\varepsilon \mathcal{S}_V$, que Frente (b) round-2 admite estar fora do escopo (calibração de $C_2$ é "programa subsequente").

**Veredicto:** a observação $\rho(K_b) = 0.013$ é informação genuína mas **revela que Frente (b) round-1 atacou o canal errado**. Round-2 da (b) refaz o framing: a quantidade primitiva é $\mathcal{S}_V$, não $\rho(K_b)$. Isto é progresso epistêmico, mas o paper precisa registrar que **a parte da Frente (b) que sobrevive é a forma analítica do bound** ($C \leq f(\mathcal{S}_V, \mathcal{S}_H, \rho(K_b), \ldots)$), não a alegação de "tightness" ou "LEMA universal". O bound é estrutura, não certificação.

---

## 4. Frente (c) Round-2: multidimensionalidade do refinamento — cláusula explícita ou warning vago?

A pergunta (4) do briefing é a mais materialmente difícil. Frente (c) round-2 mostrou que Canal B sobrevive a $\rho_{VV} = 0.798$ — abaixo de $\rho^* = 0.85$ proposto. Refinamento "correto" envolveria três condições conjuntas: $\rho(A_{VV}) \leq \rho^*$, $A_{VV}$ não-near-imprimitive, $b_{H,h} \geq b^*$.

**Como afirmar isto honestamente no paper?** Três opções:

**(i) Cláusula multidimensional explícita.** Adicionar literalmente as três condições a `def:K-composite`. Custo: $K_{\text{composite}}$ vira definição com 6+ cláusulas (originais + refinadas), perde elegância. Benefício: precisão; counterex Canal B sai do conjunto. Risco: cada cláusula adicional reduz cobertura empírica de $K_{\text{composite}}$ — pode acabar sendo conjunto vazio em economias reais.

**(ii) Warning vago + cláusula composta.** Manter $K_{\text{composite}}$ original + cláusula composta sobre $(1+r_V)\rho(A_{VV})$ como Frente (b) propõe + warning textual: "fora desta cláusula, podem existir falsifiers; refinamento mais profundo é programa aberto". Custo: paper admite gap. Benefício: honestidade epistêmica + cláusula efetiva (composto $\geq 0.86$ no walk falsifier extremo, viola threshold $0.90$). Risco: warning vago não impede leitor de aplicar conjectura fora-de-domínio.

**(iii) Refatorar $G_{\text{refined}}^{(2)}$ + manter $K_{\text{composite}}$ simples.** Empurrar a complexidade para o lado esquerdo: nova forma com termo $\varepsilon \mathcal{S}_V$ explícito, $K_{\text{composite}}$ original. Custo: $C_2$ não calibrado. Benefício: Canal B sai por construção (lado esquerdo nunca dispara em economias com $\mathcal{S}_V$ alto). Risco material identificado em §1: $C_2 = 1$ pode tornar $G_{\text{refined}}^{(2),\text{new}}$ vácuo-conservador.

**Análise direta com aritmética conservadora.** Walk falsifier $\rho_{VV} = 0.798$ (walk_full_sigma0.05 step 11). Para esse step, o JSON `15-randomwalk-results.json` reporta $\rho_{VV}, \rho_{HH}, G_{\text{refined}}, \min G_2, \max\text{-share}$ — **não reporta $r_V$ explicitamente**. Há duas leituras:

(i) **Se $r_V$ é preservado pela perturbação multiplicativa** ($\sigma = 0.05$ sobre primitivos do C2 base com $r_V = 0.0235$): $r_V \approx 0.02$, composto $\approx 1.02 \cdot 0.798 = 0.814$.

(ii) **Se $r_V$ varia substancialmente sob perturbação** (e.g., resolução endógena leva a $r_V \in [0.05, 0.15]$ no walk): composto $\in [0.838, 0.918]$. Caso extremo $r_V = 0.13$, composto $\approx 0.90$ — toca o threshold da Frente (b).

**Sem leitura direta de $r_V$ nos walks, não posso afirmar com certeza qual cenário vale.** Mas a magnitude da assimetria $A_{VV}$ no counterex (near-imprimitive, $A_{VV}[1,1] = 0.945$ vs $A_{VV}[0,0] = 0.025$) é preservada por perturbação multiplicativa coordenada-a-coordenada — sugere que $r_V$ endógeno fica próximo do valor base (cenário (i) é mais provável). Mas sem dado duro, isto é assunção.

**Conclusão honesta dada a incerteza:** mesmo no cenário (ii) mais favorável à Frente (b), há walks com composto $\leq 0.85$ verificadamente falsificadores. Walk_full_sigma0.10 step 55 ($\rho_{VV} = 0.821$): se $r_V$ flutua para $0.05$, composto $\approx 0.86$; se preservado, $\approx 0.84$. Em ambos, threshold $0.85$ proposto por Critic-1 fica na fronteira.

**A leitura epistemicamente honesta é HA4-leaning:** **não existe single-clause threshold sobre composto $(1+r_V)\rho(A_{VV})$ que cleanly exclua todos os walk falsifiers verificados pela Frente (c) sem reduzir massivamente a cobertura empírica de $K_{\text{composite}}$**. O canal sobrevive a um envelope de configurações estruturalmente próximas ao counterex C2 onde $\rho_{VV} \in [0.798, 0.945]$, e qualquer threshold que cubra o pior caso ($\rho_{VV} = 0.798$, composto possivelmente $\in [0.81, 0.92]$) tem que descer abaixo de $0.85$, com custo material em cobertura.

**Há gap residual entre (b) e (c) que o paper precisa admitir explicitamente.** Single-clause refinement é band-aid; a forma honesta é "cláusula composta + warning sobre walks Canal B" como **programa aberto**, não como fechamento.

---

## 5. StrongestObjections — os 3 ataques mais fortes contra o pacote refinado

### Objeção 1: $G_{\text{refined}}^{(2),\text{new}}$ é forma cinematográfica sem calibração que prove tradeoff favorável

**Premissa atacada:** que adicionar termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h$ resolve o problema operacionalmente.

**Mecanismo:** $C_2$ tem que satisfazer dois constraints simultâneos: (a) $C_2$ alto suficiente para tornar $G_{\text{refined}}^{(2),\text{new}} \leq 0$ em todos os walks falsifiers (incluindo o de $\rho_{VV} = 0.798$); (b) $C_2$ baixo suficiente para preservar $G_{\text{refined}}^{(2),\text{new}} > 0$ em economias $K$-feasíveis típicas onde $G_2 > 0$. Aritmética em §1 (com bound espectral conservador) sugere risco de inconsistência: $C_2 = 1$ rejeita 30%+ das $K$-feasíveis com $\mathcal{S}_V$ moderado-alto; $C_2 = 0.3$ pode não cobrir falsifier em $\rho_{VV} = 0.798$ se $\mathcal{S}_V$ real estiver próximo do bound espectral. **Caveat:** se $\mathcal{S}_V$ real é 2-3x o bound espectral em matrizes near-imprimitive (provável no walk a partir do C2 base), $C_2 \in (0.3, 0.5)$ pode satisfazer ambos os constraints. **Risco material existe; veredicto de inconsistência não é forçado.**

**Evidência mobilizada:** §1 acima com caveat sobre $\mathcal{S}_V$ não-normal, computação no walk falsifier extremo, magnitudes do sweep da Frente (b).

**Implicação:** sem calibração de $C_2$ usando $\mathcal{S}_V$ exato (não bound espectral) em sample $K \cup$ walks, "refatorar para nova forma" é gesto de princípio. Paper deveria declarar nova forma como "candidato com calibração aberta — possivelmente consistente, possivelmente vácua-conservadora; depende de magnitude empírica de $\mathcal{S}_V$".

### Objeção 2: cláusula $(1+r_V)\rho(A_{VV}) \leq \rho^*_{\text{compose}}$ pode não excluir walk falsifiers em $\rho_{VV} \in [0.798, 0.85]$

**Premissa atacada:** que cláusula composta da Frente (b) com $\rho^*_{\text{compose}} = 0.90$ cobre Canal B.

**Mecanismo:** walks da Frente (c) verificaram falsifiers em $\rho_{VV} = 0.798$. Sob assunção razoável de $r_V$ preservado pela perturbação multiplicativa $\sigma = 0.05$ ($r_V \approx 0.02$ do counterex base), composto $\approx 0.814$, abaixo do threshold $0.90$ da Frente (b). Para cobrir esse walk via cláusula composta, threshold tem que descer abaixo de $0.81$ — o que reduz cobertura material em $K_{\text{composite}}$. **Caveat: $r_V$ ao longo dos walks não está registrado em `15-randomwalk-results.json`**; se $r_V$ flutua para $\sim 0.13$, composto chega a $0.90$. Esse re-cálculo seria útil — falta na Frente (c).

**Evidência mobilizada:** comparação direta entre walk falsifier (Frente c §5) e cláusula proposta (Frente b §2). Aritmética conservadora em §1+§4.

**Implicação:** Frentes (b) e (c) **não convergem quantitativamente** sobre o threshold da cláusula. Síntese aparente do briefing que "três Frentes convergem para nova forma" é qualitativamente correta (precisa novo termo / nova cláusula) mas quantitativamente vacua (qual threshold, qual constante). Round-3 da Frente (c) deveria registrar $r_V$ ao longo dos walks para resolver.

### Objeção 3: o slice operacional pode ser estruturalmente intratável via forma fechada

**Premissa atacada:** que existe forma fechada de $G_{\text{refined}}^{(2)}$ + $K_{\text{composite}}$ em que a implicação $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$ vale globalmente.

**Mecanismo:** Frente (c) §7 mostra que conjunto-falsifier é "variedade de baixa dimensão tortuosa no $\theta$-space, conectada ao counterex C2". Variedades tortuosas em alta dimensão tipicamente não são caracterizáveis por desigualdades simples sobre features escalares ($\rho_{VV}, r_V, \pi_H$). O canal sobrevive a perturbações em $A_{VV}$ até $\rho_{VV} = 0.426$ na trajetória factível, embora os falsifiers verificados parem em $0.798$. **A geometria do conjunto-falsifier sugere fortemente que single-clause refinements não fecham**.

**Evidência mobilizada:** Frente (c) §5.3 (range trajetória $0.426$ a $0.945$, falsifiers verificados em $[0.798, 0.945]$); Etapa 2 (corner-sampling 0/53 em $K$ não falsifica — o canal não corresponde a sub-região simples).

**Implicação:** abandonar tentativa de forma fechada universal. O paper deveria adotar postura híbrida: forma sugestiva $G_{\text{refined}}^{(2)}$ + certificação computacional sob $K_{\text{composite}}$ refinado por canal, com warning explícito sobre Canal B.

---

## 6. MissingCounterevidence — o que ainda falta procurar

1. **Calibração de $C_2$.** Buscar $C_2^* \in [0, 1]$ tal que minimize falso-negativo (FN: $G_{\text{refined}}^{(2),\text{new}} \leq 0$ mas $G_2 > 0$) sob $K_{\text{composite}}$ típico, sujeito a falso-positivo (FP: $G_{\text{refined}}^{(2),\text{new}} > 0$ mas $G_2 \leq 0$) zero em walks da Frente (c). Se nenhum $C_2$ satisfaz, a forma é estruturalmente errada.

2. **Walks adversariais em $C \in \{0.5, 1.0\}$ com seeding NÃO-rejection-uniform.** Frente (c) verificou que CMA-ES round-1 com seeding rejection-uniform falhou em $C \in \{0.5, 1.0\}$ — mas nunca foi seedado adversarialmente próximo do C2. A monotonicidade analítica resolveu a pergunta direta (mesmo counterex serve), mas walks com seed adversarial em $C = 0.5, 1.0$ poderiam revelar **outros falsifiers estruturalmente distintos** que não aparecem em $C = 2$.

3. **Calibração empírica de $\rho(A_{VV})$ em MIPs reais.** Frente (b) e (c) mencionam, nenhuma fez. Brasil 2020-2024 via IBGE: distribuição setorial de $\rho(A)$ em sub-blocos com alta automação (cloud, dados, IA). Se $\rho(A_{VV}) \geq 0.8$ aparece em economias modernas (e.g., setores tech intensivos em V), Canal B é regime futuro relevante; se $\rho(A_{VV}) < 0.7$ universalmente, é matemático mas não sociológico.

4. **Análise direcional dos 3 outros produtos de norma.** Frente (b) testou $\partial b_H/\partial c \cdot \nabla_b \chi$ (alinhamento $\sim 0.96$, tight). Os 3 outros — $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$, $\mathcal{S}_H \cdot \|A_{VH}\|$, $1/(1-\rho(K_b)) \cdot \|\eta\|$ — não foram testados. **A looseness $\sim 625\times$ no counterex tem que estar nesses 3 — particularmente $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$**. Se algum desses for tight, há esperança de bound apertado. Se todos forem loose, operator-norm é limite estrutural — bound nunca fica tight.

5. **Estender para $n_V = n_H \geq 3$.** Tudo round-2 está em $n = 2$. Se a estrutura de Canal B desaparece em alta dim (mais "espaço" para sectores diluírem $\mathcal{S}_V$), pode ser artefato dimensional. Se persiste e amplifica, paper pode ser mais ambicioso. Sem dados, fica em aberto.

---

## 7. FailureModes — modos de falha concretos

### Modo 1: $G_{\text{refined}}^{(2),\text{new}}$ vira classificador inutilmente conservador

**Cenário:** $C_2$ calibrado para fechar Canal B fica alto demais (e.g., $C_2 = 0.7$). 40-50% das $K_{\text{composite}}$ típicas que tinham $G_2 > 0$ passam a ter $G_{\text{refined}}^{(2),\text{new}} \leq 0$. Conjectura G fica formalmente válida mas vácua — antecedente quase nunca dispara.

**Custo:** paper afirma teorema/conjectura mas a forma é inutilizável para certificação operacional. Calibração $C_2$ vira buraco silencioso na cadeia.

**Sinal precoce:** medir taxa de retenção (% economias $K$-feasíveis com $G_{\text{refined}}^{(2),\text{new}} > 0$). Se cair abaixo de 70%, forma é conservadora demais.

### Modo 2: walks adversariais novos descobrem Canal C com $\varepsilon$ alto + $\rho_{VV}$ médio

**Cenário:** seedando longe do C2, CMA-ES ou random walk descobre família estruturalmente distinta de falsifiers (e.g., $\rho_{VV} \approx 0.6$ + $\varepsilon \approx 0.3$ + $\mathrm{align} \approx 1$). Termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h$ pode ou não cobrir, dependendo de magnitudes específicas.

**Custo:** $G_{\text{refined}}^{(2),\text{new}}$ falsificado em terceiro canal. Round-3 inteiro.

**Sinal precoce:** walks adversariais com seeds diversificados em $\theta$-space (não ancorados a C2). Frente (c) round-2 admitiu não fazer isto — buraco aberto.

### Modo 3: a forma analítica não generaliza para $n \geq 3$

**Cenário:** em $n_V = n_H = 3$, $\mathcal{S}_V$ matricial não é bem-aproximado por $1/(1-\rho)$ porque autovalores subdominantes contribuem material. Termo $\varepsilon \mathcal{S}_V \mathrm{align} \max_h$ vira soma de contribuições direcionais, não escalar.

**Custo:** paper afirma resultado em $n = 2$ que não estende. Limitação dimensional silenciosa.

**Sinal precoce:** rodar Frente (a) round-2 testes em $n = 3, 5$ economias amostradas. Se variabilidade direcional explode, generalização exige reformulação.

### Modo 4: resultado é mathematicamente correto mas economicamente irrelevante

**Cenário:** $\rho(A_{VV}) > 0.8$ não aparece em economias reais 2020-2026; Canal B é regime patológico de Sraffa, não regime AI-frontier. Paper "fecha gap matemático" sobre região fora-de-amostra.

**Custo:** referee de Capital & Class (ou journal mainstream) rejeita por irrelevância empírica. Paper sobrevive em SSRN como exercício formal.

**Sinal precoce:** calibração empírica MIP brasileira/internacional. Se cauda observada não toca $0.8$, paper deve enquadrar Canal B como "regime extremal teórico" e não como "regime AI-frontier".

---

## 8. AssumptionsUnderStrain — premissas implícitas não testadas

1. **$\mathcal{S}_V$ aproximado por $1/(1-(1+r_V)\rho(A_{VV}))$.** Aproximação espectral simétrica; subestima em $A_{VV}$ assimétrica/não-normal. Counterex C2 tem $A_{VV}$ near-imprimitive — desvio pode ser material. **Como testar:** computar $\mathcal{S}_V$ exato vs aproximação espectral em counterex e walks. Se desvio $> 50\%$, calibração de $C_2$ que assume aproximação fica errada.

2. **$r_V$ endógeno é razoavelmente estimado pelos solvers.** Frente (b) round-2 reporta range $r_V \in [0.05, 0.73]$ em $K_{\text{composite}}$. Se solver tem múltiplos pontos fixos ou converge para soluções não-econômicas, $r_V$ reportado pode ser artifact. **Como testar:** verificar unicidade de ponto fixo em economias com $\mathcal{S}_V$ alto; sensibilidade do $r_V$ a inicialização.

3. **Walks da Frente (c) são amostragem informativa do conjunto-falsifier.** 5 walks a partir do mesmo C2-counterex podem amostrar uma componente conexa — outras componentes ortogonais ficam invisíveis. **Como testar:** seedar walks em $\theta$ uniforme em $K + \{G_{\text{refined}} > 0\}$; comparar componentes alcançadas.

4. **A separação canal-basket vs canal-$\varepsilon$ é exaustiva.** Frente (b) round-2 afirma "dois canais analíticos distintos". Mas a cadeia $\partial \chi / \partial A_{VH}$ tem **mais de dois caminhos** quando expandida (basket via IFT, $\varepsilon$ via $\mathcal{S}_V$, e potencialmente cross-effects que aparecem em higher-order). **Como testar:** decomposição completa da derivada em todos os caminhos analíticos via grafo computacional.

5. **Encoder `sample_robust_economies` é representativo de operações.** Frente (a) round-2 mostrou $\sum b = 0.5$ exato — feature do encoder. Se MIP brasileira tem $\sum b$ variando (mais provável que constante por construção), constantes calibradas estão fora-de-amostra. **Como testar:** rodar pipeline em economias com encoder alternativo + $\sum b$ não-constante.

---

## 9. AlternativeHypotheses — hipóteses globais finais

**HA1 (regime-bound):** a implicação $G_{\text{refined}}^{(2),\text{new}}(C) > 0 \Rightarrow G_2 > 0$ vale **em regime $\mathcal{S}_V \leq \bar S$** ($\mathcal{S}_V$ moderado), com warning sobre regime AI-frontier ($\mathcal{S}_V \to \infty$). Paper deveria parametrizar por regime, não tentar afirmação universal.

**HA2 (local-vs-global):** a implicação vale **localmente** numa vizinhança de cada economia $K$-feasível típica, mas não globalmente em $K$. Paper deveria afirmar local: "para economia $\theta_0 \in K$ típica, existe $\varepsilon_{\theta_0} > 0$ tal que para todo $\theta$ com $\|\theta - \theta_0\| < \varepsilon_{\theta_0}$, a implicação vale". Forma técnica: certificado de robustez por economia, não teorema universal.

**HA3 ($C$ não-constante):** a forma "$G_{\text{refined}}^{(2)} = (\ldots) - C \cdot (\ldots)$" é estruturalmente errada por encapsular efeito divergente em constante. Forma correta é $G_{\text{refined}}^{(2)} = (\ldots) - f(\mathcal{S}_V, \rho(A_{HH}), \ldots) \cdot (\ldots)$ com $f$ função explícita das primitivas. Esta é versão forte da Critic-H4.

**HA4 (Conjectura G falsa em slice operacional):** sem hipóteses adicionais que ninguém articulou, a Conjectura G simplesmente é falsa no slice operacional. Paper deveria abandonar forma fechada e ficar com:

- (i) certificação computacional sob $K_{\text{composite}}$ refinado por canal (multiclause);
- (ii) forma sugestiva $G_{\text{refined}}^{(2)}$ ou $G_{\text{refined}}^{(2),\text{new}}$ como heurística operacional, com 0% FP em sample restrito + falsificação documentada no slice $\rho_{VV} \to 1$;
- (iii) Conjectura G permanece programa aberto.

**Discriminação entre HA1-HA4 a partir dos dados:** os dados das três Frentes round-2 são consistentes com HA1, HA3 e HA4. Não discriminam. HA2 é menos provável dado que walks da Frente (c) mostram que canal "viaja" longe do counterex C2 mantendo $G_{\text{refined}}^{(2)}$ original positivo — sugere obstrução não-local. **Eu apostaria HA1 ou HA4 como leitura final.**

---

## 10. WhatWouldChangeMyMind

Mudaria minha análise a favor da tese refinada (Critic-H4 + cláusula composta) se:

1. **Calibração mostra $C_2^* \in (0, 0.5)$ que satisfaz simultaneamente:** $G_{\text{refined}}^{(2),\text{new}} \leq 0$ em 100% dos walks Canal B (incluindo $\rho_{VV} = 0.798$) E $G_{\text{refined}}^{(2),\text{new}} > 0$ em $\geq 90\%$ das $K$-feasíveis típicas onde $G_2 > 0$. Isto seria evidência forte de que a forma está estruturalmente correta.

2. **Análise direcional dos 3 produtos de norma restantes mostra alinhamento $> 0.9$ em pelo menos um dos canais críticos.** Confirmaria que o bound LEMA pode ficar tight com mais trabalho — não é estrutural-loose por construção.

3. **Walks adversariais com seeds não-C2 não descobrem novos canais.** Se random walks a partir de $\theta$ uniformemente amostrado em $K + \{G_{\text{refined}}^{(2),\text{new}} > 0\}$ não acham falsifiers em $\geq 5000$ steps total, evidência forte de que Canal B + nova forma cobrem o espaço operacional.

4. **MIP empírica brasileira mostra $\rho(A_{VV}) \in [0.7, 0.95]$ em sub-setores tech.** Confirmaria relevância sociológica de Canal B (regime AI-frontier real, não patológico).

Mudaria contra a tese refinada (em direção a HA4 — abandonar forma fechada) se:

1. **Walks adversariais com seeds diversificados acham 3+ canais estruturalmente distintos.** Cada canal exige termo separado em $G_{\text{refined}}^{(2)}$; forma vira soma de muitos termos com calibrações conflitantes.

2. **Calibração de $C_2$ é fundamentalmente impossível** (constraints (a) e (b) em §1 são inconsistentes para todo $C_2$).

3. **Estender para $n_V \geq 3$ destrói a aproximação $\mathcal{S}_V \approx 1/(1-(1+r_V)\rho_{VV})$.** Forma analítica não generaliza.

---

## 11. Síntese cruzada — declaração final na paper-en-part1.tex

Após três rounds de attack + dois rounds de crítica, a Conjectura G no slice operacional ($\varepsilon > 0$, $b_H$ endógena) sobreviveu em forma diminuída. O paper deveria afirmar honestamente:

### Estado da Conjectura G operacional

**(a) Conjectura G no slice estático ($\varepsilon = \pi_H = 0$):** sustentada empiricamente. Frente $\delta$ + Frente (a) round-2 mostram $G_2^{\text{static}} > 0$ em $K_{\text{composite}}$ + perturbações. Pode ser elevada a teorema condicional sob hipóteses copositivity-clássicas, ou conjectura empírica forte com 100% specificity em sample $K + B_\sigma$.

**(b) Conjectura G no slice operacional, $\rho_{VV}$ moderado ($\leq 0.85$ ou composto $\leq 0.85$):** **conjectura empírica condicional** com 0% FP em sample $K_{\text{composite}}$ típico. Não é teorema; não há prova fechada.

**(c) Conjectura G no slice operacional, regime $\rho_{VV} \to 1$ ou $\mathcal{S}_V \to \infty$:** **falsificada** via Frente (c) — counterex C2 + extensões via random walk até $\rho_{VV} = 0.798$ (verificado).

### Forma da declaração no paper

Sugestão concreta:

> **Conjecture G (operational slice).** Let $K_{\text{composite}}^{\dagger}$ denote $K_{\text{composite}}$ augmented by the spectral constraint $(1+r_V)\rho(A_{VV}) \leq \rho_{\text{compose}}^{*} < 1$ for some heuristic $\rho_{\text{compose}}^{*} \in [0.80, 0.85]$. There exists a refined surrogate
> $$
> G_{\text{refined}}^{(2),\text{new}}(\theta; C_1, C_2) := (1 - \max_h)\chi_0 - C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h - C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h,
> $$
> conjectured to satisfy: there exist constants $(C_1, C_2)$ such that, for $\theta \in K_{\text{composite}}^{\dagger}$, $G_{\text{refined}}^{(2),\text{new}}(\theta) > 0$ implies $G_2(\theta) > 0$.
>
> **Remark (status epistemological).** Conjecture G in this form is **open** and refers to programme, not theorem. Three rounds of stress test (Frentes 06–11, 13–15) document:
>
> - (i) **Empirical support** in $K_{\text{composite}}^{\dagger}$: 0 false positives in 200+ economies sampled (Frentes 06–08).
> - (ii) **Falsification** in regime composto $> 0.95$ via CMA-ES (Frente 11, counterex C2.0).
> - (iii) **Residual gap.** Random walks from C2.0 (Frente 15) verify falsifiers extending to $\rho_{VV} = 0.798$. Whether these walks remain within or outside the spectral clause depends on how endogenous $r_V$ varies along the walk (data not directly recorded). Under the conservative assumption that $r_V$ is preserved by perturbation, walks at $\rho_{VV} = 0.798$ have composto $\approx 0.81$ — **passing any clause $\rho_{\text{compose}}^* \geq 0.82$**. **No single-clause threshold over the composite cleanly excludes all verified Channel B walks while preserving substantial $K_{\text{composite}}$ coverage.**
> - (iv) **Calibration of $(C_1, C_2)$ is open.** Heuristic values $C_1 = 0.5, C_2 = 1$ exclude the C2-counterex by construction but conservative-degrade on typical $K_{\text{composite}}$ economies. Joint calibration minimizing FN+FP is a continuation programme.
>
> **Two failure channels are documented:**
>
> - **Channel A** (Frente 06): high $\pi_H$ + concentrated basket — outside $K_{\text{composite}}^{\dagger}$ by construction (max-share clause).
> - **Channel B** (Frentes 11, 15): low $\pi_H$ + high $\mathcal{S}_V$ via $(1+r_V)\rho(A_{VV}) \to 1$ — the spectral clause $\rho_{\text{compose}}^* \leq 0.85$ excludes the base C2 counterex (composto $0.97$) but **does not exclude verified random-walk extensions at $\rho_{VV} \in [0.798, 0.85]$**. Refinement of $K_{\text{composite}}^{\dagger}$ to fully exclude Channel B requires either (a) multidimensional clauses (spectral + non-imprimitive + non-degenerate basket) or (b) explicit incorporation of $\varepsilon \mathcal{S}_V$ into the surrogate as in $G_{\text{refined}}^{(2),\text{new}}$. **Both routes are open.**

Esta declaração:
- **Não afirma teorema** onde não há prova.
- **Documenta os dois canais** explicitamente como modos de falha conhecidos.
- **Admite gap residual** entre cláusula composta e walks Canal B.
- **Promove a forma refatorada** como heurística operacional, com calibração marcada como aberta.

### O que sobreviveu vs ainda frágil

**Sobreviveu (sólido para o paper):**
- Conjectura G estático (independente).
- Forma sugestiva $G_{\text{refined}}^{(2),\text{new}}$ com termo $\varepsilon \mathcal{S}_V$ explícito.
- Cláusula composta $(1+r_V)\rho(A_{VV}) \leq \rho^*_{\text{compose}}$ em $K_{\text{composite}}^{\dagger}$.
- Diagnóstico dos dois canais (A: basket-driven; B: $\varepsilon$-driven).
- Counterex C2.0 como demonstração honesta da falsificação no slice operacional irrestrito.
- Empirical specificity 100% em $K_{\text{composite}}^{\dagger}$ (com cláusula composta) — substituindo a "100% specificity em $K_{\text{composite}}$" do round 1 que era artefato amostral.

**Ainda frágil (programa aberto, declarar honestamente):**
- Calibração conjunta $(C_1, C_2)$ — pode ser inconsistente.
- Walks Canal B em $\rho_{VV} \in [0.798, 0.85]$ — gap residual entre cláusula composta de Frente (b) e falsifiers de Frente (c).
- Generalização $n_V, n_H \geq 3$ — não testada.
- Calibração empírica $\rho(A_{VV})$ em MIPs reais — não feita.
- Análise direcional dos 3 produtos de norma restantes na cadeia $C_{\text{theo}}$ — não feita.
- $C_2$ uniforme ou função explícita das primitivas — não decidido.

---

## 12. Memo final ($\sim 320$ palavras)

**Veredicto FINAL por Frente:**

**Frente (a):** Round-2 entregou downgrade honesto. Round-1 teorema rejeitado; sobrevive como diagnóstico discriminador estático/operacional + isolamento numérico de magnitude do termo $\varepsilon \mathcal{S}_V$. Conteúdo novo vs Frente $\delta$ + $\beta_2$ é ~30% (magnitude do canal); restante é confirmação numérica. **Recomendação:** incluir no paper como diagnóstico ($G_2^{\text{static}} > 0$ no counterex; quebra é puramente operacional), não como teorema.

**Frente (b):** Round-2 entregou refatoração estrutural correta + diagnóstico do gargalo errado. LEMA round-1 era estrutural mas vácuo no counterex (1250x loose); Round-2 mostrou que canal IFT-basket é benigno e canal $\mathcal{S}_V$ é o real gargalo. Cláusula composta $(1+r_V)\rho(A_{VV}) \leq \rho^*_{\text{compose}}$ é proposta correta de framing — **mas threshold $0.90$ não cobre walks Canal B em $\rho_{VV} = 0.798$ verificados pela Frente (c)**, e descer threshold para $0.85$ ou $0.80$ tampouco cobre dependendo de como $r_V$ varia ao longo do walk (dado não armazenado em `15-randomwalk-results.json`). Há gap real entre (b) e (c) que o paper precisa registrar. **Recomendação:** incluir bound estrutural como existência (estrutura matricial explícita), não como tightness; cláusula composta com $\rho^*_{\text{compose}}$ heurístico $\in [0.80, 0.85]$ — e **admitir explicitamente que cláusula simples sobre composto não fecha gap residual**. Forma correta é warning + open programme.

**Frente (c):** Round-2 entregou inversão diagnóstica + $C$-monotonicidade analítica. Inversão: Canal B não é "corner $(\rho_{VV}, \pi_H)$" — é variedade tortuosa estruturalmente conectada ao C2 base, com falsifiers verificados em $\rho_{VV} = 0.798$. **Cláusula simples sobre $\rho_{VV}$ não fecha**; refinamento exige multiclause OU forma refatorada. **Recomendação:** Frente (c) é a frente mais sólida; ancorar narrativa do paper na falsificação verificada e no diagnóstico Canal B = variedade estrutural. Honestidade epistêmica.

**Recomendação para Frente Integradora:**

1. **Adotar postura HA4-leaning:** nenhum single-clause threshold sobre $(1+r_V)\rho(A_{VV})$ fecha cleanly Canal B. Forma honesta é cláusula composta heurística (e.g., $\rho^*_{\text{compose}} = 0.85$, conservador) + warning explícito de que walks na Frente (c) verificam falsifiers até $\rho_{VV} = 0.798$ que **podem ou não ser excluídos pela cláusula** dependendo de $r_V$ na trajetória — programa aberto.
2. Promover $G_{\text{refined}}^{(2),\text{new}}$ como conjectura aberta com $(C_1, C_2)$ a calibrar; **não afirmar teorema**. Calibração é a obstrução material principal — pode ser inconsistente.
3. Documentar Canal A e Canal B como falsificadores conhecidos; falsificação no slice operacional irrestrito explícita.
4. Substituir "specificity 100% em $K_{\text{composite}}$" por "specificity 100% em $K_{\text{composite}}^{\dagger}$ com $\rho^*_{\text{compose}}$ heurístico" — registrar que valor de $\rho^*$ é proposta, não calibração final.
5. Listar 6 obstáculos abertos como programa explícito: (a) calibração $(C_1, C_2)$; (b) walks $\rho_{VV} \in [0.798, 0.85]$ — gap entre (b) e (c); (c) $r_V$ ao longo de walks (não armazenado, refazer); (d) generalização $n \geq 3$; (e) calibração empírica MIP real; (f) análise direcional dos 3 produtos restantes.

A Conjectura G operacional sobrevive, **diminuída e honesta**. Status: conjectura empírica condicional + falsificação no regime $\rho_{VV} \to 1$ documentada + programa de calibração explícito + admissão de gap residual entre cláusula composta e walks Canal B. Não é teorema. Esta é a forma honesta após 3 rounds de attack + 2 critics. Tentativa de fechar via single-clause é band-aid; tentativa de fechar via refatoração de $G_{\text{refined}}^{(2)}$ é candidato razoável mas com calibração não-resolvida.
