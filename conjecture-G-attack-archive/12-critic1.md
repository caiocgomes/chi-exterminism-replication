# Critic 1 — Stress-test do round-2 das Frentes (a), (b), (c)

**Status: 2026-04-30. Postura:** assumir que cada Frente está, em algum nível, errada ou superestimando o que entrega. Procurar onde quebra. Concordância só após esgotar ataques.

---

## Frente (a) — Hipótese espectral via Neumann

### Premissa central a atacar

A Frente afirma um "TEOREMA fechado" via $\kappa = 1$ universal de Neumann positivity, e classifica a hipótese espectral original como "overkill". A reformulação proposta substitui $(1 - \max_h)$ por $\min_h b_h$ no denominador do bound de $G_2^{\text{static}}$. Dois problemas materiais:

**(a.1) "Teorema fechado" $\neq$ progresso analítico real.** O argumento $Mb \geq b$ por positividade da série de Neumann é **literalmente uma linha**. Se isso já fechasse Passo 1 do setup 07, a Frente 08 teria identificado como gargalo a Sraffa inverse — e não o fez. A Frente 08 documenta explicitamente em §5.2 que o problema é

> "$\tilde b_{j_{\min}} = \sum_h M_{j_{\min}, h} b_h$ pode ficar arbitrariamente pequeno se $A_{HH}$ tem estrutura quase-redutível separando $j_{\min}$ do suporte de $b_H$."

A Frente (a) responde: "Mb >= b é trivial; logo $\tilde b_{j_{\min}} \geq b_{j_{\min}}$." Mas **isso não contradiz a observação de Frente 08**: se $b_{j_{\min}} \to 0$, então $\tilde b_{j_{\min}} \to 0$ também. A cota $\kappa = 1$ é compatível com $\tilde b_{j_{\min}}$ indo a zero — só impede que vá negativo.

A própria Frente (a) admite isso em §4.3: "para $b_H = (0.6, 0.39, 0.01)$, $1 - \max\text{-share} = 0.40$ mas $b_{\min} = 0.01$ — ratio $= 0.025$." Ou seja: o denominador novo é estruturalmente menor que o antigo no regime adversarial. **A Frente (a) reescreveu o bound, não fechou o gap.**

**(a.2) Reformulação "estruturalmente correta" é relabeling.** A reescrita $G_2^{\text{static}} \geq c_1' \cdot \min_h b_h \cdot \chi_0$ é matematicamente verdadeira via Neumann — mas o paper precisa que o lado direito seja **bounded away from zero em $K_{\text{composite}}$**. Se $\min_h b_h$ pode ir a $\sim 0.05$ ou menos no slice operacional ($n_H \geq 3$), o bound fica vácuo: $G_2^{\text{static}} \geq c_1' \cdot 0.05 \cdot \chi_0$ é uma constante muito menor. Substituir o denominador piora a cota onde ela mais importa.

A defesa "$\min_h b_h$ é o objeto correto" só vale se também houver bound inferior **operacional** sobre $\min_h b_h$. Frente (a) não fornece. Sem isso, é troca de obstrução por outra obstrução.

**(a.3) "Encoder-específico" é um buraco mal-disfarçado.** §4.2 admite que $c_1 = 0.126$ depende de $\sum b \approx 0.5$ que é *feature do encoder de `sample_robust_economies`*, não de viabilidade reprodutiva. Em outras palavras: o bound do paper depende de uma escolha de normalização de implementação. Isto é **falha estrutural**, não detalhe técnico. Calibração empírica em economias reais (e.g., dados Magalu, IBGE) usaria normalização diferente — o $c_1$ pode mudar duas ordens de magnitude.

### Premissas frágeis

1. $A \geq 0$ entrywise e $\beta \rho(A) < 1$. **OK estruturalmente** — Sraffa-Marx requer isso. Não é frágil.
2. **A reformulação $\min_h b_h$ resolve o problema dimensão-livre.** FRÁGIL — a obstrução de $b_{j_{\min}} \to 0$ é a mesma obstrução de $\tilde b_{j_{\min}} \to 0$ via Neumann com $\kappa = 1$. Apenas relocada.
3. **Encoder $\sum b \approx 0.5$ é "feature do paper".** FRÁGIL — depende de uma escolha de implementação.

### Contraexemplo potencial

Construir economia $n_H = 3$ em $K_{\text{composite}}$ com $b_H = (0.55, 0.43, 0.02)$ e $A_{HH}$ irredutível primitiva com gap pequeno entre Perron e subdominante: $\min_h b_h = 0.02$, $\tilde b_{j_{\min}} \in [0.02, 0.05]$ via Neumann. Computar $G_2^{\text{static}}$ — se ficar abaixo de $c_1 \cdot 0.02 \cdot \chi_0$ com $c_1 = 0.126$, o bound novo é vácuo. Se $G_2^{\text{static}}$ for negativo, o lema cai inteiro. Frente (a) não testou.

### Hipóteses alternativas

- A reformulação é progresso de notação, não de substância. O paper deveria reportar honestamente "Passo 1 fechado em $n_H = 2$ encoder-específico; em aberto para $n_H \geq 3$".
- A obstrução real é que $G_2^{\text{static}}$ não tem cota inferior dimensão-livre em **nenhuma** combinação de $\max_h, \min_h, \chi_0$ — depende da estrutura conjunta espectral de $A_{HH}$ e da distribuição de $b_H$.

---

## Frente (b) — Schur-complement / operator-norm

### Premissa central a atacar

A Frente afirma "LEMA condicional" entregando bound operator-norm explícito para $C$, com $\rho(K_b) < 1$ verificado em 100% e $C_{\text{theo}}/C_{\text{emp}} \approx 85\times$. Três problemas:

**(b.1) O "LEMA" é vácuo se a constante é 85× loose.** A prova de utilidade prática do bound depende de tightness. Se $C_{\text{theo}}$ mediana é 22 e $C_{\text{emp}}$ mediana é 0.26, a "estrutura matricial explícita" é ornamental: o paper consegue a mesma utilidade afirmando "$C$ existe e é finito sob $K_{\text{composite}}$, é função de $\rho(A_{VV}), \rho(A_{HH}), \rho(K_b), \alpha_H, \pi_V$" sem expressar a fórmula. Frente (b) não destrava nada que o paper não pudesse afirmar via dimensional analysis.

A defesa "ganho qualitativo é a estrutura explícita em $\rho(A_{VV})$" é fraca: a estrutura já estava implícita no setup 07 via $\|(I - (1+r_V)A_{VV})^{-1}\|$ no Passo 3. Não é descoberta nova.

**(b.2) Herda $c_1$ não-resolvido — é meta-condicional, não condicional.** §6 declara: "a constante $c_1$ no denominador é a mesma cota inferior dimensão-livre identificada como gargalo na Frente 08; sem hipótese espectral... cota é ~85x mais frouxa." Em outras palavras: o LEMA condicional **não fecha nada novo**. Pressupõe o que Frente 08 e Frente (a) tentaram fechar e falharam. É bound condicional ao bound condicional anterior — dois níveis de "se a obstrução de fundo for resolvida, então..."

**(b.3) $\rho(K_b) < 1$ em 100% colide frontalmente com Frente (c).** Frente (b) declara $\rho(K_b) < 1$ "empiricamente robusto" baseado em 200 economias $K_{\text{composite}}$ com mediana 0.43, max 0.87. Mas o counterex de Frente (c) tem $\rho(A_{VV}) = 0.945$. **Frente (b) deveria recomputar $\rho(K_b)$ no counterex C2.0 e nas perturbações $\sigma=0.05$**. Se $\rho(K_b) \to 1$ no counterex, o bound operator-norm via $1/(1 - \rho(K_b))$ explode — e o "LEMA condicional" perde sua hipótese-pivot.

A não-cobertura do counterex Canal B é uma omissão crítica: a amostra dos 200 economias era *exatamente* a mesma família que Frente 08 usou (`sample_robust_economies` + filtros), que Frente 08 já reconheceu não cobrir CMA-ES adversarial.

**(b.4) Operator-norm é estrutural-loose, não bug.** §6 admite "perda de tightness é estrutural, não bug — o operator-norm pega pior-caso direcional em cada fator multiplicativamente." Isto significa: **o método de prova é incapaz de entregar $C$ apertado**. Não é refinamento de Round-2 que resolve; é limitação intrínseca da abordagem operator-norm. O bound não vai de 85× para 2× com mais trabalho.

### Premissas frágeis

1. $\rho(K_b) < 1$ universal em $K_{\text{composite}}$. FRÁGIL — não testado no Canal B (counterex Frente c).
2. $c_1 \approx 0.126$ uniforme em $K$ herdado de Frente 08. FRÁGIL — Frente (a) já mostrou que esse $c_1$ é encoder-específico em $n_H = 2$.
3. **A composição multiplicativa de Sraffa $\times$ IFT-inverse $\times$ alignment converge.** FRÁGIL — sob $\rho(A_{VV}) \to 1$, $\mathcal{S}_V \to \infty$ e o produto pode divergir mesmo com $\rho(K_b)$ controlado.

### Contraexemplo potencial

Computar $\rho(K_b)$ no counterex `11-counterex-C2.0.json`. Se $\rho(K_b) > 0.9$ ou $1/(1-\rho(K_b)) > 30$, o bound de Frente (b) é trivialmente válido mas vazio (predicta $C \to \infty$). Mais grave: se $\rho(K_b) > 1$ no counterex (o que IFT diz não acontecer sob viabilidade — mas viabilidade não foi testada **conjuntamente** com $\rho(A_{VV}) \to 1$), o LEMA cai estruturalmente.

### Hipóteses alternativas

- O "LEMA condicional" é um placeholder narrativo. O paper deveria reportar: bound operator-norm existe mas é frouxo por ~85×; tightness exige análise direcional não-dimension-free.
- $C$ não é constante — é função explícita de $\rho(A_{VV})$, divergindo na fronteira de viabilidade. A forma atual de $G_{\text{refined}}^{(2)}$ é mal-formada por assumir $C$ constante.
- O canal B revela que $C$ não absorve corretamente o efeito $\varepsilon \cdot (1+r_V)/(1-\rho(A_{VV}))$ — refatorar $G_{\text{refined}}^{(2)}$ adicionando termo $\varepsilon \mathcal{S}_V$ explicitamente, em vez de empacotar tudo em $C$.

---

## Frente (c) — CMA-ES adversarial

### Premissa central a atacar

A Frente declara FALSIFIER FOUND para $C = 2.0$, robustez 17/24 sob $\sigma = 0.05$, e dois canais de quebra documentados. É a frente mais empiricamente sólida das três; pontos de tensão:

**(c.1) $\sigma = 0.05$ é small. 17/24 = 70.8% pode não sobreviver $\sigma = 0.10$.** Frente 08 usou $\sigma = 0.08$. Frente 06 não foi explicitada aqui. **Que fração das perturbações $\sigma = 0.10$ ou $\sigma = 0.15$ ainda falsificam?** Se a robustez cair de 70.8% para, digamos, 30% sob $\sigma = 0.10$, o counterex pode estar em uma camada fina perto da fronteira de viabilidade — não é exatamente "patológico" mas também não é "região robusta de medida positiva". Frente (c) não testou em escala maior de $\sigma$.

Análogo: perturbações Gaussianas multiplicativas i.i.d. são uma direção específica. **Perturbações estruturais** — variar apenas $\rho(A_{VV})$ mantendo o resto, ou apenas $\pi_H$ — testariam se o canal B é "uma direção" ou "uma variedade". Frente (c) não fez. O counterex pode ser sensível a uma combinação muito específica que sobrevive a perturbação multiplicativa coordenada-a-coordenada (que preserva ratios) mas quebra sob perturbação que muda topologia (e.g., zerar $A_{VV}[1,0]$).

**(c.2) Canal B com $\rho(A_{VV}) = 0.945$ é realisticamente calibrável?** O counterex tem $A_{VV}[1,1] = 0.945$ e $A_{VV}[0,0] = 0.025$ — sector V[1] é quase auto-suficiente, V[0] é quase descartável. Em economia real:
- $\rho(A_{VV}) \to 1$ significa a região V está em fronteira de viabilidade reprodutiva — qualquer choque destabiliza. Não é regime estacionário.
- $A_{VV}$ near-imprimitive com diagonal dominante extrema (0.945 vs 0.025) é uma distribuição sectorial muito assimétrica.

A pergunta a tensionar: o paper Marx-exterminismo afirma fenômenos sobre **economia real moderna** (alta automação, $V$ crescendo). Em economia real, $\rho(A_{VV}) = 0.945$ é (i) plausível (economia altamente automatizada na fronteira), ou (ii) regime patológico de Sraffa near-saturação onde análise linear local quebra de qualquer modo? Se (ii), o counterex é matemático mas não sociológico — Frente (c) deveria documentar.

**Calibração empírica:** Brasil ~2024, intermediate input ratios via IBGE/MIP têm $\rho(A) \in [0.6, 0.8]$ típico. $\rho = 0.945$ é cauda. Mas Magalu setores de tecnologia/dados podem ter ratios mais altos (cloud reusing cloud reusing cloud).

**(c.3) $C = 0.5, 1.0$ best_obj $\approx +7 \times 10^{-5}$ — interpretação alternativa.** §4.3 afirma "CMA-ES está se aproximando da fronteira e cruzaria com mais evals — evidência circunstancial de que a implicação também falha para $C = 0.5, 1$". Hipótese alternativa: best_obj baixo é **artefato de seeding feasível**. Os 5 seeds vinham todos da mesma região do $\theta$-space (rejeição de $\mathcal{N}(0, 1.5I)$ em $K \cap \{G_{\text{refined}} > 0\}$). Se a fronteira de Canal B é direção rara que rejeição uniforme não amostra bem, CMA-ES com $\sigma_0 = 0.2$ não chega lá em 800 evals.

A solução correta seria seeding **adversarial** — começar de near-Canal-B para $C = 0.5, 1.0$ (e.g., usar o counterex C2 como x0, ajustar para satisfazer $G_{\text{refined}}^{(2)}(C=0.5) > 0$). Se ainda assim CMA-ES não falsifica, evidência fica mais forte. Como não foi feito, a leitura "$C = 1$ é fronteiriço" é especulativa.

**(c.4) Apenas 1 falsifier em 12180 evals — taxa de descoberta baixa.** Se o canal B fosse "de medida positiva no slice operacional", esperaríamos 5/15 runs (uma por seed em $C = 2$) acharem falsificadores, não 1/15. Que 14/15 runs não acharam pode indicar que canal B é **fino** na topologia $K_{\text{composite}}$ — ou que CMA-ES com $\sigma_0 = 0.2$ não explora globalmente. Frente (c) não distingue essas hipóteses.

### Premissas frágeis

1. Robustez $\sigma = 0.05$ generaliza para $\sigma$ maior. FRÁGIL — não testado.
2. Canal B é "estrutural" (não patológico). FRÁGIL — $\rho(A_{VV}) = 0.945$ é cauda; calibração empírica não foi conduzida.
3. Best_obj $\approx 10^{-5}$ em $C = 0.5, 1$ é evidência de fronteira. FRÁGIL — pode ser artefato de seeding.

### Contraexemplo / extensão potencial

(i) Rerun robustez com $\sigma = 0.10, 0.15$. Se taxa de falsificação cai abruptamente, counterex é fino.
(ii) Rerun CMA-ES em $C = 0.5, 1.0$ com seeding adversarial perto de Canal B. Se ainda não falsifica, conjectura nessas $C$ é robusta.
(iii) Calibração: estimar $\rho(A_{VV})$ em MIP brasileira 2020-2024. Se cauda observada $< 0.85$, Canal B é matematicamente válido mas economicamente fora-de-amostra.

### Hipóteses alternativas

- Canal B é estrutural-mas-raro: existe em medida positiva mas pequena no slice operacional. Refinamento de $K_{\text{composite}}$ com $\rho(A_{VV}) \leq 0.85$ resolveria sem perda significativa de cobertura empírica.
- A implicação é universalmente falsa, mas com folga muito pequena fora de $K \cup \{\rho_{VV} \to 1\}$. Frente 08 confundiu folga pequena com folga zero.
- $G_{\text{refined}}^{(2)}$ é candidato mal-formado: $C$ deve absorver $\varepsilon \mathcal{S}_V$ explicitamente; com isso, "Canal B" some.

---

## Síntese cruzada — o que sobrevive a (a) + (b) + (c)

### O que pode ser afirmado honestamente após as três Frentes

1. **Hipótese espectral literal de Frente 08 (cota $\min[Mb] \geq \kappa \min b$) é resolvida trivialmente** via Neumann. A obstrução de Passo 1 não é espectral — é dimensional na cesta. Mas isso não fecha o gap analítico: relocou a obstrução de $A_{HH}$ para $b_H$.

2. **Existe estrutura matricial explícita do bound de $C$** via operator-norm + IFT. Mas ela é frouxa por ~85× e herda o gap não-resolvido de $c_1$. É expressão narrativa, não certificação quantitativa.

3. **A implicação $G_{\text{refined}}^{(2)}(C) > 0 \Rightarrow G_2 > 0$ está falsificada** para $C = 2.0$ dentro de $K_{\text{composite}}$ via CMA-ES. Robusta sob $\sigma = 0.05$ (17/24 = 70.8%). **A "specificity 100%" de Frente 08 é artefato amostral e deve ser desqualificada do paper.**

4. **Existem dois canais de quebra**:
   - Canal A (Frente 06): high $\pi_H$ + max_share $\to 1$ + concentrated basket. Fora de $K_{\text{composite}}$ atual.
   - Canal B (Frente 11): low $\pi_H$ + $\rho(A_{VV}) \to 1$ + near-imprimitive $A_{VV}$. **Dentro** de $K_{\text{composite}}$ atual.

5. **A Conjectura G no slice operacional permanece aberta.** Forma sugestiva $G_{\text{refined}}^{(2)}$ requer refatoração — pelo menos para absorver $\varepsilon \mathcal{S}_V$ ou $\rho(A_{VV})$ explicitamente.

### Hipóteses alternativas globais que também explicam os dados

**H1.** A implicação $G_{\text{refined}}^{(2)} \Rightarrow G_2$ requer $\rho(A_{VV})$ controlado, não apenas $\rho(A_{HH})$. $K_{\text{composite}}$ está mal-formado por omitir cláusula sobre $\rho(A_{VV})$.

**H2.** A "constante" $C$ não é constante — é função de $\rho(A_{VV})$ e diverge na fronteira de Sraffa-V. A forma do paper $G_{\text{refined}}^{(2)} = (1 - \max_h)\chi_0 - C \cdot \mathrm{align} \cdot \pi_H \cdot \max_h$ é estruturalmente errada por encapsular efeito divergente em constante.

**H3.** $K_{\text{composite}}$ é mal-formado: precisa de cláusulas adicionais (e.g., $\rho(A_{VV}) \leq \rho^*$ + $\rho(K_b) \leq \rho^{**}$ + cesta não-degenerada $\min_h b_h \geq b^*$), não apenas refinamento de $C$.

**H4.** O candidato $G_{\text{refined}}^{(2)}$ é inadequado para o slice operacional inteiro — outra forma é necessária. Talvez algo como
$$
G_{\text{refined}}^{(2),\text{new}} := (1 - \max_h)\chi_0 - C_1 \mathrm{align} \pi_H \max_h - C_2 \varepsilon \mathcal{S}_V \mathrm{align} \max_h.
$$
Frentes (a) + (b) + (c) **discriminam pouco** entre H2, H3, H4. As três alternativas são consistentes com os dados.

---

## Implicações para o paper (round 2)

### Para `def:K-composite`

- Adicionar cláusula $\rho(A_{VV}) \leq \rho^*$ (sugestão $\rho^* = 0.85$ baseado em folga vs counterex 0.945).
- Adicionar cláusula $\min_h b_h \geq b^*$ ou explicitar normalização $\sum_h b_h \in [c, C]$.
- **Sem isso**, Conjectura G no slice operacional permanece falsificada via Canal B.

### Para `rem:G-programme`

- Documentar Canal A e Canal B explicitamente como "dois canais conhecidos de quebra".
- Afirmar Conjectura G como conjectura aberta com $K_{\text{composite}}$ refinado, não como resultado certificado.
- Promover $G_{\text{refined}}^{(2)} > 0 \Rightarrow G_2 > 0$ a **conjectura empírica condicional** com 0 FP em sample $K + B_\sigma(\text{contraex Canal A})$, e **falsificada** em direção CMA-ES Canal B.

### Para a "specificity 100%" de Frente 08

- **DESQUALIFICAR** do paper. Substituir por: "specificity 100% em sample restrito que cobre Canal A; falsificada em Canal B (Frente 11)". A diferença é estrutural.

---

# Memo final (~310 palavras)

**Veredicto por Frente:**

**Frente (a): NEEDS REFINEMENT.** $\kappa = 1$ via Neumann é matematicamente correto mas é tautologia disfarçada de teorema. A reformulação $\min_h b_h$ no denominador troca uma obstrução por outra: o gap dimensão-livre não fecha em $n_H \geq 3$ — apenas se reloca da estrutura espectral de $A_{HH}$ para a distribuição da cesta. O fechamento "encoder-específico" em $n_H = 2$ depende de feature de implementação ($\sum b \approx 0.5$), não de viabilidade. **Round 2 deve atacar:** (i) bound inferior operacional sobre $\min_h b_h$ em $K_{\text{composite}}$ ou em $K$ refinado; (ii) testar a reformulação no counterex Canal B antes de promover ao paper; (iii) abandonar a leitura "Passo 1 fechado" — está fechado em sub-caso muito restrito.

**Frente (b): NEEDS REFINEMENT.** LEMA é vácuo (85× loose), herda $c_1$ não-resolvido, não cobre Canal B. Operator-norm é estrutural-loose por construção — round 2 não conserta. **Round 2 deve atacar:** (i) recomputar $\rho(K_b)$ no counterex Canal B e nas perturbações $\sigma = 0.05$ — se $\rho(K_b)$ explode, LEMA cai inteiro; (ii) tentar análise direcional (alinhamento de $\partial b_H/\partial c$ com $\nabla_b\chi$) que dê tightness $< 5\times$; (iii) refatorar $G_{\text{refined}}^{(2)}$ para absorver $\varepsilon \mathcal{S}_V$ explicitamente em vez de empacotar em $C$.

**Frente (c): DEFENSIBLE.** FALSIFIER é genuíno e robusto sob perturbação $\sigma = 0.05$. Diagnóstico Canal B é estrutural. **Round 2 deve atacar:** (i) robustez sob $\sigma = 0.10, 0.15$ e perturbações estruturais (não-multiplicativas); (ii) calibração: $\rho(A_{VV}) = 0.945$ aparece em economia real ou é regime patológico? (iii) seeding adversarial em $C = 0.5, 1.0$ para testar se eles também caem ou se são genuinamente robustos; (iv) refinar formulação de $G_{\text{refined}}^{(2)}$ ou $K_{\text{composite}}$ para Canal B sumir, e re-testar. **Frente (c) é a única que entrega evidência forte; (a) e (b) são teatro de prova.**
