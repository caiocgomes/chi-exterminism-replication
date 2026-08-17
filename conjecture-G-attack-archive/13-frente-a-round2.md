# Frente (a) — Round-2: resposta a Critic 1

**Status: 2026-04-30. Headline:** Critic 1 está substantivamente certo. $\kappa = 1$ via Neumann é tautologia disfarçada e a reescrita $\min_h b_h$ é relabeling em $n_H = 2$ — porque $\min_h b_h \equiv (1 - \max_h\text{-share}) \cdot \sum_h b_h$ identicamente em $n_H = 2$. Round-1 declarou "fecha em $n_H = 2$" descrevendo a coincidência aritmética entre os dois denominadores. **O que sobrevive:** Frente (a) é informativa não como teorema da implicação completa, mas como discriminador que **separa o slice estático do operacional** — e o counterex C2.0 confirma esse uso. **O que cai:** a recomendação ao paper de "trocar denominador" não resolve nada; ambos colapsam em $n_H \geq 3$.

## 1. O que Critic 1 acertou

(a.1) **$\kappa = 1$ é tautologia disfarçada.** Confirmado. A propriedade $Mb \geq b$ vale por positividade de série de Neumann, mas não impede $\tilde b_{j_{\min}} \to 0$ junto com $b_{j_{\min}} \to 0$. A obstrução do setup 07/08 não desaparece: ela é a obstrução $b_{j_{\min}} \to 0$, agora explícita em $b_H$ em vez de implícita em $A_{HH}$. Isto é informação útil (move a atenção para a estrutura da cesta), mas é diagnóstico, não fechamento.

(a.2) **Reescrita $\min_h b_h$ é relabeling.** Em $n_H = 2$, $\min_h b_h \equiv (1 - \max_h\text{-share}) \cdot \sum_h b_h$ por aritmética: se $\sum b = s$ e $\max\text{-share} = \mu$, então $b_{\min} = (1-\mu) s$. **Não há discriminação possível entre os denominadores em $n_H = 2$.** Em particular, no counterex C2.0:

$$
b_H = (0.372,\ 0.128),\quad \sum b = 0.500,\quad \max\text{-share} = 0.744,\quad b_{\min} = 0.128 = 0.256 \cdot 0.500.
$$

Ratio $b_{\min}/(1 - \max\text{-share}) = 0.500$ **exatamente** (= $\sum b$ por construção). Portanto Round-1 não fechou nada novo em $n_H = 2$ — apenas redescobriu, em outra forma, a normalização do encoder.

(a.3) **Encoder-específico ($\sum b \approx 0.5$).** Verificado empiricamente em sample agressivo: 113 economias $n_H = 3$ amostradas e 35 economias $n_H = 5$ amostradas via `sample_robust_economies`, **todas com $\sum b = 0.500$ exato** (max - min = 0). Isso é hard-coded no encoder, não consequência da viabilidade de $K_{\text{composite}}$. A constante $c_1' \approx 0.25$ recuperada por consistency check em Round-1 era artefato direto desta normalização.

## 2. O que sobrevive: Frente (a) como discriminador estático/operacional

A pergunta que o advisor identificou como decisiva: **$G_2^{\text{static}}$ é positivo no counterex C2.0?** Se sim, Frente (a) sobrevive como statement sobre o slice estático apenas; Canal B é evidência empírica forte de H4 (precisa termo $\varepsilon \mathcal{S}_V$ explícito no operacional). Se não, Frente (a) cai estruturalmente em Canal B.

### 2.1 Resultado T1 — C2.0 estático

Computei $G_2^{\text{static}} = \partial \chi / \partial A_{VH,kj}|_{\eta=\varepsilon=\pi_H=0}$ e $G_2^{\text{full}} = \partial \chi / \partial A_{VH,kj}|_{\eta,\varepsilon,\pi_H}$ em todas 4 entries do counterex C2.0. Resultados:

| (k,j) | $G_2^{\text{static}}$ | $G_2^{\text{full}}$ | $G_2^{\text{static}}/(\min_b \chi_0)$ | $G_2^{\text{full}}/(\min_b \chi_0)$ |
|---|---|---|---|---|
| (0,0) | $+0.00225$ | $+0.02919$ | $0.027$ | $0.351$ |
| (0,1) | $+0.00068$ | $-0.01596$ | $0.008$ | $-0.192$ |
| (1,0) | $+0.53636$ | $+0.55782$ | $6.451$ | $6.709$ |
| (1,1) | $+0.16247$ | $-0.02484$ | $1.954$ | $-0.299$ |

**Estático: 4/4 positivo.** Operacional: 2/4 negativo (entries $j = 1$, sector H minoritário).

A entry $(1,1)$ é especialmente diagnóstica: $G_2^{\text{static}} = +0.162 > 0$ mas $G_2^{\text{full}} = -0.025 < 0$. **A diferença vem inteiramente do termo operacional** (basket endogenization + $V \leftrightarrow H$ via $\varepsilon$). O passo estático de Frente (a) cobre o C2.0; o passo operacional, não.

### 2.2 Resultado T2 — robustez do estático (ball $\sigma = 0.05$)

26 perturbações Gaussianas multiplicativas válidas (de 30 tentativas). $G_2^{\text{static}} > 0$ em **26/26 = 100%**. Ratio $G_2^{\text{static}}/(\min_b \chi_0)$: $\min = 0.0067$, $q25 = 0.0074$, $\text{med} = 0.0081$, $q75 = 0.0084$, $\max = 0.0102$. Distribuição apertada, longe de zero. **Frente (a) static-slice é robusta sob perturbação $\sigma = 0.05$ ao redor do counterex Canal B.**

Mas o ratio mediano $\sim 0.008$ é **duas ordens de magnitude menor** do que o $c_1' \approx 0.25$ que Round-1 reportou para $n_H = 2$ em $K_{\text{composite}}$ típico. Isto significa que o "constante" $c_1'$ é função estrutural de quais economias são amostradas — não é universal mesmo em $n_H = 2$. Não há $c_1'$ dimensão-livre que funcione em ambos os regimes (típico $K_{\text{composite}}$ + Canal B).

### 2.3 Conclusão sobre H4

H4 (Critic): $G_{\text{refined}}^{(2)}$ está mal-formulada — falta termo $\varepsilon \mathcal{S}_V$ explícito. Resultado T5: o canal de quebra do counterex é **exatamente** este. $\rho(A_{VV}) = 0.945$, $\|(I - (1+r_V) A_{VV})^{-1}\|_{\text{op}} = 30.75$, $\varepsilon = 0.103$. O termo $\varepsilon \cdot \mathcal{S}_V \cdot \text{align} \cdot \max_h = 1.14$ é **maior que $G_{\text{refined}}^{(2)} = +0.146$ por ordem de magnitude**. A discrepância estático-operacional no counterex (0.16 → -0.025 em $(k,j)=(1,1)$) sai diretamente desse canal.

H4 portanto é **não-trivialmente verdadeira em Canal B**. A recomendação para o paper deveria ser:

$$
G_{\text{refined}}^{(2),\text{new}} := (1 - \max_h)\chi_0 - C_1 \cdot \text{align} \cdot \pi_H \cdot \max_h - C_2 \cdot \varepsilon \cdot \rho_{\text{eff}}(A_{VV}) \cdot \text{align} \cdot \max_h
$$

onde $\rho_{\text{eff}}(A_{VV}) := \rho(A_{VV})/(1 - \rho(A_{VV}))$ ou bound análogo via $\|\mathcal{S}_V\|_{\text{op}}$. O T5 candidate com $C_2 = 1$ é grande demais ($-0.999$ no counterex) — calibrar $C_2$ é programa de continuação, não desta frente.

## 3. Resultado T3 — escalabilidade em $b$

Apliquei $b \to \alpha b$ para $\alpha \in \{0.25, 0.5, 1, 2, 5\}$ e medi homogeneidade de $G_2^{\text{static}}$:

| $\alpha$ | $\chi_0$ | $G_2^{\text{static}}_{\min}$ | $\min_b$ | ratio |
|---|---|---|---|---|
| 0.25 | 0.367 | $+0.00066$ | 0.032 | 0.056 |
| 0.50 | 0.505 | $+0.00078$ | 0.064 | 0.024 |
| 1.00 | 0.651 | $+0.00068$ | 0.128 | 0.008 |
| 2.00 | inválido | — | — | — |
| 5.00 | inválido | — | — | — |

CV(ratio_per_b) = 0.49; CV(ratio_per_chi0) = 0.21. **$G_2^{\text{static}}$ não é linear em $b$ nem invariante em shares.** A dependência via $\chi_0$ (que cai em $\alpha$ pequeno) e via $\min_b$ (que cresce com $\alpha$) não se cancelam — não há quantidade dimensão-livre **e** escala-livre na forma testada. $\alpha \geq 2$ leva a $\chi_0$ inviável: o bound só vale em região operacional restrita.

**Implicação:** o slogan "$c_1$ é dimensão-livre" de Round-1 era falso. $c_1$ é função do regime (close-to-feasibility-floor, normalização do encoder, posição em $K_{\text{composite}}$). O bound serve como existence claim ("existe $c_1' > 0$ por economia"), não como certificação numérica.

## 4. Resultado T4 — $n_H \geq 3$ com sample agressivo

Amostragem com `n_target = 200` e budget agressivo:

- $n_H = 3$: 113 economias aceitas (de 10000 tentativas, taxa 1.1%). Ratio $\min_b/(1-\max\text{-share})$ no estático: $\min = 0.027$, $q05 = 0.066$, $\text{med} = 0.177$, $q75 = 0.228$, $\max = 0.250$. **Ratio mediano $\neq$ 0.5.**
- $n_H = 5$: 35 economias aceitas (de 10000 tentativas, taxa 0.35%). Ratio: $\min = 0.0066$, $q05 = 0.019$, $\text{med} = 0.054$, $\max = 0.113$. **Ratio mediano $\sim 0.05$.**

Em ambos: $\sum b = 0.500$ exato (max-min = 0). Confirma encoder-feature observado por Critic. Em ambos: $\min_b$ cai monotonicamente com $n_H$ — em $n_H = 5$ chega a $0.004$.

**Conclusão estrutural:** o ratio $b_{j_{\min}}/(1-\max_h)$ vai a zero em alta dim como **propriedade da normalização do encoder + filtros de viabilidade**, não como artefato amostral. A reformulação $\min_h b_h$ no denominador (recomendação Round-1) **não resolve** essa degeneração: substitui um denominador colapsante ($1 - \max_h$) por outro denominador que colapsa à mesma velocidade ($\min_h b_h$), porque os dois são proporcionais com fator $\sum b = 0.5$.

Isto é o que Critic identificou como (a.2): "se $\min_h b_h$ pode ir a $\sim 0.05$ ou menos no slice operacional, o bound fica vácuo". Confirmado: $\min_b$ vai a $0.004$ em $n_H = 5$.

## 5. Veredicto honesto sobre Frente (a) Round-1

Round-1 declarou "TEOREMA fechado". Isso era duplamente incorreto:

1. **Quanto à pergunta literal** (existe $\kappa(\rho_{HH}, n_H, \delta_{\text{gap}}) > 0$?), a resposta é trivialmente $\kappa = 1$ por Neumann positivity. **Tautológica.** Não fecha o setup 07/08; fecha uma pergunta que era proxy mal-formulada da pergunta real. Critic está certo.

2. **Quanto à recomendação para o paper** (substituir denominador), a substituição é uma identidade em $n_H = 2$ e uma piora em $n_H \geq 3$ (porque $\min_b$ cai mais rápido que $1 - \max_h$ em alta dim sob a normalização $\sum b = 0.5$). **Não há informação nova.**

## 6. O que Round-2 realmente entrega

Mesmo abandonando as duas afirmações principais de Round-1, Round-2 entrega informação útil:

(i) **A estrutura da quebra de Canal B é puramente operacional, não estática.** $G_2^{\text{static}} > 0$ no counterex C2.0 (todas 4 entries) e em ball $\sigma = 0.05$ (26/26 amostras). O canal de quebra está inteiramente em $\Delta G^{(\varepsilon)} := G_2^{\text{full}} - G_2^{\text{static}}$, que no counterex tem magnitude $\sim 0.18$ na entry $(k,j)=(1,1)$. Isto **isola** o canal Frente (c) descobriu: low $\pi_H$ + high $\rho(A_{VV})$ amplifica $\varepsilon$-feedback, não basket endogenization.

(ii) **H4 é diagnosticamente verdadeira.** Termo $\varepsilon \cdot \mathcal{S}_V \cdot \text{align} \cdot \max_h$ tem magnitude no counterex que esmaga $G_{\text{refined}}^{(2)}$ original (1.14 vs 0.146). Calibrado, este termo absorveria Canal B no antecedente refinado. Sugestão para paper: declarar $G_{\text{refined}}^{(2),\text{new}}$ candidate como conjectura aberta para fechar Canal B.

(iii) **Encoder-specificity é genuíno.** O paper precisa registrar que `sample_robust_economies` impõe $\sum b = 0.5$ por construção, e que constantes derivadas dele (incluindo $c_1' \approx 0.25$ que Round-1 reportou) são contingentes a esta normalização. Para calibração empírica em economias reais (MIP brasileira, dados Magalu), $\sum b$ varia — então constantes do paper precisam ser re-derivadas.

(iv) **A obstrução real do setup 07/08 não é espectral nem dimensional na cesta.** É uma obstrução estrutural conjunta de $A_{VV}$ (não $A_{HH}$!) com a magnitude de $\varepsilon$. Round-1 olhou para $A_{HH}$ inteiro e perdeu o canal. Critic 1 alavancou para refazer o foco, e Round-2 confirma empiricamente.

## 7. Recomendação final ao paper

- **Não escrever** "TEOREMA fechado via Neumann" nem "reformulação $\min_h b_h$ é objeto correto". Ambas as afirmações são fracas.
- **Escrever**: "passo estático de $G_2$ é positivo em $K_{\text{composite}}$ inclusive sob perturbação ao redor do counterex de Canal B (T1: 4/4 entries; T2: 26/26 amostras $\sigma = 0.05$). A obstrução de $G_2^{\text{full}} > 0$ em Canal B vem inteiramente do canal $\varepsilon$-amplificado, com magnitude controlada por $\|\mathcal{S}_V\|_{\text{op}}$. Propomos $G_{\text{refined}}^{(2),\text{new}}$ adicionando termo $\varepsilon \cdot \rho_{\text{eff}}(A_{VV}) \cdot \text{align} \cdot \max_h$; calibração de $C_2$ é programa de continuação."
- **Registrar limitações**: (a) $\sum b = 0.5$ é convenção do encoder; (b) $c_1$ não é dimensão-livre nem escala-livre; (c) bound vale em região operacional restrita; (d) Canal B força refinamento de $K_{\text{composite}}$ ou de $G_{\text{refined}}^{(2)}$.

## 8. Status final

**Frente (a) Round-1: rejeitada.** Reescrita $\min_h b_h$ é relabeling, $\kappa = 1$ é tautologia, "fecha em $n_H = 2$" é coincidência aritmética com encoder-fixed normalization.

**Frente (a) Round-2 (este documento): downgrade honesto + insight novo.** Frente (a) original cai como teorema da implicação completa. Sobrevive como ferramenta de discriminação estático vs operacional, e nessa forma confirma H4 (canal de quebra de Canal B é $\varepsilon$-amplificado, não estático nem basket). Recomendação prática: paper adicionar termo $\varepsilon \cdot \mathcal{S}_V$ a $G_{\text{refined}}^{(2)}$ ou cláusula $\rho(A_{VV}) \leq \rho^*$ a $K_{\text{composite}}$ — ambas são caminhos informados pelos achados desta frente, mas só Frente (b) ou trabalho subsequente fecha a calibração.

## 9. Arquivos

- `13-frente-a-round2.py` — script com testes T1-T5.
- `13-frente-a-round2-summary.json` — resultados completos.
- `13-frente-a-round2-detail.csv` — rows T1 + T2.
- `13-frente-a-round2.log` — log textual.

---

## Memo final ($\approx 250$ palavras)

**Round-2 confirma Critic 1 substantivamente.** $\kappa = 1$ via Neumann é tautologia disfarçada e a reformulação $\min_h b_h$ vs $(1 - \max_h)$ é relabeling — em $n_H = 2$ as duas quantidades são iguais identicamente porque $\sum b = 0.5$ é encoder-fixed; em $n_H \geq 3$ a normalização do encoder se mantém ($\sum b = 0.5$ exato em 113 + 35 economias amostradas), portanto trocar denominador também não ajuda. **Round-1 declarou "TEOREMA fechado" sobre uma pergunta que era proxy mal-formulada.** Em $n_H = 5$, $\min_b$ cai a 0.004 mediana 0.054 — bound vácuo. **O que sobrevive:** Frente (a) é informativa como discriminador entre slices. Computei $G_2^{\text{static}}$ no counterex C2.0: positivo em todas 4 entries (0.0007 a 0.54). $G_2^{\text{full}}$: negativo em entries $j = 1$. **A quebra de Canal B é puramente operacional**, não estática. Em ball $\sigma = 0.05$, 26/26 perturbações mantêm $G_2^{\text{static}} > 0$. **H4 é diagnosticamente verdadeira:** termo $\varepsilon \cdot \|\mathcal{S}_V\|_{\text{op}} \cdot \text{align} \cdot \max_h = 1.14$ no counterex domina $G_{\text{refined}}^{(2)} = 0.146$ por ordem de magnitude. Recomendação para o paper: (i) **não escrever** TEOREMA Neumann nem recomendar reescrita $\min_h b_h$; (ii) registrar que passo estático é positivo em $K \cup B_\sigma(\text{counterex Canal B})$, e que canal de quebra é $\varepsilon$-amplificado por $\rho(A_{VV}) \to 1$; (iii) propor $G_{\text{refined}}^{(2),\text{new}}$ com termo $\varepsilon \cdot \rho_{\text{eff}}(A_{VV})$ ou cláusula $\rho(A_{VV}) \leq \rho^*$ em $K_{\text{composite}}$. **Calibração do $C_2$ desse termo é programa para frente subsequente.** Veredicto: Round-1 rejeitada; Round-2 entrega downgrade honesto + isolamento empírico do canal de quebra como contribuição residual.
