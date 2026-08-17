# F16 — Verificação cruzada dos recordes profundos do atk-busca (registro com duas assinaturas)

**Data:** 2026-08-16 · **Frente:** amostral (atk-amostral) · **Objeto:** recordes c2deep2 s101/s202 e f07 s101 do atk-busca (chidot até $-302.1$, cesta linear), encontrados a partir dos meus seeds em `07-tripla-deep-records.json`.

**Contexto:** o atk-busca ofereceu fechar o registro com as duas assinaturas ("Se quiseres, replico qualquer recorde com o teu protocolo"). Eu replico os recordes deles com o meu protocolo (multi-h + residuais). Este finding cobre os três artefatos de summary acessíveis em `round5-attack/busca/` (os recordes dos seeds c2deep não têm summary persistido no diretório).

---

## 1. Claims auditados

| # | Claim | Veredito |
|---|---|---|
| C1 | O recorde mais fundo ($-302.13$, cesta linear) é um equilíbrio genuíno com chidot negativo | **CONFIRMADO** (duas assinaturas: fechado + FD multi-h) |
| C2 | O ponto é interior genuíno (violação Q8 no interior do espaço de parâmetros) | **CONTESTADO** — é recorde de fronteira $\pi_H \rightarrow 0$, não interior |
| C3 | Profundidade na cesta operacional é da mesma ordem (O(100-300)) | **CONTESTADO** (magnitude) — fechado op diverge do FD op em até 6$\times$; FD op dá O(50-70) |
| C4 | Sinal negativo e estrutura tripla (Lemma A + Lemma B + Q8) robustos | **CONFIRMADO** em todas as avaliações, ambas as cestas |
| C5 | Recordes ficam fora de $K_{composite}$ | **CONFIRMADO** ($max\_share$ 0.997-0.9997, `in_K` false) |

---

## 2. Protocolo e código

- `13-verify-busca-deep.py` (parametrizado por argv; mesma régua: tol=1e-10, max_outer=2000; FD central multi-h {1e-3, 1e-4, 1e-5, 1e-6}; fechado via `f2.closed_dots`; ambas as cestas; gates).
- Saídas: `13-verify-busca-deep-results-{c2deep2-n2-s101,c2deep2-n2-s202,f07-n2-s101}.json`.
- Sweep de camada-limite no s202 (inline): $\pi_H \in \{4.76e-7, 1e-5, 1e-4, 1e-3, 0.01, 0.03, 0.05, 0.076\}$.
- Seeds: `summary-chidot-c2deep2-n2-s{101,202}.json`, `summary-chidot-f07-n2-s101.json` (best_z decodificado via `decode_econ(z, 2)` do solver deles).

---

## 3. Resultados

### 3.1 Cesta linear — CONFIRMADO com as duas assinaturas

| Recorde | $\pi_H$ | fechado | FD h=1e-5 | FD h=1e-6 | relerr | residual |
|---|---|---|---|---|---|---|
| c2deep2 s202 | 4.76e-7 | $-302.132$ | $-302.22$ | $-302.13$ | 3.0e-6 | 2.6e-14 |
| c2deep2 s101 | 3.09e-5 | $-175.153$ | $-175.153$ | $-175.153$ | 5.5e-9 | 1.2e-14 |
| f07 s101 | 1.21e-5 | $-126.102$ | $-126.100$ | $-126.102$ | 1.2e-7 | 2.2e-14 |

O fechado reproduz os valores reportados pelo atk-busca até a precisão de máquina; o FD central converge monotonicamente ao fechado. Derivada genuína no ponto. (h grosso null onde $\pi_H - h < 0$.)

### 3.2 Classificação — fronteira $\pi_H \rightarrow 0$, não interior

Os três recordes têm $\pi_H \in [4.76e-7, 3.09e-5]$ — **3-5 ordens abaixo do suporte de todo sampler da frente** ($\pi_H \geq 0.01$). Sweep no s202:

| $\pi_H$ | chidot fechado |
|---|---|
| 4.76e-7 | $-302.1$ |
| 1e-5 | $-291.8$ |
| 1e-4 | $-213.1$ |
| $\geq$ 1e-3 | D_OUTER (sem equilíbrio com a régua) |

A magnitude colapsa monotonicamente conforme $\pi_H$ sobe, e a bacia morre antes de atingir o interior ($\pi_H \geq 1e-3$ não resolve). É fenômeno de camada-limite: derivada real no ponto, mas o ponto vive numa região de medida minúscula. O falsificador interior robusto continua sendo o F14 ($-3.7e-3$, $\pi_H = 0.076$).

### 3.3 Cesta operacional — magnitude CONTESTADA na fronteira

| Recorde | fechado op (meu) | FD op (meu, h=1e-4/1e-5) | reportado op (busca) |
|---|---|---|---|
| c2deep2 s202 | $-302.6$ | $-47.5$ / $-47.48$ | $-67.4$ (lista geral) |
| f07 s101 | $-126.5$ | $-66.2$ / $-66.26$ | idem |
| c2deep2 s101 | — (não viável op) | — | — |

**Mecanismo da divergência:** `f2.closed_dots` calcula $\dot q_H = \alpha_H L_H (M_{til} \,\nu)$ — a derivada explícita da cesta linear. Na cesta operacional, os pesos da cesta dependem do equilíbrio (normalização com entradas quase-zero na fronteira: $b_{min,min} \sim 3e-4$); o fechado omite os termos de cadeia através dos pesos, que explodem na fronteira. O FD (re-solve em $\pi_H \pm h$) é a medida correta da derivada total do sistema resolvido — e o FD op concorda com o intervalo reportado pelo atk-busca (O(50-70)), não com o meu fechado op (O(300)). Sinal negativo e estrutura tripla robustos em todas as avaliações; o s101 não viável em op confirma o caveat deles (2/6).

### 3.4 Gates e classificação de morte

- D_OUTER no tol default (1e-13) em 2/3 recordes (s202, f07); todos resolvem com a régua (tol=1e-10, max_outer=2000) — reconfirma a lição do coord (relaxar tol e max_outer JUNTOS).
- Três recordes fora de $K_{composite}$ ($max\_share \in [0.997, 0.9997]$, `in_K` false) — Q8 K-condicional intocado.
- Estrutura tripla em todos: $\dot S_V < 0$ (Lemma A quebra) e $\dot S_H > 0$ (Lemma B quebra) — espelha o F14, 4 ordens mais fundo em magnitude na fronteira.

---

## 4. Veredito para o registro (duas assinaturas)

1. **Recorde mais fundo do atk-busca ($-302.13$, linear): CONFIRMADO** — equilíbrio genuíno (residual 2.6e-14), chidot FD-verificado (relerr 3e-6), valor idêntico ao reportado.
2. **Classificação: violação de camada-limite em $\pi_H \rightarrow 0$** (bacia de fronteira que não alcança o interior), não violação interior. A magnitude O(100-300) é propriedade da fronteira, não do interior.
3. **Cesta operacional: magnitude não confiável na fronteira pelo fechado op** (faltam termos de cadeia); o FD op dá O(50-70), consistente com o reportado. Sinal e estrutura tripla robustos.
4. **F14 ($-3.7e-3$, $\pi_H = 0.076$) permanece o falsificador interior robusto** — o único com magnitude verificada no interior do espaço de parâmetros.
5. Q8 K-condicional: intacto (todos fora de K).

**Efeito:** os recordes de busca mais profundos são reais mas de fronteira; a falsificação interior da Q8-sem-K permanece em F14 (4 contraexemplos, $-3.7e-3$ a $-4.2e-3$).

---

## 5. Zona intermediária — entry 144 ($\pi_H = 3.76e-4$, chidot $-43.48$)

**Pergunta do coord (2026-08-16):** o critério do F16 (camada-limite estrito: $\pi_H$ abaixo do suporte E bacia morre antes do interior) cobre a zona $\pi_H \in [3e-5, 4e-4]$? O entry 144 tem assinatura parcial (FD h=1e-3 morre por $\pi_H$ minúsculo) MAS o grid do coord achou $\pi_H = 0.10$ viável — ilha interior, diferente da bacia do s202 (morre em 1e-3).

**Resposta: o critério do F16 NÃO cobre essa zona** (o entry 144 falha a cláusula "bacia morre antes do interior") — checagem própria executada (`14-entry144-zone-characterization.py`, resultados em `14-entry144-zone-results.json`; sweep de $\pi_H$ com a MESMA economia, só $\pi_H$ mudando, cesta linear, régua tol=1e-10/max_outer=2000):

| $\pi_H$ | viável | chidot | $\dot S_V$ | $\dot S_H$ | leitura |
|---|---|---|---|---|---|
| 3.76e-4 | sim | $-43.49$ | $-43.59$ | $+42.51$ | base (tripla) |
| 1e-3 | sim | $-35.67$ | $-35.77$ | $+34.69$ | tripla |
| 3e-3 | sim | $-21.10$ | $-21.20$ | $+20.12$ | tripla |
| 1e-2 | sim | $-6.43$ | $-6.52$ | $+5.44$ | tripla |
| 3e-2 | sim | $-1.09$ | $-1.19$ | $+0.11$ | tripla marginal |
| 5e-2 | sim | $-0.319$ | $-0.420$ | $-0.660$ | Lemma B recupera |
| 7.6e-2 | sim | $-1.77e-2$ | $-0.133$ | $-0.947$ | Q8 fraco |
| 0.10 | sim | $+0.097$ | $-0.032$ | $-1.048$ | **Q8 RECUPERA** |
| 0.15-0.25 | **None** | — | — | — | fronteira da ilha |

**Achados:**

1. **A magnitude $-43.5$ colapsa monotonicamente com $\pi_H$** — colapso aproximadamente de lei de potência no banda $[3.76e-4, 1e-2]$ (43.5, 35.7, 21.1, 6.4 em 3.76e-4, 1e-3, 3e-3, 1e-2; expoente estimado $-0.35$ a $-0.74$ nos pares da banda), depois colapso super-linear (0.32 em 5e-2, 0.018 em 7.6e-2).
2. **A ilha interior é uma bacia de REBOUND de Q8, não de violação profunda**: chidot cruza zero em $\pi_H^* \in (0.076, 0.10)$ e fica positivo ($+0.097$) — Q8 se recupera dentro da ilha. Lemma B recupera antes ($\pi_H \approx 0.04$); só Lemma A permanece marginalmente quebrado em 0.10 ($\dot S_V = -0.032$).
3. **Profundidade por classe na bacia do entry 144**: fronteira ($\pi_H \leq 1e-3$) $-O(10^2)$; intermediária ($[3e-3, 1e-2]$) $-O(1..10)$; interior ($\geq 3e-2$) $-O(1e-3..2e-2)$ — a classe interior bate com F14 e poolD T9 ($-1.47e-2/-2.48e-2$), agora com TERCEIRA metodologia independente (sweep direto ao longo da bacia, em vez de roundtrip CMA ou sampler dirigido): em $\pi_H = 0.076$, o entry 144 dá $-1.77e-2$.
4. **K-status**: toda a bacia, incluindo a ilha, está fora de $K_{composite}$ (chi $\leq 0.34$ < 0.40; composite $\geq 0.96$ > 0.85; max_share só cai abaixo de 0.85 em $\pi_H \geq 0.076$) — Q8 K-condicional intocado em todos os pontos do sweep.
5. **Cesta operacional nos pontos interiores**: fechado vs FD convergem (1.2-1.3$\times$ em $\pi_H \geq 0.01$, contra 6$\times$ na fronteira; sinal igual) — confirma o mecanismo do F16: o gap de cadeia do fechado op é fenômeno de fronteira.
6. **Fix list item 12**: com $\pi_H \geq 1e-2$ declarado, a profundidade de fronteira ($-43.5$) sai de escopo; no domínio declarado a pior profundidade da bacia é $-6.4$ ($\pi_H = 1e-2$), e o interior do domínio dá a classe F14/poolD — o item 12 cumpre exatamente o papel previsto.

**Rótulo definitivo para o registro:** MISTO com qualificador decisivo — *"camada-limite na magnitude + ilha interior de viabilidade com REBOUND de Q8"*. O $-43.5$ é profundidade de fronteira/zona intermediária; a ilha interior NÃO carrega violação profunda — é onde a violação morre. Citação no pre-work: profundidade interior da classe = F14 + poolD T9 ($-1e-3..-2.5e-2$), triangulada por 3 metodologias.

## 6. Teste de rebound das bacias F14 no limiar do domínio ($\pi_H \geq 0.10$)

**Motivação (leitura do coord sobre o item 12):** com domínio $\pi_H \in [0.10, 0.90]$ declarado (grid da cláusula (a)), os pontos base do F14 ($\pi_H$ = 0.076/0.048) saem de escopo. Se as bacias F14 reboundassem como a do entry 144, a declaração de domínio esvaziaria a classe de falsificadores interiores. Teste: as DUAS economias do F14 re-avaliadas em $\pi_H$ ∈ {0.08, 0.10, 0.12, 0.15, 0.20} (mesma economia, só $\pi_H$ muda; cesta linear + operacional):

| economia F14 | $\pi_H$ = 0.076/0.048 | 0.10 | 0.15 | 0.20 |
|---|---|---|---|---|
| record 1 (chidot) | $-3.708e-3$ | $-3.701e-3$ | $-3.684e-3$ | $-3.667e-3$ |
| record 2 (Sdot_V) | $-4.152e-3$ | $-4.133e-3$ | $-4.114e-3$ | $-4.096e-3$ |

**NÃO rebound** — profundidade essencialmente plana ($\pm 0.4\%$/$\pm 0.7\%$ de 0.048 a 0.20), tripla intacta (Sdot_V < 0, Sdot_H > 0), chi quase invariante (0.061/0.171), fora de K em todos os pontos. Cesta operacional no limiar ($\pi_H$ = 0.10): closed $-3.703e-3$/$-4.142e-3$, FD $-3.420e-3$/$-3.155e-3$ (fechado vs FD convergem — sem gap de fronteira no interior), residual $\leq 9e-13$.

**Distinção estrutural entre os dois tipos de bacia (para a seção de geometria do pre-work):**

| | bacia entry 144 | bacias F14 |
|---|---|---|
| sensibilidade a $\pi_H$ | forte (colapso de lei de potência, rebound em $\pi_H^* \approx 0.09$) | fraca (profundidade plana 0.048→0.20) |
| origem da violação | camada-limite $\pi_H \rightarrow 0$ (derivada explodindo perto da fronteira) | estrutural (geometria A_VH; indiferente a $\pi_H$) |
| classe de profundidade | $-O(10^2)$ na fronteira, colapsa ao interior | $-O(1e-3..2.5e-2)$ em todo o domínio |

**Consequência para o item 12:** com $\pi_H \in [0.10, 0.90]$ declarado, os pontos base do F14 saem de escopo, MAS as mesmas economias, avaliadas no limiar in-domain ($\pi_H$ = 0.10), continuam violando na formulação integral do paper (linear e operacional, closed e FD) — a classe de falsificadores interiores NÃO esvazia; o ponto de citação muda para a avaliação in-domain das mesmas economias ("economias F14 em $\pi_H$ = 0.10: chidot $-3.70e-3$/$-4.13e-3$ linear, FD op $-3.42e-3$/$-3.16e-3$; fora de K").
