# Round 5, atk-prova — Censo GAP em massa na bateria de violações (N/N perto da fronteira)

Script: `52-round5-battery-gap-classify.py`; dados:
`52-round5-battery-gap-class.jsonl`. Fecha a oferta do memo 49 sec. 6 (6/6
preditivo $\rightarrow$ N/N) usando a bateria `violations-battery.jsonl` do
atk-busca — as entradas carregam econ completo + eps, sem export adicional.
Re-solve com `s30.solve_canonical` (o pipeline real do atk-busca: tol $=
10^{-10}$, max\_outer 2000 — o fixed point estrito tol $= 10^{-13}$ do F0
não converge em parte da bateria; o relaxado resolve todas).
Reproduzibilidade: $D_2$ vs closed\_form com relerr max $2.3\times10^{-10}$,
mediana 0 — o censo roda no sistema canônico (fingerprints D1-D7 $\leq
5.3\times10^{-12}$, memo 49).

**Reconstrução da bateria (batch-2, 2026-08-16)**: o battery foi convertido
para schema novo (z no topo; idx removido; margin/danger/fd\_SdotH/
fd\_margin em battery) e ganhou entradas novas com reordenação no fim
(posições 347+ diferem da versão antiga). O censo foi **rodado fresh** (não
--resume — o idx antigo não alinha com as linhas novas). Âncora estável
(Adendo 14B): `z_sig = sha256(json(z))[:16]` sobrevive a rebuilds; o
número de linha é referência efêmera. Os números das seções 1-4 abaixo
são o **snapshot PRÉ-rebuild** (349 entries); o censo final está na
**§0** (374 entries, 2026-08-17).

## 0. Censo final — battery rebuild (374 entries, 2026-08-17)

Rodada fresh pós-rebuild, green light do coord (battery final). Arquivo:
`52-round5-battery-gap-class.jsonl` (374 registros: idx, z\_sig, seed,
strategy, eps, n\_dim, verdict, D2\_cf, margin\_atk, danger\_atk, rho\_s,
solve, margin, D2, Ttil\_Om, v, Delta, rho, delta, r\_H, Damp, T, ratio,
resid). 374/374 resolvidos, 0 None/fail.

| classe | n | ratio $> 1$ | observação |
|---|---|---|---|
| margem $< 0$ (violações de Lemma B) | 325 | **325/325 (0 FN)** | ratio mín 1.129, p05 1.55, med 2.57, max 16.3 |
| margem $\geq 0$ | 49 | 47 FP + 2 TN | FP com $\delta \geq 0.014$ (med 0.124); TN: idx 1 e 6 (highrho\_VV s202, eps $\approx$ 0.030, fora da banda) |
| near-frontier ($\delta < 0.01$) | 249 | 249/249 exatos | **0 mismatch** — 27 da família camada-limite + 222 operacionais |
| $\delta \in [0.01, 0.1)$ | 74 | 12 mismatch (16.2%) | — |
| $\delta \geq 0.1$ | 51 | 35 mismatch (68.6%) | — |

**Necessidade universal: 325/325, 0 FN** — margem finita $< 0 \Longrightarrow
\Delta_{\text{amp}} > T$. Piso de ratio 1.1292 = idx 17 (nrimpr\_AHH, eps
0.0300, **fora da banda, NÃO é família** — violação persiste in-domain):
nenhuma violação habita a região GAP($\kappa$), $\kappa \leq 0.5$ (0 de 325).

**Cross-checks (schema novo):** margem vs margin\_atk — 352/374 com
relerr 0.0 (bit-idênticas; as 22 sem margin\_atk são as entradas sem
margem do battery); danger = $|\rho_s|$ vs danger\_atk — 352/352 relerr 0.0.

**Watch list do coord (relerr 0.0, todas near-frontier, $\delta \sim
10^{-5}$):** 0b 358 $-72.8346$, 0b 361 $-75.8727$, 0b 365 $-79.5144$,
0b 366 $-79.7637$, 0b 370 $-88.0622$; fd\_unavailable: 0b 371 $-88.3200$,
0b 372 $-89.0551$, 0b 373 $-89.4524$ (ratio 2.4-2.8). Mínimo bruto da
bateria $-89.452$ (0b 373) — batendo com o recorde do coord.

**Família de divergência de camada-limite — 27 registros** (assinatura:
$\pi_H \leq 9.9\times10^{-5}$ $\wedge$ $|\dot\chi| \in [127.5, 176]$):
os 16 certificados do coord (margem $\leq -61$: 238/247/260/269/275/281/
285/286/287/289/294/298/309/310/313 + B7 = 0b 277) + 11 com a mesma
assinatura (235/252/253/255/261/273/297/305/307/308/311). **Prova
mecânica in-domain (nova):** 27/27 sem fixed point em $\pi_H = 0.10$
(economia não existe em [0.10, 0.20]); onde existe (spot checks em
$10^{-4}/10^{-5}/0.01$): margens **positivas** (0b 284: $+8.05$ em
$10^{-4}$; 0b 235: $+5.78$ em 0.01) ou violação só na camada (0b 277:
$-75.8$ em $10^{-4}$). Controle validado: 0b 370 em $\pi_H = 0.10$
$\rightarrow$ margem $-81.104$ = projeção in-domain do coord $-81.10$.
Todos in-band (eps 0.101-0.108) e near-frontier ($\delta$ $4.2\times10^{-5}$
a $5.2\times10^{-3}$). **Exclusão: violadores operacionais = 325 − 27 =
298 (290 in-band)** — a necessidade universal (325/325) é inalterada (os
27 são hits consistentes; a exclusão é interpretativa, não estatística).

**Amendamento 14M (coord, 2026-08-17) — verificação e fronteira de critério:**
(i) família-27 verificada por set-equality exata na assinatura ($\pi_H \leq
9.9\times10^{-5}$ $\wedge$ $127.5 \leq |\dot\chi| \leq 176$); (ii) a varredura
sem bound superior pega **35**: os 8 extras (0b 262/270/271/274/280/284/312/
314) têm $|\dot\chi| \in [183.8, 302.1]$ — fora do intervalo pela fronteira
superior, incluindo o mínimo de chidot da bateria (0b 284, $-302.13$), todos
com o mesmo status de artefato (sem viabilidade in-domain); (iii)
aninhamento: família-27 $\subset$ 35 (assinatura) $\subset$ 75 ($\pi_H <
10^{-4}$) $\subset$ 118 ($\pi_H < 10^{-3}$); (iv) **redação para a fix
list** (sugestão do coord, aceita): reportar a família por $\pi_H$ (75/118)
com a subfamília-27 como subdivisão profunda — evita a pergunta "e o 0b
284?"; (v) **"298 operacionais" é estatística interna do censo** (margem
$< 0$ no ponto base menos família-27) — não coincide com o critério
operacional do ledger (persistência in-domain + audit K); sem contradição
com os vereditos, que não dependem do 298.

**Cláusula K (EM-K): 0 violadores operacionais em K** — 14 passam (b)
max\_share $\leq 0.85$ sozinhos (chi $\leq 0.031$), 32 passam (c) $\chi_0
\geq 0.40$ sozinhos (ms $\geq 0.994$), 0 passam ambos; separação limpa.
Fechamento do coord confirmado: nenhum recorde em K (0b 370 $-81.10$
in-domain absoluto; 0b 368 (a) 5/5; 0b 369 FD-confirmável; $-89.45$
bruto).

## 1. Números (PRÉ-rebuild: 349 entries, 332 in-band $\varepsilon \in [0.1, 0.2]$)

## 1. Números (349 entries, 332 in-band $\varepsilon \in [0.1, 0.2]$)

| classe | n | ratio $> 1$ | observação |
|---|---|---|---|
| margem $< 0$ (violações de Lemma B) | 300 | **300/300 (0 FN)** | ratio mín 1.129, p05 1.54, med 2.62, max 16.3 |
| margem $\geq 0$ | 49 | 47/49 | todos com $\delta \geq 0.014$ (med 0.124) |
| near-frontier ($\delta < 0.01$) | 224 | 224/224 exatos | **0 mismatch** — todos violam, todos com ratio $> 1$ |
| $\delta \in [0.01, 0.1)$ | 74 | 12 mismatch (16.2%) | — |
| $\delta \geq 0.1$ | 51 | 35 mismatch (68.6%) | — |

**Estrutura (necessária, universal no censo):** margem finita $< 0
$\Longrightarrow$ $\Delta_{\text{amp}} > T$ — 0 FN em 349, e o piso de ratio
entre as violações é 1.129: **nenhuma violação habita a região certificada
GAP($\kappa$) com $\kappa < 1$** (0 de 300 dentro de $|\Delta_{\text{amp}}|
\leq 0.5\,T$).

**Suficiência perto da fronteira:** em $\delta < 0.01$ o classificador é
exato nas duas direções (224/224 na bateria + controle memo 38 — saudável,
ratio 0.0088, margem $+2.24$ — + 6/6 T9 do coord). Fora do near-frontier a
forma de fronteira **super-prevê** violação: os 47 FP têm margens finitas
pequenas (med 0.058, max 1.71) e $\delta$ moderado. **Qualificação da
interpretação (teste do coord, Adendo 13 — 2026-08-18):** a antecipação é
**dependente de rota**. Sob a rota $l_H$ ($\delta \rightarrow 0$ por escala
de trabalho, a rota certificada do T7): 40/47 cruzam em $s \in \{0.5, 0.2,
0.05\}$, 44/47 em $s = 0.01$ (5 cruzamentos marginais adicionais,
$-0.0018$ a $-0.0057$); dos 3 restantes, 2 são mortes de rota fora-de-banda
(idx 0 random s202 eps 0.030; idx 9 canal\_a s101 eps 0.277 — tendência
descendente antes de a solução morrer) e 1 é quase-cruzamento (idx 13
canal\_a s101 eps 0.182 in-band, $\delta_0 = 0.541$, margem $+0.0073$ em
$s = 0.01$, cruzaria em $s \approx 0.008$). Mecanismo confirmado: $D_2 \sim
\delta^{-1}$ ao longo da rota (idx 4: 283 $\rightarrow$ 38.129; idx 7: 80
$\rightarrow$ 9.251; idx 20: 282 $\rightarrow$ 23.330) — o cruzamento
ocorre no regime de fronteira ($D_2$ blow-up), coerente com a forma exata
em $\delta \rightarrow 0$. Sob a rota $\varepsilon$ (aprofundar o canal de
custo): 0/8 cruzam (margens estáveis ou crescentes; idx 177: 0.61
$\rightarrow$ 5.30). **Redação correta: a forma de fronteira é alarme
conservador com rota de verificação NOMEADA ($l_H$); não "os 47 FP são
violações-de-fronteira antecipadas" (N/N implícito).**

## 1b. Export do atk-busca (277 entries in-band n=2) — confirmação exata

O atk-busca exportou as 277 violações in-band $\varepsilon \in [0.10, 0.20]$,
$n = 2$, margem $< 0 \wedge D_2 > 0$ (busca/50-round5-gap-export-atk-busca.json,
econ+eps+meta+z; script 53, dados 53-round5-gap-export-class.jsonl):

- **Reprodutibilidade exata**: margem do meu re-solve vs meta.margin do
  atk-busca: relerr max 0.0, mediana 0.0 — bit-idênticas (mesmo solver,
  mesmos pontos; fecha a dúvida de drift nas famílias c2deep).
- **Sensibilidade: 277/277** ratio $> 1$ — piso 1.2249, p05 1.59, mediana
  2.60, max 9.4. As 10 mais rasas (ratio 1.22–1.43, margens $-0.007$ a
  $-17$) são a fronteira do classificador — todas ainda gap-exceedance.
- **0 de 277 dentro de GAP(0.5) e GAP(0.8)** — a região certificada é
  violação-livre também neste recorte; a violação mais próxima fica a
  $1.22/0.5 = 2.45\times$ do GAP(0.5).
- $\delta$: min $5.4\times10^{-6}$, mediana $1.7\times10^{-3}$, max 0.19 —
  211/277 near-frontier; o piso 1.22 vale no regime de exatidão.

## 2. Por que o censo NÃO recalibra o $\kappa$

A bateria é **adversarial por construção** (o atk-busca amostrou a região
perigosa): os saudáveis dela têm $|\Delta_{\text{amp}}|/T \geq 0.89$ (todos
fora de GAP(0.5)) — seleção, não violação da cláusula. A amostra de
calibração do $\kappa = 0.5$ continua sendo a do memo 49 (16 em K + 83 fora
de K + rotas: máximos 0.18 / 0.32; primeiras quebras 1.63). O censo agrega
três coisas novas: (i) a **necessidade universal** (0 FN em 349); (ii) o
**piso de violação** ratio $\geq 1.129$ (a região $\kappa \leq 0.5$ fica a
$2.3\times$ da violação mais próxima da bateria, acima dos $3.3\times$ da
calibração — coerente); (iii) a **exatidão near-frontier** (224/224).

## 3. Status do Target A após o censo

Snapshot pré-rebuild; números finais na §0 (necessidade 325/325, piso
1.129, exclusão da família camada-limite → 298 operacionais).

- Necessidade: certificado-empírico universal (349/349, 0 FN, piso 1.129).
- Suficiência: teorema no near-frontier sob GAP($\kappa$) (memo 49 sec. 6),
  com o 6/6 preditivo agora 224/224 + controles.
- Resíduo (i) do memo 49 (tracking da margem finita fora do near-frontier):
  quantificado — FP a $\delta \geq 0.014$ cruzam sob a rota $l_H$ (44/47 em
  $s = 0.01$; 2 mortes de rota fora-de-banda; 1 quase-cruzamento) mas não
  sob a rota $\varepsilon$ (0/8) — alarme conservador com rota de
  verificação nomeada, não falsificação da forma.
- Resíduo (ii) (prova de Gram do volume de $D_2$, $n_H \geq 3$): aberto,
  T7 — inalterado.

## 4. Nota de pipeline (lição de reprodutibilidade)

A primeira passada do censo usou `f0.solve_wa_convB` com tol $= 10^{-13}$
(padrão) e falhou em 156/349 (as famílias c2deep/c2deep2 — o fixed point
não converge no limite estrito; o critério de parada do F0 é
$||\Delta p_V|| + ||\Delta p_H|| + ||\Delta b_H|| < 10^{-13}$, e o ciclo
numérico desses pontos fica em amplitude $\sim 10^{-4}$ no tol estrito). O
pipeline do atk-busca (`s30.solve_canonical`, tol $= 10^{-10}$, max\_outer
2000) resolve todas com residual $4\times10^{-13}$. O censo definitivo usa
o solver do pipeline; a passada estrita (191 entries) é consistente (D2
match exato nas duas).

## 4b. Cláusula K do entry 22 — resposta do atk-busca (perfil-por-perfil)

O entry 22 (poolD-c2deep s101) é excluído de K por **(b) $\wedge$ (c) $\wedge$
census**, não por uma cláusula isolada: max\_share 0.9658 $> 0.85$ FALHA,
$\chi_0$ 0.0558 $< 0.40$ FALHA, composite 0.862 $> 0.85$ FALHA; só (a) segura
(5/5, confirmado pelo coord). O entry 22 é o espelho do perfil 3 do
falsificador (lá o resgate vem de (a); aqui vem de (b)$\wedge$(c)$\wedge$census).
Formulação para o paper (Adendo 8 refinado pelo atk-busca): **cada perfil do
falsificador tem cláusulas vinculantes diferentes, e nenhuma cláusula isolada
classifica sozinha** — K é uma conjunção por-construção, não um somatório de
filtros redundantes.

## 5. Arquivos

- `52-round5-battery-gap-classify.py` — classificador (resume, retry de
  unsolved com `--resume`; usa `solve_canonical`).
- `52-round5-battery-gap-class.jsonl` — 349 registros (idx, seed, strategy,
  eps, n\_dim, margin, D2, D2\_cf, Ttil+Om, v, Delta, rho, delta, r\_H,
  Damp, T, ratio, resid).
- `53-round5-gap-export-classify.py` + `53-round5-gap-export-class.jsonl` —
  classificação do export in-band do atk-busca (277 entries, reusa o
  classificador do 52).
