# F09 — Família dirigida do atk-prova (tripla): SEGUNDA violação verificada de Lemma A + Q8

**Claim auditado (coord, item novo):** a tripla do atk-prova — (i) A_HH
near-boundary (rho ~ 0.92) inflando $S_B \Rightarrow \Omega_b$; (ii) setores
de H assimétricos em uso de V ($A_{VH}$ linha 1 ~ 300x linha 0) e em
trabalho ($l_H$ ~ 10x); (iii) cesta concentrada desalinhada — que refutou
"$\Delta \geq 0$" (2/812) também subdimensiona a cobertura de chidot
(Lemma A/Q8) do censo C1?

**Veredito: SIM, a família contém violações — e o canal NÃO é o A_HH
near-boundary.**

## Resultado

`07-tripla-chidot-probe.py` (seed 5050): 25.000 amostras da tripla (com
variantes de regime escalar: padrão atk-prova e baixo pi_H/alpha_H),
55 viáveis (0.22% — a tripla é muito seletiva), 0 negativos brutos; descida
multiplicativa (sigma 0.08, 300 passos) a partir dos 20 menores chidot
encontrou negativo, serializado e **verificado independentemente**:

| Grandeza | Valor |
|---|---|
| eps | 0.1 |
| chidot | **-4.630e-7 < 0 (Q8 violado)** |
| Sdot_V | **-5.731e-7 < 0 (Lemma A violado)** |
| Sdot_H | -6.495e-5 < 0 (Lemma B vale) |
| Residual | 1.33e-15 (equilíbrio exato) |
| chi0 | 0.00173; r_V = 1.23, r_H = 2.59 |
| FD multi-h (1e-3..1e-7) | sinal estável em todos os h (T3 passa) |
| Degenerescências | nenhuma (b_min min 0.0038; pi_H, alpha_H fora dos clips) |
| in_K | **false** (max_share 0.966, composite 0.90, chi0 0.0017) |

Geometria do violador: rho(A_VV) = 0.404 (regular), **rho(A_HH) = 0.27
(NÃO near-boundary)**, pi_H = 0.0436, alpha_H = 0.0121, max_share(b_H) =
0.966, A_VH_max = 1.258 (linha 1 ~ 60x linha 0), l_H = [0.037, 0.056].

## Leitura — a resposta à pergunta do coord

1. **A tripla dirigida pega chidot negativo** — o claim "0 violações" do
   censo C1 não cobre nem a família dirigida do atk-prova. A resposta à
   pergunta "a MESMA tripla subdimensiona chi_dot?" é sim, empiricamente:
   a descida a partir da tripla encontrou o negativo.
2. **Mas o mecanismo NÃO é o near-boundary A_HH.** O walk saiu de
   rho(A_HH) ~ 0.92 para 0.27 ao encontrar o negativo — o canal que quebra
   Delta (termo $-(g \cdot e)\Omega_b$ via $S_B$ inflado) não é o canal que
   quebra chidot. Os dois violadores verificados de chidot (F07 e este)
   compartilham o mesmo perfil: pi_H baixo (~0.04-0.08), alpha_H baixo
   (~0.011-0.012), cesta concentrada (max_share 0.92-0.97), A_VH forte e
   assimétrico (0.7-1.26), rho(A_VV) regular (0.18-0.40), eps na borda.
   O canal chidot é o C2-flavored; o near-boundary A_HH é canal Delta.
3. **Custo/benefício (coord, item 3):** quantas economias dirigidas para
   cobrir a região de violação de chidot na tripla a 95%? Taxa empírica:
   1 negativo em 55 viáveis (1.8%); Clopper-Pearson 95%: [0.05%, 9.7%].
   $n = \ln(0.05)/\ln(1-p)$ $\rightarrow$ **entre ~163 e ~5.990 viáveis** (\approx 74k a 2.7M
   de tentativas a 0.22% de viabilidade). Para Delta, plug-in com 2/812 do
   atk-prova: n \approx 1.212 tentativas. Nenhum sampler do round 4 dirigiu
   nenhuma economia (0 dirigidas nos censos/sondas); o censo C1 (1.264
   equilíbrios de um prior sem essa família) é insuficiente como claim
   universal — consistente com o rótulo do ledger (coord).
4. **Nota de bookkeeping:** o min_final reportado na primeira execução de
   07 estava errado (update do best_final fora do loop de candidatos — bug
   de indentação); corrigido e re-rodado. O negativo serializado foi
   verificado independentemente do bookkeeping (re-solve + FD multi-h),
   portanto o achado não depende da correção.

**Tamanho do efeito:** segunda violação verificada de Lemma A + Q8 no
sistema canônico (a primeira: F07, região C2); agora também alcançável a
partir da família dirigida do atk-prova, mostrando que o canal chidot é
distinto do canal Delta (near-boundary A_HH) e que as duas violações
compartilham perfil C2-flavored.

**Arquivos:** `07-tripla-chidot-probe.py` (seed 5050),
`07-tripla-negativo.json` (economia serializada),
`07-tripla-chidot-results.json`.

## Atualização pós-correção do bookkeeping (F14)

A re-execução com o bookkeeping corrigido mostrou que este violador
(-4.63e-7) é o PRIMEIRO cruzamento de zero, não o mínimo: os finais das
descidas são violações TRIPLAS a -3.7e-3..-4.2e-3 (Lemma A + Lemma B + Q8),
verificadas por FD em múltiplos h — ver `F14-tripla-deep-triple-violations.md`.
A atribuição de canal "chidot $\neq$ near-boundary A_HH" vale para este ponto
(rho_HH 0.27), mas o mínimo da descida de Sdot_V manteve rho_HH 0.82 —
a atribuição fica refinada em F14.
