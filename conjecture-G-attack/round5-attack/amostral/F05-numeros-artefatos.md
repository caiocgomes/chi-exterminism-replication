# F05 — Números nos artefatos: CONFIRMADO (todos os headlines sustentados pelos JSONs)

**Claim auditado:** todos os números headline do round 4:
"3.000 economias $\rightarrow$ 1.264 equilíbrios, 0 violações (dentro e fora de K)";
"30.000 amostras adversariais $\rightarrow$ 2.535 equilíbrios viáveis, 0 violações";
"refinamento estaciona em +1.1e-6"; "margem em K \in [0.12, 0.49]";
"chi0 até 0.006; max_share até 0.9989; rho(A_VV) até 0.99";
"Gate A0: \partial\chi/\partial\pi_H > 0 em 60/60"; "D2 > 0 em 600/600".

**Método:** leitura cruzada dos JSONs de saída com os claims nos .md; para os
dois instrumentos principais, re-execução byte-a-byte (F01). Todos os JSONs
são gerados pelos scripts (código de escrita direto, sem pós-processamento
manual).

**Resultado — todos os números conferem:**

| Claim | Artefato | Veredito |
|---|---|---|
| 3.000 economias, 1.264 equilíbrios | `27-round4-F2-census-results.json`: accepted_econ=3000; K=495 + nonK=769 = 1264 | OK (reproduzido) |
| 0 violações Lemma A/B/Q8 dentro e fora de K | counts: 6 buckets todos 0; n_worst_cases=0 | OK |
| Margem em K [0.12, 0.49] | margins_K.ratio_defl_over_pos: min -0.487, max -0.119 | OK |
| Validação forma fechada vs FD $\leq$ 2e-9 | closedform_vs_fd_worst: 1.2–2.0e-9 | OK |
| Multiplicador operacional 3.4e-9 | operational_multiplier_worst=3.37e-9 | OK |
| 30.000 amostras, 2.535 viáveis, 0 violações | `28-round4-F2b-sharpness-results.json`: n_samples=30000, n_viable=2535, violations 0/0/0 | OK (reproduzido) |
| Plateau +1.1e-6 | refined_min_chidot=1.12300136746928e-06 | OK (reproduzido a 15 dígitos) |
| chi0 até 0.006 | chi0_min_seen=0.006058 | OK |
| max_share até 0.9989 | maxshare_max_seen=0.998909 | OK |
| Gate A0 60/60 | gate_A0.n_checked=60, n_dchi_negative=0, worst_relerr=4.4e-9 | OK |
| D2 > 0 em 600/600 | `26-round4-F1-results.json` D2_signs pos=600/neg=0 | OK |
| F3 adversarial: 1.513 equilíbrios, 0 Delta negativos | `29-round4-F3-lemmaB-results-adversarial.json`: n_equilibria=1513, Delta_negative_count=0 | OK |

**Duas observações de redação (não são erros de número):**

1. "\rho(A_VV) até 0.99" refere-se ao suporte do sampler (corner 2 sorteia
   rho_t \in [0.90, 0.99]); o JSON não reporta o rho máximo ENTRE os 2.535
   viáveis — a auditoria em F04 preenche esse número. Mesma distinção
   suporte-vs-viável para "chi0 até 0.006" (o mínimo VISTO é 0.006, mas só
   12 dos 1264 equilíbrios do censo têm chi0 $\leq$ 0.05 — ver F02).
2. O F1 md diz "validadas contra diferenças finitas a ~1e-9"; o pior caso de
   pdot_V é 2.2e-6 (`L4_pdotV`). Não afeta a cadeia Q8 (pdot_V não entra em
   chidot), mas o "~1e-9" é otimista para essa derivada por 3 ordens.

**Tamanho do efeito:** nenhum — todos os números headline são sustentados
pelos artefatos e reproduzidos independentemente.
