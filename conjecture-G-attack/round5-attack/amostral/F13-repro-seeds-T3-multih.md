# F13 — Repro com seeds adicionais + protocolo multi-h (T3) nos recordes

**Claim auditado (coord Repro + T3):** (a) rode o censo com $\geq$ 2 seeds
adicionais e compare counts/violações; (b) para recordes com |chidot| <
1e-4, exigir validação multi-h (1e-3, 1e-4, 1e-5): se o sinal da forma
fechada não reproduzir em todos os h, não é violação.

## (a) Repro — CONFIRMADO sem divergências

`08-repro-seeds.py`, censo completo (3.000 economias, prior idêntico ao 27,
mesmo loop de aceite):

| Seed | Equilíbrios | K | nonK | Viol. Lemma A | Viol. Lemma B | Viol. Q8 |
|---|---|---|---|---|---|---|
| 2026 (original) | 1.264 | 495 | 769 | 0 | 0 | 0 |
| 2027 | 1.230 | 562 | 668 | 0 | 0 | 0 |
| 2028 | 1.198 | 520 | 678 | 0 | 0 | 0 |

Mortes: D_HB_LO 6.750/6.732/6.800, D_VB_LO 986/1.038/1.002 — estáveis.
A variação de counts (1.264 vs 1.230 vs 1.198, ~5%) é amostral normal
(seed 2026 já tinha 1.264 de 9.000 tentativas; a taxa de viabilidade por
tentativa é 13.3-14.0% nos três). **Nenhuma divergência de claim: o "0
violações" do censo é reproduzível em counts e em violações.**

## (b) Multi-h nos recordes (T3) — protocolo passa nos dois

`11-multih-records.py`: forma fechada vs FD em h \in {1e-3, 1e-4, 1e-5, 1e-6,
1e-7} nos dois recordes com |chidot| < 1e-4:

| Recorde | chidot (fechada) | Sinal por h (5 valores) | pior relerr |
|---|---|---|---|
| Recorde refinado do round 4 (28) | +1.123e-6 | **+ em todos os h** | 9.1e-7 |
| Violador F07 | -7.692e-7 | **- em todos os h** | 1.1e-4 (h=1e-7; absoluto ~8e-11) |

Conclusão: o recorde do round 4 é genuinamente positivo (não é ruído de
detector) e a violação F07 é genuinamente negativa — o protocolo T3 não
derruba nenhum dos dois; ele certifica ambos. Protocolo a partir de agora
padrão para qualquer candidato com |chidot| < 1e-4 (e < 1e-3 por margem de
segurança), incluindo os finais de descida dos próximos rounds.

## Nota sobre o "plateau" (conexão com F04)

O recorde do round 4 (chi0 = 8.9e-5, wedge ~ aniquilado) tem chidot
+1.123e-6 e passa multi-h — mas lembrar que F04 mostrou o mesmo ponto a
30x do mínimo alcançável com seeds novos (3.5e-8); a estrutura do plateau é
wedge $\rightarrow$ 0, e o multi-h confirma que ele nunca cruza (16k vizinhos limpos).

**Arquivos:** `08-repro-seeds.py`, `08-repro-seeds-results.json`,
`11-multih-records.py`, `11-multih-records-results.json`.
