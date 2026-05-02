# Inventário de arquivos — `.drafts/macro-data/`

Mantido por `macro-data` agent. Atualizado: 2026-04-27.

## Deliverables (em uso por outros agentes)

| Arquivo | Conteúdo | Consumidores |
|---|---|---|
| `Sigma-total-2015-2025.csv` | **Σ_total agregado**, painel anual 2015-2025, 3 variantes (base/gross/pretax). USD bilhões nominais. | synth-writer, dual-valid |
| `sigma_total.csv` | Cópia idêntica do anterior (snake_case alias) | reprodutibilidade |
| `sigma_total_README.md` | Documentação Σ_total: composição NIPA, FRED IDs, identidade contábil, avisos | synth-writer (apêndice) |
| `nipa_identity_check.csv` | Auditoria identidade GDI=COE+W260+CFC+Tax+GovtSE+stat_disc, resíduo 0.05% | synth-writer (apêndice) |
| `sigma_by_industry_2015-2023.csv` | Painel sectoral OS por NAICS 3-dígito (88 indústrias × 9 anos × 7 medidas) | dual-valid |
| `profit_share_by_v_spec.csv` | **profit_share não-V** (proxy de r_H), 4 V-apertures × 9 anos | dual-valid |
| `profit_share_README.md` | Documentação profit_share: nomenclatura (NÃO é r_H), V-aperture specs, cobertura | dual-valid, synth-writer |

## Source data baixadas (FRED, raw)

| Arquivo | FRED ID | Conteúdo |
|---|---|---|
| `W260_net_op_surplus_private.csv` | W260RC1A027NBEA | Net Operating Surplus, Private Enterprises (NIPA T1.10 line 13) — **base de Σ_total** |
| `GDI_total.csv` | GDI | Gross Domestic Income agregado |
| `COE_compensation.csv` | COE | Compensation of Employees agregado |
| `COFC_total.csv` | COFC | Consumption of Fixed Capital agregado (T1.10 line 17) |
| `W254_taxes_net_subs.csv` | W254RC1A027NBEA | Taxes on production and imports less subsidies (T1.10 line 9-10) |
| `A108_subsidies.csv` | A108RC1A027NBEA | **Mau nome**: na verdade é Current surplus of government enterprises (T1.10 line 14). Renomear quando puder. |
| `GDPDEF.csv` | GDPDEF | GDP deflator (2017=100), pra deflação |
| `PROPINC_proprietors.csv` | PROPINC | Proprietors' income (sub-componente W260) |
| `A053_net_op_surplus_total.csv` | A053RC1A027NBEA | Corporate profits pre-tax (cross-check W260) |
| `B057_net_op_surplus_corporate.csv` | B057RC1A027NBEA | Undistributed corporate profits (não usado em deliverable) |

## Source data de outras fontes (BEA archived)

| Arquivo | Fonte | Conteúdo |
|---|---|---|
| `ComponentsOfVa.zip` | BEA archived (descontinuada set/2024) | ZIP com Components of Value Added by Industry |
| `ComponentsOfVA.xlsx` | extraído do ZIP | 88 indústrias × 14 sheets × 1998-2023, base do `sigma_by_industry_2015-2023.csv` e `profit_share_by_v_spec.csv` |
| `ComponentsOfVAAppendix.xlsx` | extraído do ZIP | metadata appendix |
| `ComponentsOfVaInfo.xlsx` | extraído do ZIP | info methodology |

## Probes descartados (não usar)

| Arquivo | Razão |
|---|---|
| `W255_NOT_USED_probe_discard_actually_net_interest.csv` | Identificado errado na ida (é "Net interest", não "Corporate profits"). Renomeado pra evitar nova confusão tipo a do sanity flag de team-lead 2026-04-27. |
| `W007_taxes_production.csv` | ID errado (é Federal current tax receipts). Probe descartado. |
| `W006_taxes_net_subs.csv` | ID errado (é Federal current tax receipts). Probe descartado. |
| `W056_taxes_production.csv` | ID retornou HTML (404 disfarçado FRED). Não é série válida. Arquivo é HTML salvo. |
| `A4002_compensation_employees.csv` | ID retornou HTML (404 disfarçado FRED). Não é série válida. |
| `A019_total_CFC.csv` | ID errado (é Net exports, não CFC). Probe descartado. |
| `A048_consumption_fixed_capital.csv` | ID errado (é Rental income, não CFC). Probe descartado. |
| `A553_business_transfer.csv` | Série existe, mas não usada em nenhum deliverable corrente. |
| `macro_MOCK_overwritten_by_dual_valid.csv` | Mock placeholder, não tocar. |

## Bloqueios

- **r_H proper (OS/K)**: requer BEA Fixed Assets Table 3.1ESI, que precisa de chave API BEA. Pedido pendente com team-lead. Sem chave, fallback é `profit_share_non_V` (OS/VA, conceito diferente, documentado).
- **ρ(A_HH) spectral (task #4)**: requer BEA IO Make/Use tables, mesmo bloqueio API. Diferido como agenda no apêndice por decisão team-lead.
- **Sectoral 2024-2025**: BEA descontinuou "Components of Value Added by Industry" em set/2024. Painel sectoral termina em 2023. Painel agregado Σ_total estende a 2025 via NIPA total.

## Convenções

- USD bilhões nominais (current dollars), exceto onde explicitamente em milhões (sectoral CSVs do BEA: USD millions).
- Quando precisar deflacionar: usar `GDPDEF.csv` (2017=100).
- Identifica série sempre por **FRED ID exato** + **título oficial** + **NIPA table line**, nunca por palpite de nome de arquivo.
