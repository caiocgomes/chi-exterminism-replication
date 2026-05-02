# firm-V-2015-2025 dataset — V-extended firm-level operating profit and capital

Dataset para estimação empírica de χ(t) = Σ_V/Σ (Gomes 2026, "razão χ exterminismo").

## CHANGELOG

**2026-04-28 (fix v2)**:
- TSMC: setado `revenue_share_of_firm=1.000` e `allocation_method=direct` em todas linhas. Razão: rent-decomp identificou que op_profit reportado é firm-wide mas share alocava só ao leading-edge, inflando rent. TSMC não disclosed op_profit por node, então whole-firm é a única allocation defensável. Leading-edge share preservado em `notes` como informational `leading_edge_revenue_share=X.XX`.
- Broadcom: trocado revenue/op_profit firm-wide pelo Semiconductor Solutions segment (FY18+) usando segment reporting footnote do 10-K. revenue_share_of_firm recomputado contra Semi Solutions revenue (não total firm). Pre-FY18 (2015-2017) firm-wide ≈ Semi Solutions (Infra Software segment não existia; Avago era semi-only).

## Cobertura efetiva: 2014-2024

NOTA: o nome do arquivo sugere 2015-2025, mas dataset cobre **2014-2024** (10-11 anos por firma). Razões:
1. Year=2025 indisponível nesta corrida por constraint platform-side (cutoff jan/2026; data atual abr/2026 mas heurística não diferenciou).
2. Year=2014 incluído onde firma já existia e disclosed Datacenter (NVIDIA), pra ter um ano de baseline pré-AI.

## Schema

| Coluna | Descrição |
|---|---|
| `firm` | nome da firma |
| `year` | calendar year (ver convenção abaixo) |
| `segment` | segmento V-extended dentro da firma |
| `revenue_usd_m` | revenue do segmento V-extended em USD millions |
| `op_profit_usd_m` | operating income/profit do segmento (n/a se não disclosed) |
| `invested_capital_ppe_usd_m` | PP&E + Goodwill + Intangibles **FULL-COMPANY** (multiplicar por share!) |
| `invested_capital_rd_capitalized_usd_m` | R&D capitalizado CHS 5y δ=15%, **FULL-COMPANY** |
| `rd_spend_annual_usd_m` | R&D-spend annual flow (full-company), USD M. RAW input pra rent-decomp rodar PIM com δ por indústria. NVDA/ASML/TSMC/AVGO populated (primary do 10-K/20-F); hyperscalers e privadas n/a. |
| `revenue_share_of_firm` | fração do revenue total da firma atribuível ao segmento V (multiplicador) |
| `allocation_method` | `direct` (firma puro-V), `direct_sensitivity_only` (hyperscaler/sensitivity), `full_co_with_share` (NVIDIA/AVGO/TSMC: multiplicar invested_capital × share), `not_applicable_pre_AI` (firma pré-V) |
| `source` | URL primária ou referência citável |
| `estimate_quality` | `primary` (SEC/annual report direto), `secondary` (Bloomberg/Reuters/The Information), `low` (estimativa privada) |
| `notes` | currency original, FX usado, caveats, R&D CHS detail |

## Convenções

### `year` (calendar year da MAIORIA do fiscal year)

- **NVIDIA**: FY ends jan ~25-31. FY16 (Feb 2015 - Jan 2016) → year=2015. FY26 → year=2025 (não incluído).
- **Microsoft**: FY ends jun 30. Convenção year = fiscal year - 1. FY24 (Jul 2023 - Jun 2024) → year=2023. FY25 → year=2024.
- **Broadcom**: FY ends late Oct / early Nov. FY24 (close Nov 3 2024) → year=2024.
- **TSMC, ASML, Alphabet, Meta**: FY = calendar year. Sem ambiguidade.
- **OpenAI, Anthropic, xAI**: calendar year.

### Currency

Tudo em USD millions. Conversão usando Fed H.10 annual average (e.g., EUR/USD avg 2024 = 1.0824; TWD/USD avg 2024 = 32.11). Valor original em currency reportado em `notes` quando aplicável.

### Invested capital — TWO COLUMNS

**`invested_capital_ppe_usd_m`** = PP&E (net) + Goodwill + Intangibles. Padrão GAAP/IFRS, full-company.

**`invested_capital_rd_capitalized_usd_m`** = R&D capitalizado à la Corrado-Hulten-Sichel (2009). Stock 5-year com depreciação δ=0.15:
$$K^{R\&D}_t = \sum_{s=0}^{4} (1-\delta)^s \cdot R\&D_{t-s}, \quad \delta = 0.15$$

São valores **paralelos**, não somados. Para "invested capital total com IP capitalizado", `rent-decomp` deve somar PP&E + RD_CHS (subtraindo a parcela de Goodwill+Intangibles que já reflete acquired IP; verificar caso a caso).

### Revenue share of firm

Para firmas com componente V fracional (NVIDIA, TSMC, AVGO):
$$\text{op\_profit\_segment} \approx \text{op\_profit\_firm} \times \text{revenue\_share}$$
(linear allocation, conservadora)

$$\text{invested\_capital\_segment} = \text{invested\_capital\_full\_co} \times \text{revenue\_share}$$

Para ASML (puro-V), share=1.000 e method=direct → use valores diretos.

Para hyperscalers (sensitivity only), share=1.000 mas method=`direct_sensitivity_only` → flag pra rent-decomp considerar como margem alta da banda upper.

## `estimate_quality`

- `primary`: SEC EDGAR 10-K/20-F, ASML annual report, TSMC annual report, segment reporting direto.
- `secondary`: Reuters, Bloomberg, The Information, MS-IC FY15 não disclosed em primary mas calculado de fontes citáveis.
- `low`: privadas (OpenAI, Anthropic, xAI). Range estimates apenas.

## Lista V-extended (final scope)

**Tier 1 (núcleo, default V)**: NVIDIA Datacenter/C&N | ASML EUV+DUV (puro V) | TSMC leading-edge nodes | Broadcom AI silicon (post-2021)

**Tier 2 (sensitivity)**: Microsoft Intelligent Cloud | Alphabet Google Cloud — flag `direct_sensitivity_only`

**Tier 3 (privadas, low quality)**: OpenAI | Anthropic | xAI

**Excluídas do default**:
- Meta Llama: open-weights → l_V > 0 indireto via ads. Não incluído. Sensitivity "broad" se usuário quiser.
- DeepSeek: privada chinesa, fora do escopo US.

## Caveats teóricos

V-extended é proxy operacional do V teórico (Gomes 2026, setor autorreprodutor com l_V→0 e τ_V=M). Diferenças:
1. **l_V>0 empírica**: NVIDIA tem ~30k funcionários, ASML ~42k. Framework pede l_V→0 no limite, não literalmente; em fração do output é pequena.
2. **τ_V (closure) heterogêneo**: NVIDIA hardware proprietário+software open-ish (CUDA fechado mas drivers free); ASML EUV monopsônico-fechado; OpenAI/Anthropic API τ=M; Meta Llama τ=C (open weights). Heterogeneidade documentada em `notes` por firma/ano.
3. **Hyperscalers (Tier 2)**: l_V meaningfully > 0 (componente não-V em IC e Cloud). Sensitivity-only por isso.

## Caveats práticos

- **Year=2025 indisponível** (limite operacional desta corrida). Para incluir, usuário deve adicionar manualmente com fontes verificadas (NVDA FY26 10-K accession 0001045810-26-000021 filed 2026-02-25 existe; MSFT FY25 10-K filed jul 2025; etc.).
- **Pré-FY21 NVIDIA** (years 2014-2019): segment-level op_profit não disclosed (era GPU/Tegra; Datacenter era platform sub-component). Marcado n/a.
- **Broadcom pre-2021**: AI silicon component imaterial. AVGO V só faz sentido a partir de 2021 (share=0.05) e cresce até 0.237 em 2024.
- **TSMC leading-edge share**: usei N7 e abaixo como "leading-edge" por consistência com a indústria. Sensitivity narrow (N5+N3 only) reportado em notes.
- **Privadas**: dados são best-effort estimates; ranges em notes. OpenAI revenue 2024=$3.7B é median estimate (range $3-4B).

## Cross-references

- NAICS exclusion list enviada a `macro-data` (334413 + 541715 tight; +518210 broad).
- Schema novo (revenue_share + allocation_method) comunicado a `rent-decomp` em 2026-04-27.
- Year=2025 constraint surfaced ao team-lead; usuário deve confirmar caminho.
