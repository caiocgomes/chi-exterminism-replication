# Frente Obstáculo 5 — Calibração empírica da economia frontier-AI (abril 2026)

**Data: 2026-04-30. Escopo:** estimar primitivos $(\rho(A_{VV}), \rho(A_{HH}), \pi_H, r_V, \max_h b_H, \chi_0, \mathrm{align}(b_H, A_{VH}), \varepsilon)$ para a economia frontier-AI em abril 2026 e checar (i) se a economia está em $K_{\text{composite}}^{\dagger}$, (ii) se está near Canal B, (iii) sinal de $G_{\text{refined}}^{(2),\text{new}}$. Limite-tempo: 90 min. Convenção V: paper-strict do `appendix-empirical-chi-en.tex` (NVIDIA Datacenter + TSMC AI-accelerator + ASML EUV-AI + Frontier labs).

---

## 1. Definição de $V$ adotada

V-paper-strict (consistente com Tabela 4 do appendix `appendix-empirical-chi-en.tex`):

| Sub-setor | Empresa(s) representativa(s) | Receita CY 2025 (USD B) |
|---|---|---|
| $V_1$ | NVIDIA Datacenter (Compute + Networking) | 193.7 |
| $V_2$ | TSMC AI-accelerator slice (foundry, leading-edge) | 18.0 |
| $V_3$ | ASML EUV+High-NA fração tied-AI | 9.7 |
| $V_4$ | Frontier labs blended (OpenAI + Anthropic + xAI) | 25.0 |
| **Total $V$** | | **246.4** |

Notas:
- NVIDIA datacenter $193.7B é o número FY2026 reportado (ano fiscal terminado 25-jan-2026, equivalente CY2025). Fonte: NVIDIA press release 25-fev-2026.
- TSMC AI-accelerator high-teens % de revenue total ~$103B (HPC 58%, AI accelerator é subconjunto de HPC reportado pela direção).
- ASML EUV $13.8B em 2025 com 48 sistemas; aplicamos fator 70% para isolar fração AI-tied (TSMC + Samsung leading-edge AI), excluindo nodes mais antigos.
- Frontier labs receita 2025 actual ≈ $13B (OpenAI) + $5B (Anthropic) + $0.5B (xAI) = $18.5B. ARR já em abril 2026: $25B (OpenAI) + $30B (Anthropic). Tomamos média rolling year ~$25B como aproximação CY 2025-Q1 2026.

Exclusão deliberada (paper-strict): hyperscalers (Microsoft Azure AI, Google Cloud AI, AWS AI) ficam em H. Sensibilidade V-extended-mega na §6.

## 2. Matriz $A_{VV}$ e espectro

Fluxos $V \to V$ (USD bilhões, CY 2025, melhor estimativa de fontes públicas):

| De \ Para | $V_1$ NVIDIA | $V_2$ TSMC | $V_3$ ASML | $V_4$ Labs |
|---|---|---|---|---|
| $V_1$ NVIDIA | 2.0 (R&D interno) | 0 | 0 | **15.0** (GPUs para labs) |
| $V_2$ TSMC | **14.0** (wafers AI) | 0 | 0 | 0 |
| $V_3$ ASML | 0 | **5.0** (EUV-AI) | 0 | 0 |
| $V_4$ Labs | 0 | 0 | 0 | 0 |

Justificativa dos fluxos:
- $V_2 \to V_1$ ($14B): NVIDIA COGS $63B / receita $216B = 29%; ~70% disso é wafers (~$44B); ~$14B vai à TSMC AI-foundry (resto AMD/Broadcom/outros).
- $V_3 \to V_2$ ($5B): TSMC ~50% dos sistemas EUV em 2025; ASML revenue from TSMC ≈ $7B; $5B alocado à fração AI-leading-edge.
- $V_1 \to V_4$ ($15B): labs gastaram ~30-40% de revenue em compute em 2025; $25B × 60% (parte direta, fora cloud) = $15B fluxo direto NVIDIA→labs.
- Diagonal $V_1 \to V_1$ ($2B): NVIDIA usa sua própria stack para R&D interno (DGX clusters Blackwell, Megatron treinamento).
- $V_4 \to V_*$ todas zeradas: labs não vendem para o restante do bloco V (vendem para H — empresas, consumers).

Coeficientes per-dollar-of-output ($A_{VV}[i,j] = \mathrm{flow}_{ij}/\mathrm{output}_j$):

$$
A_{VV} \approx \begin{pmatrix} 0.010 & 0 & 0 & 0.600 \\ 0.072 & 0 & 0 & 0 \\ 0 & 0.278 & 0 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}
$$

Cálculo do espectro:
$$\rho(A_{VV}) = 0.0103.$$

**Achado central 1: o bloco V é estruturalmente acíclico.** A matriz $A_{VV}$ é uma cadeia $V_3 \to V_2 \to V_1 \to V_4$ com $V_4$ como sumidouro (linha zero). Não há ciclo material no bloco V — labs não vendem para NVIDIA, NVIDIA não vende para ASML, ASML não vende para labs. Apesar de coeficientes off-diagonais grandes (0.60, 0.28, 0.07), o espectro é dominado pela maior entrada diagonal ($a_{11} = 0.010$, NVIDIA self-use). Estrutura de cadeia em vez de loop é o motivo de $\rho$ baixo.

## 3. $r_V$ por sub-setor e bloco

Estimativas de retorno-líquido-de-WACC (ROIC menos r* benchmark):

| Sub-setor | ROIC (FY 2025) | $r_V$ (após r* = 8%) |
|---|---|---|
| $V_1$ NVIDIA Datacenter | ~38% | 0.30 |
| $V_2$ TSMC AI | ~26% | 0.18 |
| $V_3$ ASML EUV | ~26% | 0.18 |
| $V_4$ Frontier labs | negativo (perda operacional) | -0.20 |

Op profit por sub-setor (USD B): $V_1 \approx 130$, $V_2 \approx 7$, $V_3 \approx 4$, $V_4 \approx -8$. NVIDIA domina 95% do op profit do bloco. Pesando $r_V$ pelas magnitudes positivas: $r_V^{\text{block}} = 0.291$.

Composto espectral:
$$(1 + r_V^{\text{block}}) \cdot \rho(A_{VV}) = 1.291 \cdot 0.0103 = 0.0133.$$

**Margem ao threshold $K_{\text{composite}}^{\dagger}$ ($\leq 0.85$): 0.837.** Margem extrema.

## 4. $\rho(A_{HH})$, $\pi_H$, $\pi_V$, $\max_h b_H$, $\varepsilon$, $\mathrm{align}$

**$\rho(A_{HH}) \approx 0.55$** (estimativa BEA Use table US 71-setor 2024; coluna média de inputs intermediários ≈ 0.50–0.60 do gross output; primary inputs absorvem ~40% — bem-bounded).

**$\pi_H \approx 0.03$**: pressão redistributiva (welfare expansion, salário-mínimo, healthcare). US baseline 2025-2026: salário mínimo federal estagnado, sem expansão Medicare; algumas mudanças estaduais marginais. Quantitative: 3% do GDP em transferências sociais marginais novas é otimista.

**$\pi_V \approx 0.02$ (US-weighted) / $\pi_V \approx 0.05$ (EU-weighted)**: regulação sobre o substrato material de V. EU AI Act fully active 2-ago-2026 com sanctions €15M ou 3% de turnover global; Energy Efficiency Directive (data centers >1MW waste-heat reuse, >85 TJ energy management). US: zero política federal análoga em abril 2026 (executive orders Biden revogados; framework patchwork). Frontier-AI é ~75% US-located → blend $\pi_V \approx 0.02$.

**$\max_h b_H = 0.334$** (BLS Consumer Expenditure Survey 2024, housing 33.4% — release fev-2026). Outras: transport 17.0%, food 12.9%, personal insurance/pensions 12.5%, healthcare 7.9%. Margem ao threshold $K_{\text{composite}}$ ($\leq 0.85$): 0.516.

**$\chi_0$**: dois números, dois usos.
- **$\chi_0$ Marx-strict (paper-strict V-rent / total surplus)**: extrapolando trajetória do appendix Tabela 4 (2024: 1.68%) com NVIDIA datacenter +68% e Σ +5%, abril 2026 ≈ **1.5%** (banda 1.2-2.0%). **Bem abaixo** do floor $\chi_0^{\text{floor},\text{emp}} = 0.40$.
- **$\chi_0$ paper-proxy (M7 capital share + corp profit share)**: ≈ **0.55** (banda 0.43-0.62, conforme §sec:realistic-calibration do paper-en-part2.tex linhas 484-504). **Acima** do floor.

A discrepância é estrutural, não medição. O paper usa o proxy largo para ancorar $K_{\text{composite}}$ porque o resultado teórico de Q8 depende de "massa de monopoly rent que pode ser redistribuída", não da fração estritamente AI-frontier. Para checar $K^\dagger$ uso $\chi_0 = 0.55$ (consistente com a calibração do paper).

**$\varepsilon \approx 0.126$** (column-sum agregado de $A_{VH}$, fração de inputs de H em produção V). Decomposição: NVIDIA H-input ratio ~10% (energia, packaging, ops), TSMC ~13% (energia, materials, water), ASML ~40% (precision optics, assembly), labs ~25% (cloud-via-hyperscaler resale + people). Pesado por output: 12.6%. Está dentro da banda $[0.10, 0.20]$ que o paper corrolário-Q8-eps-program assume como caso empírico.

**$\mathrm{align}(b_H, A_{VH}) \approx 0.5$**: argumento de §sec:realistic-calibration do paper. Cesta H-trabalhador (33% housing, 17% transport, 13% food) e V-inputs ($A_{VH}$: electricidade, materiais, infraestrutura física) overlapam substantivamente — basket inclui utilities, transport fuel, packaged foods cuja produção depende dos mesmos inputs materiais que V consome. Não é configuração contrafactual de C2.0 (basket exclusivamente em $H_1$ V-mediado, $V$-input em $H_2$ ortogonal). Estimativa central 0.5; banda [0.4, 0.6].

## 5. Cálculo de $G_{\text{refined}}^{(2),\text{new}}$ e checagem $K^\dagger$

Forma do paper (proposta da Frente $\beta$ + integradora):
$$
G_{\text{refined}}^{(2),\text{new}}(\theta; C_1, C_2) := (1 - \max_h)\chi_0 - C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h - C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h
$$

com $\mathcal{S}_V = 1/(1 - (1+r_V)\rho(A_{VV}))$. Heurística $C_1 = 0.5$, $C_2 = 1$.

| Quantidade | Valor |
|---|---|
| $\mathcal{S}_V$ (bound espectral) | 1.014 |
| $\mathcal{S}_V$ (operator-norm exato $\|(I-(1+r_V)A_{VV})^{-1}\|_2$) | 1.485 |
| termo 1 = $(1-\max_h)\chi_0$ | 0.3663 |
| termo 2 = $C_1 \cdot \mathrm{align} \cdot \pi_H \cdot \max_h$ | 0.0025 |
| termo 3 = $C_2 \cdot \varepsilon \cdot \mathcal{S}_V \cdot \mathrm{align} \cdot \max_h$ (espectral) | 0.0213 |
| termo 3 = (operator-norm exato) | 0.0313 |
| $G_{\text{refined}}^{(2),\text{new}}$ (espectral) | **+0.3425** |
| $G_{\text{refined}}^{(2),\text{new}}$ (op-norm exato) | **+0.3325** |

Checagem $K_{\text{composite}}^{\dagger}$:
- composto $0.0133 \leq 0.85$ ✓
- $\max_h b_H = 0.334 \leq 0.85$ ✓
- $\chi_0$ (paper-proxy) $= 0.55 \geq 0.40$ ✓

**Resultado: economia frontier-AI abril 2026 está em $K_{\text{composite}}^{\dagger}$ com margem extrema em todas as três cláusulas.** $G_{\text{refined}}^{(2),\text{new}} > 0$ por construção (termo 1 domina termos 2+3 em ~10×).

## 6. Distância a Canal B e robustez de fronteira de V

**Margens componentes-by-componente:**
- $d_{\text{spectral}} = 0.85 - 0.0133 = 0.837$ (margem ao threshold composto)
- $d_{\text{basket}} = 0.85 - 0.334 = 0.516$ (margem à concentração da cesta)
- $d_{\text{orthogonality}} = 1 - 0.5 = 0.5$ (margem à configuração ortogonal C2)

**Nenhuma margem $< 0.20$** — não está near Canal B em nenhum eixo.

**Sensibilidade V-extended-mega (hyperscalers em V).** Adicionando Microsoft Azure AI + Google Cloud AI + AWS AI como $V_5$ (~$200B revenue 2025), o fluxo dominante NVIDIA→hyperscalers ($130B) entra em $A_{VV}$. Mas a estrutura permanece de cadeia: $V_5 \to V_1$ é praticamente zero (hyperscalers não vendem GPU design back para NVIDIA). Resultado:

| Cenário | $\rho(A_{VV})$ | composto | em $K^\dagger$? |
|---|---|---|---|
| V-paper-strict | 0.010 | 0.013 | ✓ (margem 0.84) |
| V-extended-mega (hyperscalers em V) | 0.050 | 0.060 | ✓ (margem 0.79) |
| V-2027 projeção (NVIDIA $400B + labs $80B) | 0.013 | 0.017 | ✓ (margem 0.83) |

Nem mesmo a expansão mais agressiva da fronteira de V coloca a economia próxima do threshold. O motivo é estrutural: o bloco V atual é organizado como cadeia de fornecimento (lithography $\to$ foundry $\to$ chip design $\to$ models/cloud), não como loop. O auto-consumo só apareceria se labs começassem a vender para NVIDIA (modelos de chip-design via Claude Code? marginal hoje, ~$0.5B vs $14B foundry-flow) ou se hyperscalers vendessem GPU designs para NVIDIA (não acontece estruturalmente).

## 7. Achados secundários e limitações

**1. $\chi_0$ Marx-strict ainda em fase inicial.** A trajetória $\chi$ paper-strict mostra **crescimento exponencial sustentado** (10× em 10 anos, +68% só em 2024-2025) mas magnitude absoluta de 1.5% diz que o regime "saturação exterminista" é projeção de longo prazo, não estado atual. A janela "se fecha" é tendencial, não imediata.

**2. NVIDIA é o gargalo único.** ~95% do op profit V em 2025 = NVIDIA. ASML+TSMC+labs juntos = 5%. Isso significa que a Conjectura G operacional, no regime atual, depende essencialmente da política sobre 1 firma (anti-trust, taxação compute, regulação). Análise política do paper (corolário-Q8-eps-program) ganha tração concreta: regulação do substrato material de V pode operar via NVIDIA-specific.

**3. Trade war China e CHIPS exclusion.** NVIDIA outlook FY2027 explicitamente exclui China datacenter compute revenue. Isso **remove** ~10-15% da projeção 2027 e segmenta empiricamente o modelo: V-block efetivamente US-Taiwan-Korea-NL, não global.

**4. Open-frontier collapse de margem.** DeepSeek V4 a $0.28/$0.42 vs Claude Opus $5/$25 (18× cheaper input) representa pressão de comoditização sobre $V_4$ (labs). Se open-frontier matures and consumer-pricing collapses 50% em 2027, $r_V$ de labs vira ainda mais negativo, diminuindo seu peso em $r_V^{\text{block}}$. $\rho$ não move (labs já são linha-zero em $A_{VV}$); composite move marginalmente.

**5. Limitação principal:** dados de fluxos $V \to V$ são estimativas, não dados de IO-table 71-setor publicados. BEA Use table 2024 publicada não desagrega "AI accelerator chip" como setor. Próximo iteração: replicar com BEA IO-table 71-setor + treatment manual de AI subsectors via SEC EDGAR. Banda de incerteza em $\rho(A_{VV})$: $[0.005, 0.20]$ se incluirmos cenários tipo "all hyperscalers in V + NVIDIA buys cloud capacity from itself". Mesmo no extremo superior, composto $= 0.26$ ainda dentro de $K^\dagger$ com margem $0.59$.

**6. Frente Obstáculo 5 não testou cenário catastrófico.** Se em 2030+ labs entrarem em loop produtivo com NVIDIA (chip design assistido por LLMs internalizado, $V_4 \to V_1$ flow $\geq 30B), $A_{VV}$ ganha ciclo, $\rho$ pode pular para 0.3-0.5. Esse é o regime que Canal B caracteriza — mas é programa futuro, não state atual.

## 8. Memo final ($\approx 250$ palavras)

A economia frontier-AI em abril 2026 está em $K_{\text{composite}}^{\dagger}$ com margem extrema em todas as três cláusulas. A descoberta empírica relevante é que o bloco V é estruturalmente **acíclico**: cadeia de fornecimento ASML $\to$ TSMC $\to$ NVIDIA $\to$ labs, sem loop de retorno. Apesar de coeficientes off-diagonais grandes (NVIDIA $\to$ labs absorve 60% do output de labs), o espectro $\rho(A_{VV}) \approx 0.010$ é dominado por auto-consumo NVIDIA marginal, não por circulação interna. Composto $(1+r_V) \cdot \rho(A_{VV}) = 0.013 \ll 0.85$ — margem 0.84 ao threshold.

Os outros eixos confirmam a posição: $\max_h b_H = 0.334$ (BLS housing share, margem 0.52), $\chi_0 = 0.55$ (paper-proxy, margem 0.15 acima do floor), $\mathrm{align}(b_H, A_{VH}) \approx 0.5$ (basket trabalhador overlapa substantivamente com $V$-inputs via electricidade, materials, infrastructure — orthogonalidade C2.0 é estruturalmente impossível em economia onde working class consome inputs foundationais). $G_{\text{refined}}^{(2),\text{new}} = +0.34$ no calibração central; +0.33 com $\mathcal{S}_V$ exato (operator-norm $\|(I-(1+r_V)A_{VV})^{-1}\|_2 = 1.49$, não muito acima do bound espectral 1.01 — não há near-imprimitive issue na economia real).

Não está near Canal B em nenhum dos três eixos. O regime futuro onde isso muda exige labs entrarem em loop produtivo com NVIDIA (chip-design via LLM internalizado), $V_4 \to V_1$ flow $\geq 30B). Hoje esse fluxo é $\sim 0$. **Conclusão: Canal B é regime extremal teórico no limite $\rho \to 1$**, não regime AI-frontier observável em 2026. A conjectura G operacional vale com folga material em todas as economias compatíveis com a estrutura de produção atual; a janela exterminista permanece aberta — mas via $\chi_0$ Marx-strict subindo de 1.5% (rate observado) para 40%+ via crescimento $V$-rent, não via colapso de Q8.

---

## Sources

- NVIDIA Q4 FY2026 / FY2026 results, 25-fev-2026: <https://nvidianews.nvidia.com/news/nvidia-announces-financial-results-for-fourth-quarter-and-fiscal-2026>
- TSMC Q4 2025 earnings call, 15-jan-2026: HPC 58% of FY25 revenue, AI accelerator high-teens % of total
- ASML Q4/FY2025, 28-jan-2026: <https://www.asml.com/en/news/press-releases/2026/q4-2025-financial-results>
- OpenAI/Anthropic ARR April 2026: <https://www.saastr.com/anthropic-just-passed-openai-in-revenue-while-spending-4x-less-to-train-their-models/>; The Information, 5-mar-2026
- Hyperscaler capex: <https://introl.com/blog/hyperscaler-capex-600b-2026-ai-infrastructure-debt-january-2026>; <https://futurumgroup.com/insights/ai-capex-2026-the-690b-infrastructure-sprint/>
- API pricing April 2026: <https://www.tldl.io/resources/llm-api-pricing-2026>; <https://intuitionlabs.ai/articles/ai-api-pricing-comparison-grok-gemini-openai-claude>
- DeepSeek V4 pricing: <https://api-docs.deepseek.com/quick_start/pricing>; <https://fortune.com/2026/04/24/deepseek-v4-ai-model-price-performance-china-open-source/>
- BLS Consumer Expenditure Survey 2024: <https://www.bls.gov/news.release/pdf/cesan.pdf>; <https://www.bls.gov/opub/ted/2026/housing-and-transportation-accounted-for-50-percent-of-household-spending-in-2024.htm>
- EU AI Act enforcement Aug 2026: <https://www.whitecase.com/insight-alert/energy-efficiency-requirements-under-eu-ai-act>; EU data center package Q1 2026
- $\chi$ trajectory anchor: `outputs/.drafts/appendix-empirical-chi-en.tex` Tabela 4 (US 2015-2024 paper-strict)
- $K_{\text{composite}}$ definition + realistic-calibration argument: `outputs/.drafts/paper-en-part2.tex` linhas 380, 484-504
