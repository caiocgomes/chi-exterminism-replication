"""
Frente Obstáculo 5 — Calibração empírica da economia frontier-AI (abril 2026).

Constrói uma economia 4x4 V-block (NVIDIA, TSMC, ASML, frontier labs) e
H-block agregado (energia, food/housing/transport, ICT-non-frontier, manufaturas)
para checar se está em K_composite^† (cláusula composta (1+r_V)·rho(A_VV) <= 0.85)
ou near Canal B.

Fontes (todas em 21-obs5-frontier-AI-calibration.md):
- NVIDIA FY26 (CY 2025): $215.9B receita, $193.7B datacenter
  https://nvidianews.nvidia.com/news/nvidia-announces-financial-results-for-fourth-quarter-and-fiscal-2026
- TSMC 2025: ~$103B revenue, HPC 58% (~$59.7B), AI accelerator high-teens (≈$18B)
  TSMC Q4 2025 earnings call
- ASML 2025: €32.7B (~$36.6B) revenue, EUV €11.6B, 48 EUV systems
  https://www.asml.com/en/news/press-releases/2026/q4-2025-financial-results
- OpenAI / Anthropic / xAI 2025 ARR (Apr 2026): OpenAI $25B, Anthropic $30B
  saastr / The Information Mar 2026
- Hyperscaler capex 2025: ~$443B (Big5), 2026 proj $602B-$690B; ~75% AI
  introl.com Jan 2026; futurumgroup Feb 2026
- Frontier API pricing Apr 2026: Claude Opus 4.6 $5/$25, GPT-5.4 $2.50/$15,
  Gemini 2.5 Pro $1.25/$10, DeepSeek V4 $0.28/$0.42
- BLS Consumer Expenditure 2024: housing 33.4%, transport 17.0%, food 12.9%
  https://www.bls.gov/news.release/pdf/cesan.pdf

Convenção: V-extended = paper-strict do appendix-empirical-chi-en.tex
(NVIDIA Datacenter + TSMC leading-edge + ASML EUV + frontier labs OpenAI/
Anthropic/xAI). Não é V-narrow (que seria só labs).
"""

import json
import numpy as np
from pathlib import Path

OUTDIR = Path(__file__).parent
DATA_PATH = OUTDIR / "21-obs5-frontier-AI-data.json"

# ---------------------------------------------------------------------------
# 1. Sectoral revenues (calendar-year 2025, USD billions, V-extended)
# ---------------------------------------------------------------------------

# V-block sub-sectors:
# V1 = NVIDIA datacenter (compute design + AI silicon, leading-edge)
# V2 = TSMC AI-accelerator slice (foundry, leading-edge nodes)
# V3 = ASML EUV+High-NA (lithography, equipment)
# V4 = Frontier labs (OpenAI, Anthropic, xAI: model providers)
#
# Sources: see header. Notes:
#  - NVIDIA datacenter $193.7B (FY26 = CY 2025-Jan).
#  - TSMC AI-accelerator revenue ≈ $18B (high-teens % of ~$103B).
#  - ASML EUV $13.8B → fraction tied to leading-edge AI ≈ 70% = $9.7B
#    (rest serves Samsung/Intel non-AI).
#  - Frontier labs ARR mid-2025-mid-2026: ~$25B blended (OpenAI 2025 actual
#    ~$13B + ARR ramp, Anthropic actual 2025 ~$5B + ARR ramp).
#    Use mid-year rolling average = $25B for V4 revenue.

V1_revenue = 193.7  # NVIDIA datacenter, FY26
V2_revenue = 18.0   # TSMC AI-accelerator (high-teens % of $103B)
V3_revenue = 9.7    # ASML EUV * 70% (AI-tied fraction of leading-edge)
V4_revenue = 25.0   # Frontier labs blended 2025 actual + early 2026 ARR

V_total = V1_revenue + V2_revenue + V3_revenue + V4_revenue

# ---------------------------------------------------------------------------
# 2. Internal V→V flows (the matrix A_VV at $-flows / V-output dollar)
# ---------------------------------------------------------------------------
#
# Direction: A_VV[i,j] = $ that sector j BUYS from sector i, per $ of j's output.
# So column j sums over inputs to j. ρ(A_VV) is what we want.
#
# Public flow estimates (best-effort, USD billions, CY 2025):
#  V1→V4 (NVIDIA sells GPUs to labs): labs spent ~30% of own revenue +
#    huge committed contracts on compute. Ballpark: OpenAI committed
#    $300B to Oracle + AWS + Azure. Direct spend on GPU compute by
#    frontier labs in 2025 ≈ $15B (loose estimate from leaks).
#  V2→V1 (TSMC sells wafers to NVIDIA): NVIDIA's COGS ~25% of revenue =
#    $48B ish, of which TSMC takes ~70% = $34B.
#    Cross-check: TSMC AI-accelerator ~$18B. Difference (~$16B) is
#    AMD/Broadcom/etc. Use $14B for NVIDIA's TSMC spend (most of TSMC
#    AI rev is to NVIDIA + Broadcom).
#  V3→V2 (ASML sells EUV to TSMC): TSMC took ~50% of ASML EUV systems
#    in 2025 → ASML revenue from TSMC ≈ $7B. Leading-edge AI fraction ≈ $5B.
#  V1→V2 (NVIDIA back to TSMC? small); V2→V3 (TSMC back to ASML? near-zero);
#  V1→V3, V2→V4, V3→V4: near-zero.
#  V4→V1, V4→V2, V4→V3: labs don't supply hardware.
#  V1→V1 (NVIDIA self-buys its own products for internal R&D): ~$2B
#    (negligible relative to $194B).
#
# Build matrix in $ billions of flow:

flow_VV = np.zeros((4, 4))  # flow_VV[i,j] = $ from sector i to sector j

# V2 → V1 (TSMC to NVIDIA): $14B
flow_VV[1, 0] = 14.0
# V3 → V2 (ASML to TSMC AI-tied): $5B
flow_VV[2, 1] = 5.0
# V1 → V4 (NVIDIA to frontier labs, direct GPU sales): $15B
flow_VV[0, 3] = 15.0
# V4 → V1 (labs back to NVIDIA via API for inference? near-zero): 0
# V1 → V2 (NVIDIA to TSMC for design IP? small): 0
# V3 → V1 (ASML to NVIDIA? near-zero, NVIDIA is fabless): 0
# Self-flow V1→V1 (internal R&D): $2B
flow_VV[0, 0] = 2.0

# Convert to A_VV[i,j] = flow / output_j (per-dollar-of-output coefficients)
V_revenues = np.array([V1_revenue, V2_revenue, V3_revenue, V4_revenue])
A_VV = flow_VV / V_revenues[np.newaxis, :]  # column j divided by output_j

print("A_VV (per-dollar input coefficients):")
print(A_VV)
print(f"\nColumn sums (input share of V from V): {A_VV.sum(axis=0)}")

rho_A_VV = max(abs(np.linalg.eigvals(A_VV)))
print(f"\nρ(A_VV) = {rho_A_VV:.4f}")

# ---------------------------------------------------------------------------
# 3. r_V (rate of profit / monopoly rent rate) by sub-sector
# ---------------------------------------------------------------------------
#
# r_V_i = (op profit - r* K) / K. For block-aggregate, weight by capital.
# Approximate ROIC (after taking out cost-of-capital):
#  V1 NVIDIA: 75% gross margin, 60% op margin, ROIC ≈ 35-40%, r_V ≈ 0.30
#  V2 TSMC: ROIC ≈ 25%, r_V ≈ 0.18
#  V3 ASML: ROIC ≈ 25%, r_V ≈ 0.18
#  V4 Frontier labs: loss-making (negative). OpenAI projects $74B loss in 2028;
#    current op margin highly negative. r_V ≈ -0.20.
#
# Capital-weighted (using revenue as crude capital proxy is wrong — use op-profit
# share of total V op profit):
#  V1 op profit ≈ $130B (NVIDIA total op income, mostly DC)
#  V2 op profit ≈ $7B (TSMC total ~$45B * AI share 18%)
#  V3 op profit ≈ $4B (ASML * EUV-AI fraction)
#  V4 op profit ≈ -$8B (labs aggregated)
# Total: ~$133B. NVIDIA dominates 98%.

r_V_individual = np.array([0.30, 0.18, 0.18, -0.20])
op_profit_weights = np.array([130.0, 7.0, 4.0, -8.0])
op_profit_weights_pos = np.maximum(op_profit_weights, 0)
r_V_block = float(np.average(r_V_individual, weights=op_profit_weights_pos))
print(f"\nr_V (V-block weighted by positive op profit): {r_V_block:.3f}")

# Composite spectral
composite = (1 + r_V_block) * rho_A_VV
print(f"Composite (1+r_V)·ρ(A_VV) = {composite:.4f}")
print(f"K_composite^† clause: composite ≤ 0.85? {composite <= 0.85}")

# ---------------------------------------------------------------------------
# 4. ρ(A_HH): rest-of-economy self-input share
# ---------------------------------------------------------------------------
#
# H-block IO: typical US 2024 BEA Use table shows average column-sum of
# intermediate inputs ≈ 0.50 to 0.60 of gross output. Spectral radius of
# A_HH (US 71-sector) is around 0.50-0.65 (well-bounded; primary inputs are
# ~40% of gross output in any sector).
# Conservative point estimate: rho(A_HH) = 0.55.

rho_A_HH = 0.55

# ---------------------------------------------------------------------------
# 5. π_H, π_V (redistributive policy intensity, qualitative-quantitative)
# ---------------------------------------------------------------------------
#
# π_H = redistributive pressure on H-side (welfare, min wage, healthcare).
# In US 2024-2026 baseline: stagnant min wage, no major redistribution.
#  π_H ≈ 0.03 (low).
# In EU 2026: AI Act enforcement (Aug 2026) plus Energy Efficiency Directive
# bring some upstream pressure on V's compute substrate.
#  π_V ≈ 0.05 in EU (datacenter PUE limits, GPAI energy reporting).
#  US π_V ≈ 0.01 (no Federal compute regulation).
# Use US-weighted blend (frontier-AI is 75% US): π_H ≈ 0.03, π_V ≈ 0.02.

pi_H = 0.03
pi_V = 0.02

# ---------------------------------------------------------------------------
# 6. max_h b_H (basket concentration, BLS 2024)
# ---------------------------------------------------------------------------
#
# Housing 33.4%, Transport 17.0%, Food 12.9%, Personal insurance/pensions 12.5%,
# Healthcare 7.9%, Entertainment 4.6%.
# max_h b_H = 0.334 (housing).
# WELL BELOW threshold 0.85 of K_composite max-share clause.

max_h = 0.334

# ---------------------------------------------------------------------------
# 7. χ_0 (frontier-AI surplus share)
# ---------------------------------------------------------------------------
#
# Per appendix-empirical-chi-en.tex Table 4: 2024 paper-strict χ = 1.68%,
# extended-ceiling 2.37%. April 2026 extrapolation:
# - 2024→2025 NVIDIA datacenter went $115B → $193.7B (+68%).
# - V-strict numerator scales accordingly.
# - Σ (BEA W260) goes ~$7,343B → ~$7,750B (modest 5%).
# So χ paper-strict 2025/26 ≈ 1.68% × (1.68/1.0) × ... ≈ 2.5-3.0%.
# Let's compute directly:
#   V_total (paper-strict 2025) = NVIDIA DC + TSMC AI + ASML EUV + Broadcom AI
#     ≈ 193.7 + 18.0 + 9.7 + 8 = $229B
#   V_extended (add frontier labs) ≈ 229 + 25 = $254B
#   But χ uses MONOPOLY RENT not revenue. Op profit V-paper-strict:
#     NVIDIA op profit ≈ $120B (DC fraction)
#     TSMC AI op profit ≈ $7B
#     ASML EUV op profit ≈ $4B
#     Broadcom AI op profit ≈ $3B
#     Total: ~$134B → that's pre-r*K subtraction.
#     r*K subtraction at 8% WACC × $300B capital ≈ $24B
#     Σ_V ≈ $110B, with extended ≈ $115B.
#   Σ (W260 2024 was $7,342B; 2025 estimate ≈ $7,800B)
#   χ_paper-strict ≈ 110/7800 ≈ 1.41%
#   χ_extended-ceiling ≈ 130/7800 ≈ 1.67%
# Take central χ_0 ≈ 0.015 (1.5%) as point estimate; band [0.012, 0.020].
#
# IMPORTANT: chi_0 = 0.015 is FAR BELOW the K_composite floor 0.40.
# The paper's chi_0 ≈ 0.55 in §sec:realistic-calibration uses a DIFFERENT
# proxy (M7 capital share + BEA corp profits), not chi_paper-strict.
# That proxy is conservative-rent + everything-rent-like, much wider than V.
# For Q8 model purposes, the paper uses the wider proxy (χ_0 ≈ 0.55, "frontier
# AI economy" broadly = capital share). For the COMPOSITE clause we follow that
# logic and use χ_0 ≈ 0.55.
# But for the trajectory test: "is the V-narrow rent-share approaching χ_0**?",
# Marx-strict χ_0 ≈ 0.015 says "still in early phase".
# We report BOTH.

chi_0_marxstrict = 0.015          # paper-strict V-rent share of total surplus
chi_0_paper_proxy = 0.55          # M7 capital-share proxy used by paper

# ---------------------------------------------------------------------------
# 8. ε (V's input cost from H, the A_VH magnitude)
# ---------------------------------------------------------------------------
#
# ε = average column-sum of A_VH (H-inputs into V production).
# V buys: electricity, real estate, services, raw materials, manufacturing parts.
# NVIDIA COGS = $63B / $216B revenue = 29% — but most of that is wafers (V→V).
# Wafer share of NVIDIA COGS ≈ 70%, leaving ~30% × 29% = 8.7% of revenue =
# energy, packaging, datacenter ops. Roughly $19B / $194B = 10%.
# TSMC COGS ≈ 50%, of which ASML/SK Hynix are V; remainder (energy, fabs,
# materials, water) ≈ 30% × revenue × 0.4 = ~$13B in H-inputs / $103B = 13%.
# ASML COGS ≈ 47%, mostly precision optics + assembly which are H-inputs:
# ~$15B / $36B ≈ 40%.
# Frontier labs: cost = compute (V) + cloud (Azure/AWS resold V?) + people
# (H labor). H-input ≈ 25% of revenue = $6B / $25B = 25%.
# Weighted by V-output: ε ≈ (0.10*194 + 0.13*18 + 0.40*9.7 + 0.25*25)/254
#                    ≈ (19.4 + 2.3 + 3.9 + 6.3)/254 ≈ 31.9/254 ≈ 0.126
epsilon = 0.126

# ---------------------------------------------------------------------------
# 9. align(b_H, A_VH): inferring orthogonality argument from §sec:realistic-calibration
# ---------------------------------------------------------------------------
#
# The paper argues: working-class basket = housing 33%, transport 17%, food 13%
# = same foundational inputs that V production consumes (electricity for DC,
# manufacturing for hardware, real estate for fabs). So basket and A_VH OVERLAP
# strongly — alignment is HIGH (orthogonality = 0).
# However, in the counterex C2 the basket concentrated on H_1 (V-mediated apps:
# media, retail, food/ride-hailing apps) and V's inputs came from H_2 orthogonal.
# In real economy: V's inputs come from H_2 (electricity, semiconductor inputs,
# physical infrastructure), but the basket DOES include electricity (housing
# utilities) and manufactured goods (transport, food packaging). So:
# align(b_H, A_VH) ≈ 0.4-0.6 — basket has substantive overlap with V's inputs.
# Use 0.5 as central point estimate.

align = 0.5

# ---------------------------------------------------------------------------
# 10. Compute G_refined^{(2),new} for this calibration
# ---------------------------------------------------------------------------
#
# G_refined^{(2),new}(θ; C_1, C_2) = (1 - max_h)·χ_0 - C_1·align·π_H·max_h
#                                    - C_2·ε·S_V·align·max_h
#
# where S_V = 1 / (1 - (1+r_V)·ρ(A_VV)) = 1 / (1 - composite).

S_V = 1.0 / (1.0 - composite)

# Use paper proxy for chi_0 (consistent with K_composite paper formulation):
chi_0 = chi_0_paper_proxy

C1 = 0.5
C2 = 1.0

term1 = (1 - max_h) * chi_0
term2 = C1 * align * pi_H * max_h
term3 = C2 * epsilon * S_V * align * max_h
G_refined_new = term1 - term2 - term3

print(f"\n--- G_refined^{{(2),new}} computation ---")
print(f"  S_V = 1/(1-composite) = {S_V:.3f}")
print(f"  term1 = (1-max_h)·χ_0 = {term1:.4f}")
print(f"  term2 = C_1·align·π_H·max_h = {term2:.4f}")
print(f"  term3 = C_2·ε·S_V·align·max_h = {term3:.4f}")
print(f"  G_refined^new = {G_refined_new:.4f}")
print(f"  Sign: {'POSITIVE (Q8 holds)' if G_refined_new > 0 else 'NEGATIVE (Canal B regime)'}")

# Sensitivity to S_V (since A_VV is asymmetric, exact S_V > spectral bound):
S_V_exact = float(np.linalg.norm(np.linalg.inv(np.eye(4) - (1+r_V_block)*A_VV), ord=2))
term3_exact = C2 * epsilon * S_V_exact * align * max_h
G_refined_new_exact = term1 - term2 - term3_exact
print(f"\n  S_V_exact (operator-norm of inverse) = {S_V_exact:.3f}")
print(f"  term3_exact = {term3_exact:.4f}")
print(f"  G_refined^new (using S_V exact) = {G_refined_new_exact:.4f}")

# ---------------------------------------------------------------------------
# 11. Distance to Canal B
# ---------------------------------------------------------------------------
# Canal B = (composite → 1) + (max_h concentrated on V-mediated H_1) +
#          (V's inputs orthogonal to basket).
# Distance proxies:
#  d1 = 0.85 - composite (margin to spectral threshold)
#  d2 = 0.85 - max_h (margin to basket concentration threshold)
#  d3 = orthogonality measure (1 - align)
#
# Smaller d = closer to Canal B.

d_spectral = 0.85 - composite
d_basket = 0.85 - max_h
d_orthogonality = 1 - align

print(f"\n--- Distance to Canal B ---")
print(f"  d_spectral (composite margin to 0.85) = {d_spectral:.3f}")
print(f"  d_basket (max-share margin) = {d_basket:.3f}")
print(f"  d_orthogonality = {d_orthogonality:.3f}")

near_canal_B = (d_spectral < 0.20) or (d_basket < 0.20) or (d_orthogonality < 0.20)
print(f"  Near Canal B (any margin < 0.20)? {near_canal_B}")

in_K_composite_dagger = (composite <= 0.85) and (max_h <= 0.85) and (chi_0 >= 0.40)
print(f"  In K_composite^†? {in_K_composite_dagger}")

# ---------------------------------------------------------------------------
# 12. Forward projection: 2026-2028 if NVIDIA datacenter doubles + labs at $50B
# ---------------------------------------------------------------------------
print("\n--- Forward sensitivity (counterfactual) ---")
# What if NVIDIA datacenter grows from $194B to $400B in 2027?
# What if frontier-labs ARR hits $80B?
# What if internal V→V flow ratio jumps (closed-loop NVIDIA + labs + custom silicon)?

flow_VV_2027 = flow_VV.copy()
flow_VV_2027[0, 3] = 40.0   # NVIDIA→labs grows to $40B
flow_VV_2027[1, 0] = 30.0   # TSMC→NVIDIA scales
flow_VV_2027[2, 1] = 10.0   # ASML→TSMC scales
flow_VV_2027[0, 0] = 5.0    # NVIDIA internal R&D consumes own stack

V_revenues_2027 = np.array([400.0, 36.0, 18.0, 80.0])
A_VV_2027 = flow_VV_2027 / V_revenues_2027[np.newaxis, :]
rho_A_VV_2027 = max(abs(np.linalg.eigvals(A_VV_2027)))
r_V_2027 = 0.32  # NVIDIA still dominates rent
composite_2027 = (1 + r_V_2027) * rho_A_VV_2027
print(f"  2027 ρ(A_VV) projected: {rho_A_VV_2027:.4f}")
print(f"  2027 composite projected: {composite_2027:.4f}")
print(f"  In K_composite^† 2027? {composite_2027 <= 0.85}")

# ---------------------------------------------------------------------------
# 13. V-boundary robustness test: extended-mega (hyperscalers in V)
# ---------------------------------------------------------------------------
#
# The paper-strict V excludes hyperscaler AI compute (Microsoft AI infra,
# Google Cloud AI, AWS AI). If we INCLUDE them as V5 (because they capture
# rent on AI compute via API resale + foundation-model verticals), then:
#   V5 = hyperscaler AI infra revenue: ~$200B in 2025 (estimate)
#     Microsoft AI ≈ $13B annualized (Q4 2025, AI revenue alone),
#     Azure AI infra capex internal ≈ $90B,
#     Google Cloud AI ≈ $70B (cloud revenue, AI-tied),
#     AWS AI ≈ $50B,
#     But COUNTING REVENUE not capex: ≈ $200B AI-tied cloud revenue.
# In V-extended-mega:
#   V1 = NVIDIA datacenter $194B, V2 = TSMC AI $18B, V3 = ASML EUV-AI $9.7B,
#   V4 = labs $25B, V5 = hyperscaler AI infra $200B. V_total = $447B.
# Internal flows:
#   V1→V5 (NVIDIA→hyperscalers, the BIG flow): $130B (most of NVIDIA DC).
#   V5→V4 (hyperscalers resell compute to labs): $20B (Azure to OpenAI etc.).
#   V5→V5 (internal cross-cloud): small.
#   V4→V5 (labs deposit revenue back via API resale through hyperscalers? small).

print("\n--- V-extended-mega: hyperscalers in V ---")

V_revenues_mega = np.array([194.0, 18.0, 9.7, 25.0, 200.0])
flow_VV_mega = np.zeros((5, 5))
flow_VV_mega[1, 0] = 14.0    # TSMC → NVIDIA (same)
flow_VV_mega[2, 1] = 5.0     # ASML → TSMC
flow_VV_mega[0, 4] = 130.0   # NVIDIA → hyperscalers (huge flow)
flow_VV_mega[0, 3] = 5.0     # NVIDIA → labs direct (smaller now)
flow_VV_mega[4, 3] = 20.0    # hyperscalers → labs (cloud resale)
flow_VV_mega[0, 0] = 5.0     # NVIDIA internal R&D + own use
flow_VV_mega[4, 4] = 10.0    # cross-cloud
A_VV_mega = flow_VV_mega / V_revenues_mega[np.newaxis, :]
rho_A_VV_mega = max(abs(np.linalg.eigvals(A_VV_mega)))
print(f"  ρ(A_VV) extended-mega = {rho_A_VV_mega:.4f}")
r_V_mega = 0.20  # blended (hyperscalers ROIC ~20%)
composite_mega = (1 + r_V_mega) * rho_A_VV_mega
print(f"  composite extended-mega = {composite_mega:.4f}")
print(f"  In K_composite^†? {composite_mega <= 0.85}")
print(f"  (Even with hyperscalers in V, V→V flow is dominated by V1→V5,")
print(f"   which is still chain-structured — V5→V1 reverse flow is ~0.)")

# ---------------------------------------------------------------------------
# 14. Save
# ---------------------------------------------------------------------------
data = {
    "calibration_date": "2026-04-30",
    "scope": "United States + global frontier-AI ecosystem, V-extended (paper-strict)",
    "definition_V": [
        "V1 = NVIDIA datacenter (compute design + AI silicon)",
        "V2 = TSMC AI-accelerator slice (foundry, leading-edge)",
        "V3 = ASML EUV+High-NA fraction tied to leading-edge AI",
        "V4 = Frontier labs (OpenAI + Anthropic + xAI)",
    ],
    "primitives": {
        "V_revenues_USD_billions": {
            "V1_NVIDIA_datacenter": V1_revenue,
            "V2_TSMC_AI_accelerator": V2_revenue,
            "V3_ASML_EUV_AI": V3_revenue,
            "V4_frontier_labs": V4_revenue,
            "V_total": V_total,
        },
        "flow_VV_USD_billions": flow_VV.tolist(),
        "A_VV_coefficients": A_VV.tolist(),
        "rho_A_VV": float(rho_A_VV),
        "r_V_block": r_V_block,
        "composite_(1+rV)·rho_A_VV": float(composite),
        "S_V_spectral_bound": float(S_V),
        "S_V_operator_norm_exact": float(S_V_exact),
        "rho_A_HH": rho_A_HH,
        "pi_H": pi_H,
        "pi_V": pi_V,
        "max_h_b_H": max_h,
        "chi_0_marxstrict": chi_0_marxstrict,
        "chi_0_paper_proxy": chi_0_paper_proxy,
        "epsilon": epsilon,
        "alignment_b_H_A_VH": align,
    },
    "K_composite_dagger_check": {
        "composite_clause_(<=0.85)": float(composite) <= 0.85,
        "max_share_clause_(<=0.85)": float(max_h) <= 0.85,
        "chi_floor_clause_(>=0.40_paper_proxy)": chi_0_paper_proxy >= 0.40,
        "all_three_satisfied": (
            float(composite) <= 0.85
            and float(max_h) <= 0.85
            and chi_0_paper_proxy >= 0.40
        ),
    },
    "G_refined_new": {
        "C1": C1,
        "C2": C2,
        "term1_(1-max)·chi_0": float(term1),
        "term2_C1·align·piH·max": float(term2),
        "term3_spectral_bound": float(term3),
        "term3_exact": float(term3_exact),
        "G_refined_new_spectral_bound": float(G_refined_new),
        "G_refined_new_operator_norm_exact": float(G_refined_new_exact),
        "sign": "positive" if G_refined_new > 0 else "negative",
    },
    "distance_to_Canal_B": {
        "d_spectral_margin_to_0.85": float(d_spectral),
        "d_basket_margin_to_0.85": float(d_basket),
        "d_orthogonality_1_minus_align": float(d_orthogonality),
        "near_Canal_B_any_margin_lt_0.20": bool(near_canal_B),
    },
    "forward_projection_2027": {
        "rho_A_VV_2027_assumption": float(rho_A_VV_2027),
        "composite_2027_assumption": float(composite_2027),
        "still_in_K_dagger_2027": float(composite_2027) <= 0.85,
    },
    "V_extended_mega_robustness": {
        "description": "Hyperscalers (Microsoft Azure AI, Google Cloud AI, AWS AI) added as V5",
        "V5_hyperscaler_AI_revenue_USD_billions": 200.0,
        "rho_A_VV_mega": float(rho_A_VV_mega),
        "composite_mega": float(composite_mega),
        "in_K_dagger_mega": float(composite_mega) <= 0.85,
        "note": "Even with hyperscalers in V, A_VV remains chain-structured (NVIDIA→hyperscalers→labs is acyclic). Reverse flow V5→V1 is ~0. Spectral radius dominated by max diagonal/sub-diagonal, not by cycle.",
    },
    "sources": {
        "NVIDIA_FY26": "https://nvidianews.nvidia.com/news/nvidia-announces-financial-results-for-fourth-quarter-and-fiscal-2026 (2026-02-25)",
        "TSMC_Q4_2025": "TSMC Q4 2025 earnings call (2026-01-15); HPC 58% of FY25, AI accelerator high-teens %",
        "ASML_FY2025": "https://www.asml.com/en/news/press-releases/2026/q4-2025-financial-results (2026-01-28)",
        "OpenAI_Anthropic_ARR": "saastr.com 2026-04-07; The Information 2026-03-05; OpenAI 2025 actual $13B / ARR $25B; Anthropic 2025 actual $5B / ARR $30B Apr 2026",
        "Hyperscaler_capex": "introl.com 2026-01-07; futurumgroup.com 2026-02-12; Big5 capex 2025=$443B, 2026 proj $602-690B, ~75% AI",
        "API_pricing": "intuitionlabs.ai 2025-12-03; tldl.io 2026-02-24; Apr 2026 prices",
        "BLS_consumer_expenditure": "https://www.bls.gov/news.release/pdf/cesan.pdf (CES 2024)",
        "EU_AI_Act_2026": "whitecase.com 2025-04-14; Aug 2026 high-risk obligations active",
        "paper_chi_appendix": "appendix-empirical-chi-en.tex (V-paper-strict trajectory 2015-2024)",
    },
}

with open(DATA_PATH, "w") as f:
    json.dump(data, f, indent=2)
print(f"\nSaved primitives to {DATA_PATH}")
