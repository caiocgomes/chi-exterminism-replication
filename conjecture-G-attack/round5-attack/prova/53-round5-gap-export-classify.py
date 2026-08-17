# Round 5, atk-prova — classificacao GAP no export do atk-busca
# (busca/50-round5-gap-export-atk-busca.json): 277 entries n=2 in-band
# (eps in [0.10, 0.20]), todas com margem < 0 ^ D2 > 0 (criterio do memo 49).
# Reusa o classificador do script 52 (solve_canonical + forma unilateral
# exata do memo 49 sec. 6). Testa: (1) sensibilidade (ratio > 1 em todas?),
# (2) distribuicao de ratio (piso, p05, mediana), (3) reprodutibilidade da
# margem vs meta.margin do atk-busca, (4) perfil de delta, (5) quantas
# violacoes habitariam GAP(0.5) / GAP(0.8).

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BUSCA = HERE.parent / "busca"

spec = importlib.util.spec_from_file_location("c52", HERE / "52-round5-battery-gap-classify.py")
c52 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c52)


def main():
    data = json.load(open(BUSCA / "50-round5-gap-export-atk-busca.json"))
    out = []
    n_none = 0
    for name, rec in data.items():
        econ = {k: (np.array(v) if isinstance(v, list) else v)
                for k, v in rec["econ"].items()}
        eps = rec["eps"]
        r = c52.classify(econ, eps)
        if r is None or r.get("solve") != "ok":
            n_none += 1
            r = {"solve": None}
        r.update(name=name, eps=eps, meta_margin=rec["meta"]["margin"],
                 meta_D2=rec["meta"]["D2"], battery_idx=rec["meta"]["battery_idx"])
        out.append(r)
    (HERE / "53-round5-gap-export-class.jsonl").write_text(
        "\n".join(json.dumps(o) for o in out))

    ok = [r for r in out if r.get("solve") == "ok"]
    print(f"total {len(data)} | ok {len(ok)} | None {n_none}")
    # reprodutibilidade da margem
    rel = [abs(r["margin"] - r["meta_margin"]) / max(abs(r["meta_margin"]), 1e-300)
           for r in ok]
    print(f"margin vs meta: max relerr {max(rel):.2e} | med {float(np.median(rel)):.2e}")
    # sensibilidade + distribuicao
    ratios = sorted(r["ratio"] for r in ok)
    print(f"ratio: min {ratios[0]:.4f} p05 {float(np.quantile(ratios, .05)):.3f} "
          f"med {float(np.median(ratios)):.3f} max {ratios[-1]:.1f}")
    print(f"ratio > 1: {sum(1 for x in ratios if x > 1)}/{len(ok)}")
    print(f"|ratio| <= 0.5 (habitaria GAP(0.5)): {sum(1 for r in ok if abs(r['ratio']) <= 0.5)}")
    print(f"|ratio| <= 0.8: {sum(1 for r in ok if abs(r['ratio']) <= 0.8)}")
    # perfil de delta
    dels = [r["delta"] for r in ok]
    print(f"delta: min {min(dels):.2e} med {float(np.median(dels)):.2e} "
          f"max {max(dels):.2e} | n(delta<1e-2): {sum(1 for d in dels if d < 1e-2)}")
    # margens (confirmar que sao todas < 0 no re-solve)
    mg = sorted(r["margin"] for r in ok)
    print(f"margin (re-solve): min {mg[0]:.3f} max {mg[-1]:.3f} "
          f"| n(margin>=0): {sum(1 for r in ok if r['margin'] >= 0)}")
    # piores casos perto de 1 (fronteira do classificador)
    near = [r for r in ok if r["ratio"] < 1.5]
    print(f"ratio < 1.5: {len(near)}")
    for r in sorted(near, key=lambda x: x["ratio"])[:6]:
        print(f"  {r['name']}: ratio {r['ratio']:.4f} margin {r['margin']:.5f} "
              f"delta {r['delta']:.1e} eps {r['eps']:.4f}")


if __name__ == "__main__":
    main()
