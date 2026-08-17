"""
11-multih-records — T3: protocolo multi-h para recordes com |chidot| < 1e-4.

Coord T3: o detector usa formas fechadas validadas a ~1e-9 vs FD h=1e-6 —
3 ordens acima dos menores chidot em corners (1e-6). Para recordes com
|chidot| < 1e-4, exigir validacao multi-h (1e-3, 1e-4, 1e-5): se o sinal da
forma fechada nao reproduzir em todos os h, nao e violacao.

Aplica o protocolo a:
  1. o recorde refinado do round 4 (28: refined_record, chidot ~ 1.12e-6);
  2. o violador F07 (ja validado, referencia);
  3. os 20 finais da descida C2 (05-refine-c2) se serializados (aqui so o
     minimo por sigma quando reproduzidos).

Run: .venv/bin/python 11-multih-records.py
Output: 11-multih-records-results.json
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")

HS = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]


def multih(econ, eps, label):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None:
        return dict(label=label, resolved=False)
    cd = f2.closed_dots(sol, econ, eps)
    rows = []
    for h in HS:
        fd = f2.fd_dots(econ, eps, h=h, basket="linear")
        if fd is None:
            rows.append(dict(h=h, fd=None))
            continue
        rows.append(dict(
            h=h,
            chidot=fd["chidot"], Sdot_V=fd["Sdot_V"], Sdot_H=fd["Sdot_H"],
            relerr_chidot=f1.relerr(cd["chidot"], fd["chidot"]),
            sign_chidot_ok=bool(np.sign(cd["chidot"]) == np.sign(fd["chidot"])),
            sign_SV_ok=bool(np.sign(cd["Sdot_V"]) == np.sign(fd["Sdot_V"])),
        ))
    return dict(label=label, resolved=True, closed=cd, fd=rows,
                 chi0=sol["chi"], eps=eps)


def main():
    out = {}

    # 1. recorde do round 4 (28)
    r28 = json.loads(Path(
        "/Users/cgomes/Documents/Ideias/marx-automacao-exterminismo/outputs/"
        ".drafts/conjecture-G-attack/28-round4-F2b-sharpness-results.json"
    ).read_text())
    rec = r28.get("refined_record")
    if rec and "econ" in rec:
        rec_econ = {k: (np.array(v) if isinstance(v, list) else v)
                    for k, v in rec["econ"].items()}
        out["record_r4"] = multih(rec_econ, rec["eps"], "record-r4")
        out["record_r4_reported"] = dict(
            chidot=r28.get("refined_min_chidot"), chi0=rec.get("chi0"))
    else:
        out["record_r4"] = dict(label="record-r4", missing=True)

    # 2. violador F07
    viol = json.load(open(HERE / "06-negative-verification.json"))
    v_econ = {k: (np.array(v) if isinstance(v, list) else v)
              for k, v in viol["econ"].items()}
    out["violador_f07"] = multih(v_econ, viol["found"]["eps"], "violador-f07")

    (HERE / "11-multih-records-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    for k, v in out.items():
        if isinstance(v, dict) and v.get("resolved"):
            sig = [(r["h"], np.sign(r["chidot"])) for r in v["fd"]
                   if "chidot" in r]
            ok = all(r["sign_SV_ok"] for r in v["fd"] if "chidot" in r)
            print(f"{k}: chi0={v['chi0']:.4g} closed chidot={v['closed']['chidot']:.3e}")
            print(f"   sign chidot por h: {sig}")
            print(f"   sign SdotV ok em todos h: {ok}")
        else:
            print(f"{k}: {v}")


if __name__ == "__main__":
    main()
