"""WM-1 follow-ups, all [E] (post hoc). Reuses Stage 3's rows, folds and bootstrap.

  1. Is dG_cross a temperature proxy? Spearman with T, for dG_cross and dE0_cross (MP, UMA), A2 rows.
  2. Which gas does the most-negative cross candidate exchange, at T (dG) vs at 0 K (dE0)? (MP)
  3. Temperature-matched AUROC: AUROC within each dwell-temperature value with both classes, averaged
     (weighted by n); point estimates only.
  4. dG_cross split by gas: min over gas-releasing vs gas-neutral/consuming cross candidates, AUROC on A2.
Writes results/wm1/stage3_explore_E.json.
Usage: uv run python research/wm1/stage3_explore.py
"""
import collections
import json
import os
import sys

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(__file__))
from common1 import EHULL_PRIMARY, RESULTS1, dump, fold_groups, folds_for, git_commit, parse
from stage3_tests import PH, load, make_rows, run

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "wm0"))
from stage1_analysis import balance  # noqa: E402
from stage2_baselines import safe_auc  # noqa: E402


def argmin_gas(fe, key):
    C = [(v[key], X) for X, v in fe["candidates"].items()
         if v["kind"] == "cross" and v["e_hull_mp"] <= EHULL_PRIMARY and v[key] is not None and v[f"dG_mp_pH2O{PH}"] is not None]
    if not C:
        return None
    _, X = min(C)
    g = balance(fe["precursors"], X)["gases"]
    rel = sorted(k for k, n in g.items() if n < -1e-9)
    con = sorted(k for k, n in g.items() if n > 1e-9)
    return ("releases " + "+".join(rel)) if rel else (("consumes " + "+".join(con)) if con else "no gas")


def main():
    L, FE, RE, mpt = load()
    a2 = make_rows(L, FE, RE, mpt, "merge", "A2", EHULL_PRIMARY)
    allr = make_rows(L, FE, RE, mpt, "merge", "A", EHULL_PRIMARY)
    groups, pre = fold_groups([r["precursors"] for r in allr])
    out = {"script": "research/wm1/stage3_explore.py", "git_commit": git_commit(), "tag": "[E] all results post hoc"}

    T = np.array([r["s"]["T_K"] for r in a2])
    sp = {}
    for k in ("dG_cross_mp", "dE0_cross_mp", "dG_cross_uma", "dE0_cross_uma", "tammann"):
        v = np.array([np.nan if r["s"][k] is None else r["s"][k] for r in a2])
        ok = ~np.isnan(v)
        sp[k] = round(float(spearmanr(T[ok], v[ok])[0]), 4)
    out["spearman_with_T_A2"] = {"n": len(a2), **sp}

    g = {}
    for key, name in ((f"dG_mp_pH2O{PH}", "at_T"), ("dE0_mp", "0K")):
        c = collections.Counter(argmin_gas(FE[r["id"]], key) for r in a2)
        g[name] = dict(c.most_common())
    out["argmin_cross_candidate_gas_MP"] = g

    # temperature-matched AUROC
    by_t = collections.defaultdict(list)
    for i, r in enumerate(a2):
        by_t[r["s"]["T_K"]].append(i)
    tm = {}
    for k, sg in (("tammann", 1), ("dG_cross_mp", -1), ("dE0_cross_mp", -1), ("dG_cross_uma", -1), ("dE0_cross_uma", -1)):
        num = den = 0.0
        nb = 0
        for t, idx in by_t.items():
            idx = [i for i in idx if a2[i]["s"][k] is not None]
            y = [a2[i]["yA"] for i in idx]
            if len(set(y)) < 2:
                continue
            a = safe_auc(y, [sg * a2[i]["s"][k] for i in idx])
            num += a * len(idx); den += len(idx); nb += 1
        tm[k] = {"auroc": round(num / den, 4), "n_reactions": int(den), "n_temperatures": nb}
    out["temperature_matched_auroc_A2"] = tm
    out["temperatures"] = {str(int(t)): len(v) for t, v in sorted(by_t.items())}

    # dG_cross split by gas exchange (MP)
    for r in a2:
        fe = FE[r["id"]]
        rel, oth = [], []
        for X, v in fe["candidates"].items():
            if v["kind"] != "cross" or v["e_hull_mp"] > EHULL_PRIMARY or v[f"dG_mp_pH2O{PH}"] is None:
                continue
            gs = balance(fe["precursors"], X)["gases"]
            (rel if any(n < -1e-9 for n in gs.values()) else oth).append(v[f"dG_mp_pH2O{PH}"])
        r["s"]["dG_cross_mp_gasrelease"] = min(rel, default=None)
        r["s"]["dG_cross_mp_nogasrelease"] = min(oth, default=None)
    import stage3_tests as s3
    s3.RULES["dG_cross_mp_gasrelease"] = ("dG_cross_mp_gasrelease", -1)
    s3.RULES["dG_cross_mp_nogasrelease"] = ("dG_cross_mp_nogasrelease", -1)
    res, _ = run(a2, groups, pre, ["tammann", "dG_cross_mp", "dG_cross_mp_gasrelease", "dG_cross_mp_nogasrelease"],
                 [("dG_cross_mp_nogasrelease", "tammann"), ("dG_cross_mp_nogasrelease", "dG_cross_mp")])
    res["n_defined"] = {k: sum(r["s"][k] is not None for r in a2) for k in ("dG_cross_mp_gasrelease", "dG_cross_mp_nogasrelease")}
    out["A2_dG_cross_by_gas_exchange"] = res
    dump(out, RESULTS1 / "stage3_explore_E.json")
    print(json.dumps({k: v for k, v in out.items() if k != "temperatures"}, indent=1, default=str)[:5000])


if __name__ == "__main__":
    main()
