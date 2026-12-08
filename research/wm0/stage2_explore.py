"""WM-0 Stage 2 follow-ups, all [E] (post hoc, not pre-registered). Reuses the prereg's rows, folds and bootstrap.

Reads results/wm0/stage2_predictions.jsonl; writes results/wm0/stage2_explore_E.json.
  1. Task A: temperature alone as a score (is the energy rule a temperature proxy?).
  2. Task A: rules and models within decomposition-only vs cross-reaction positives.
  3. Task B: embedding models vs majority (paired), and top-1 on the reachable subset.
Usage: uv run python research/wm0/stage2_explore.py
"""
import collections
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import RESULTS, dump, git_commit, load_transitions, parse
from stage2_baselines import B, SEED, boot_weights, build, folds, metric, safe_auc


def ci(a):
    return [round(float(np.nanpercentile(a, 2.5)), 4), round(float(np.nanpercentile(a, 97.5)), 4)]


def main():
    rows, Ef, emb = build()
    F, pre = folds(rows)
    idx = {r["id"]: i for i, r in enumerate(rows)}
    P = collections.defaultdict(list)
    for l in open(RESULTS / "stage2_predictions.jsonl"):
        d = json.loads(l)
        P[(d["task"], d["method"])].append((d["fold"], idx[d["id"]], d["pred"]))
    rng = np.random.default_rng(SEED + 7)
    W = [boot_weights(F, pre, rng) for _ in range(B)]
    out = {"script": "research/wm0/stage2_explore.py", "git_commit": git_commit(), "tag": "[E] all results post hoc"}

    # 1. temperature alone
    PT = [(k, i, rows[i]["T_K"]) for k, i, _ in P[("A", "majority")]]
    out["A_T_only"] = {"point": round(metric("A", PT, rows), 4), "ci95": ci([metric("A", PT, rows, w) for w in W])}
    for m in ("rule_dE_mace", "rule_dE_uma", "rule_dE_mp", "lr_E+T+emb_uma"):
        d = [metric("A", P[("A", m)], rows, w) - metric("A", PT, rows, w) for w in W]
        out[f"A_{m}_minus_T_only"] = {"point": round(metric("A", P[("A", m)], rows) - metric("A", PT, rows), 4), "ci95": ci(d)}
    # T vs min dE correlation
    T = np.array([r["T_K"] for r in rows]); mE = np.array([r["minE"]["mace"] for r in rows])
    ok = ~np.isnan(mE)
    out["A_spearman_T_minE_mace"] = round(float(__import__("scipy.stats").stats.spearmanr(T[ok], mE[ok])[0]), 4)

    # 2. decomposition-only positives: every new phase's non-open cations come from one precursor
    OPEN = {"O", "C", "H", "N"}
    kind = {}
    R = {r["id"]: r for r in load_transitions()}
    for i, r in enumerate(rows):
        if not r["yA"]:
            kind[i] = "none"; continue
        cats = [set(e.symbol for e in parse(p).elements) - OPEN for p in r["precursors"]]
        rec = R[r["id"]]
        pre_f = set(r["precursors"])
        newf = [parse(p["formula"]) for p in rec["next_state"]["phases"]
                if (p["weight_fraction"] or 0) > 0 and parse(p["formula"]).reduced_formula not in pre_f]
        cross = any(len([c for c in cats if c & (set(e.symbol for e in n.elements) - OPEN)]) > 1 for n in newf)
        kind[i] = "cross" if cross else "single"
    cnt = collections.Counter(kind.values())
    out["A_positive_kinds"] = dict(cnt)
    for sub in ("single", "cross"):
        keep = lambda i: kind[i] in (sub, "none")
        blk = {}
        for m in ("rule_dE_mace", "rule_dE_uma", "rule_dE_mp", "tammann", "lr_E+T+emb_uma", "lr_E+T+emb_mace"):
            Q = [t for t in P[("A", m)] if keep(t[1])]
            blk[m] = {"point": round(metric("A", Q, rows), 4), "ci95": ci([metric("A", Q, rows, w) for w in W]),
                      "n_rows": len(Q)}
        out[f"A_positives_{sub}_vs_negatives"] = blk

    # 3. Task B vs majority, and reachable subset
    blk = {}
    for m in ("lr_E+T+emb_uma", "lr_E+T+emb_mace", "gbt_E+T+emb_uma", "gbt_E+T+emb_mace", "gbt_E+T_mp"):
        a, b = P[("B", m)], P[("B", "majority")]
        d = [metric("B", a, rows, w) - metric("B", b, rows, w) for w in W]
        blk[f"{m} - majority"] = {"point": round(metric("B", a, rows) - metric("B", b, rows), 4), "ci95": ci(d)}
    out["B_vs_majority"] = blk
    reach = {i for i, r in enumerate(rows) if r["yA"] and r["top"] in r["cands"]}
    blk = {}
    for (t, m), L in P.items():
        if t != "B":
            continue
        Q = [x for x in L if x[1] in reach]
        blk[m] = {"point": round(metric("B", Q, rows), 4), "ci95": ci([metric("B", Q, rows, w) for w in W]), "n_rows": len(Q)}
    out["B_reachable_subset"] = {"n_reactions": len(reach), "scores": blk}
    tops = collections.Counter(rows[i]["top"] for i in range(len(rows)) if rows[i]["yA"])
    out["B_most_common_tops"] = tops.most_common(15)
    dump(out, RESULTS / "stage2_explore_E.json")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
