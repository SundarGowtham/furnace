"""WM-1 power: approximate smallest AUROC difference detectable on A2 (128 positives / 646), before any WM-1 score.

Method (rough, stated in docs/WM1_PREREG.md):
  1. Empirical paired SE of an AUROC difference under the WM-0 design (precursor-group folds, precursor-cluster
     bootstrap, pooled duplicated rows), from WM-0 Task A predictions already published
     (results/wm0/stage2_predictions.jsonl; Task A labels, n = 655, 390 positives). Two pairs:
       rule_dE_mp - tammann      (an energy rule vs a temperature rule: weakly correlated scores)
       rule_dE_uma - rule_dE_mp  (two energy rules: strongly correlated scores, like dG(T) vs 0 K)
  2. Scale to A2's class counts by the Hanley-McNeil SE ratio at AUROC 0.70 (reactions, not rows).
  3. MDE (two-sided alpha 0.05, power 0.80) = (1.96 + 0.84) * SE; also the CI half-width 1.96 * SE.
No WM-1 label is joined to any score here. Writes results/wm1/power_mde.json.
Usage: uv run python research/wm1/power.py
"""
import collections
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common1 import RESULTS, RESULTS1, dump, git_commit

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "wm0"))
from stage2_baselines import B, SEED, boot_weights, build, folds, metric  # noqa: E402


def hm_se(auc, n1, n0):
    q1 = auc / (2 - auc); q2 = 2 * auc ** 2 / (1 + auc)
    return np.sqrt((auc * (1 - auc) + (n1 - 1) * (q1 - auc ** 2) + (n0 - 1) * (q2 - auc ** 2)) / (n1 * n0))


def main():
    rows, _, _ = build()
    F, pre = folds(rows)
    idx = {r["id"]: i for i, r in enumerate(rows)}
    P = collections.defaultdict(list)
    for l in open(RESULTS / "stage2_predictions.jsonl"):
        d = json.loads(l)
        if d["task"] == "A":
            P[d["method"]].append((d["fold"], idx[d["id"]], d["pred"]))
    rng = np.random.default_rng(SEED + 7)
    W = [boot_weights(F, pre, rng) for _ in range(B)]
    n1 = sum(r["yA"] for r in rows); n0 = len(rows) - n1
    a2_n1, a2_n0 = 128, 646 - 128
    scale = hm_se(0.70, a2_n1, a2_n0) / hm_se(0.70, n1, n0)
    out = {"script": "research/wm1/power.py", "git_commit": git_commit(),
           "wm0_taskA": {"n1": n1, "n0": n0}, "a2": {"n1": a2_n1, "n0": a2_n0},
           "hm_scale_A2_over_wm0A_at_auc0.70": round(float(scale), 3), "pairs": {}}
    for a, b in (("rule_dE_mp", "tammann"), ("rule_dE_uma", "rule_dE_mp")):
        d = np.array([metric("A", P[a], rows, w) - metric("A", P[b], rows, w) for w in W])
        se = float(np.nanstd(d))
        se2 = se * scale
        out["pairs"][f"{a} - {b}"] = {"wm0_taskA_paired_boot_se": round(se, 4), "A2_scaled_se": round(se2, 4),
                                      "A2_ci_halfwidth": round(1.96 * se2, 3), "A2_mde_80pct_power": round(2.80 * se2, 3)}
    single = np.array([metric("A", P["tammann"], rows, w) for w in W])
    out["wm0_taskA_tammann_boot_se"] = round(float(np.nanstd(single)), 4)
    out["A2_single_auroc_ci_halfwidth"] = round(1.96 * float(np.nanstd(single)) * scale, 3)
    dump(out, RESULTS1 / "power_mde.json")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
