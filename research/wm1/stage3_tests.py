"""WM-1 Stage 3: tests on held-out precursors. Design fixed in docs/WM1_PREREG.md. CPU.

Reads results/wm1/labels.jsonl, data/features/wm1/free_energies.json, data/features/reaction_energies.json (WM-0
all-candidate 0 K rule), the PG ledger (melting points). Same precursor-group folds (seed 20261209, checked against
results/wm0/stage2_scores.json) and precursor-cluster bootstrap (2,000, WM-0's seed) as WM-0.
Rule score = -(most negative energy) over the reaction's candidates of the stated kind; a missing score takes the
training-fold median of that score (rows of the same task). Tammann = T / mean precursor melting point (K).
Writes results/wm1/stage3_scores.json, results/wm1/stage3_predictions.jsonl.
Usage: uv run python research/wm1/stage3_tests.py
"""
import json
import os
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common1 import (EHULL_ALT, EHULL_PRIMARY, FEAT1, FEAT_DIR, RESULTS, RESULTS1, B, SEED, dump, fold_groups,
                     folds_for, git_commit, melting_points, parse)

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "wm0"))
from stage2_baselines import GB_GRID, boot_weights, evaluate, inner_groups, model, safe_auc  # noqa: E402

warnings.filterwarnings("ignore")
PH = 0.01


def load():
    L = [json.loads(l) for l in open(RESULTS1 / "labels.jsonl")]
    FE = json.load(open(FEAT1 / "free_energies.json"))
    RE = json.load(open(FEAT_DIR / "reaction_energies.json"))
    mpt = {parse(k).reduced_formula: v for k, v in melting_points().items()}
    return L, FE, RE, mpt


def reaction_scores(fe, re, mpt, cut, ph=PH):
    """Per-reaction energies (eV/atom of product; None if undefined) for one candidate cutoff and p(H2O)."""
    C = {X: v for X, v in fe["candidates"].items() if v["e_hull_mp"] <= cut + 1e-12}
    out = {"T_K": fe["T_K"]}
    mps = [mpt.get(p) for p in fe["precursors"]]
    out["tammann"] = fe["T_K"] / (np.mean(mps) + 273.15) if all(m is not None for m in mps) else None
    for kind in ("cross", "single"):
        for src in ("mp", "uma"):
            kg = f"dG_{src}_pH2O{ph}"
            same = [v for v in C.values() if v["kind"] == kind and v[kg] is not None]
            out[f"dG_{kind}_{src}"] = min((v[kg] for v in same), default=None)
            # 0 K energy over the same candidates (those with a defined dG for this source)
            d0 = [v[f"dE0_{src}"] for v in same if v[f"dE0_{src}"] is not None]
            out[f"dE0_{kind}_{src}"] = min(d0, default=None)
    out["wm0_dE_all_mp"] = re["most_negative_dE"]["mp"]
    return out


RULES = {  # method -> (score key, sign): score = sign * value; higher = more likely to react
    "tammann": ("tammann", 1),
    "dG_cross_mp": ("dG_cross_mp", -1), "dE0_cross_mp": ("dE0_cross_mp", -1),
    "dG_cross_uma": ("dG_cross_uma", -1), "dE0_cross_uma": ("dE0_cross_uma", -1),
    "wm0_dE_all_mp": ("wm0_dE_all_mp", -1),
    "dG_single_mp": ("dG_single_mp", -1), "dE0_single_mp": ("dE0_single_mp", -1),
    "dG_single_uma": ("dG_single_uma", -1), "dE0_single_uma": ("dE0_single_uma", -1),
}


def rule_preds(rows, F, method):
    key, sg = RULES[method]
    P = []
    for fo in F:
        tr = [rows[i]["s"][key] for i in fo["train"] if rows[i]["s"][key] is not None]
        med = float(np.median(tr)) if tr else 0.0
        for i in fo["test"]:
            v = rows[i]["s"][key]
            P.append((fo["k"], i, sg * (v if v is not None else med)))
    return P


def gbt_preds(rows, F):
    """Secondary: GBT on [dG_cross_mp, dG_single_mp, T, tammann]; grid by 3-fold inner group CV (AUROC)."""
    def X(idx):
        return np.array([[np.nan if rows[i]["s"][k] is None else rows[i]["s"][k]
                          for k in ("dG_cross_mp", "dG_single_mp", "T_K", "tammann")] for i in idx], float)
    P, hps = [], []
    for fo in F:
        best, bs = GB_GRID[0], -1
        for hp in GB_GRID:
            sc = []
            for itr, ite in inner_groups(rows, fo["train"]):
                y = [rows[i]["yA"] for i in itr]
                if len(set(y)) < 2 or not ite:
                    continue
                m = model("gbt", hp).fit(X(itr), y)
                sc.append(safe_auc([rows[i]["yA"] for i in ite], m.predict_proba(X(ite))[:, 1]))
            s = np.nanmean(sc) if sc else -1
            if s > bs:
                best, bs = hp, s
        m = model("gbt", best).fit(X(fo["train"]), [rows[i]["yA"] for i in fo["train"]])
        P += [(fo["k"], i, float(p)) for i, p in zip(fo["test"], m.predict_proba(X(fo["test"]))[:, 1])]
        hps.append(best)
    return P, hps


def make_rows(L, FE, RE, mpt, rule, task, cut, ph=PH, keep=None):
    rows = []
    for l in L:
        lab = l[rule]
        y = lab[task]
        if y is None:
            continue
        if keep is not None and not keep(lab["id"]):
            continue
        rows.append({"id": lab["id"], "precursors": sorted(set(lab["precursors"])), "yA": int(y),
                     "s": reaction_scores(FE[lab["id"]], RE[lab["id"]], mpt, cut, ph),
                     "carbonate": any("C" in {e.symbol for e in parse(p).elements} for p in lab["precursors"])})
    return rows


def run(rows, groups, pre, methods, pairs, gbt=False):
    F = folds_for(rows, groups)
    preds = {m: rule_preds(rows, F, m) for m in methods}
    hps = None
    if gbt:
        preds["gbt_dG+T+tammann_mp"], hps = gbt_preds(rows, F)
    res, diffs = evaluate("A", preds, rows, F, pre, pairs)
    n1 = sum(r["yA"] for r in rows)
    return {"n_reactions": len(rows), "n_pos": n1, "base_rate": round(n1 / len(rows), 4), "scores": res,
            "diffs": diffs, "gbt_hyperparams": hps}, preds


def verdict(d):
    return "holds" if d["ci95"][0] > 0 else "fails"


P1 = ("dG_cross_mp", "dE0_cross_mp")
P2 = ("dG_cross_mp", "tammann")
A2_METHODS = ["tammann", "dG_cross_mp", "dE0_cross_mp", "dG_cross_uma", "dE0_cross_uma", "wm0_dE_all_mp", "dG_single_mp"]
A2_PAIRS = [P1, P2, ("dG_cross_uma", "dE0_cross_uma"), ("dG_cross_uma", "tammann"), ("dE0_cross_mp", "tammann"),
            ("wm0_dE_all_mp", "tammann"), ("dG_cross_mp", "wm0_dE_all_mp"), ("gbt_dG+T+tammann_mp", "tammann")]
A1_METHODS = ["dG_single_mp", "dE0_single_mp", "dG_single_uma", "dE0_single_uma", "tammann"]


def p3(res):
    s = res["scores"]["dG_single_mp"]
    return {"point": s["point"], "ci95": s["ci95"], "verdict": "holds" if s["ci95"][0] > 0.5 else "fails"}


def main():
    t0 = time.time()
    L, FE, RE, mpt = load()
    all_rows = make_rows(L, FE, RE, mpt, "merge", "A", EHULL_PRIMARY)
    groups, pre = fold_groups([r["precursors"] for r in all_rows])
    w0 = json.load(open(RESULTS / "stage2_scores.json"))["folds"]
    w0g = [sorted(f["held_out"]) if isinstance(f, dict) else sorted(f) for f in w0]
    assert w0g == groups, "fold groups differ from WM-0"
    out = {"script": "research/wm1/stage3_tests.py", "git_commit": git_commit(), "prereg": "docs/WM1_PREREG.md",
           "seed": SEED, "B": B, "pH2O": PH, "n_precursors": len(pre)}
    allpred = []

    def keep_preds(tag, task, rows, preds):
        for m, P in preds.items():
            for k, i, v in P:
                allpred.append({"block": tag, "task": task, "method": m, "fold": k, "id": rows[i]["id"], "y": rows[i]["yA"], "score": v})

    # ---- primary: merge labels, candidates e_hull <= 0.1
    a2 = make_rows(L, FE, RE, mpt, "merge", "A2", EHULL_PRIMARY)
    r2, p2 = run(a2, groups, pre, A2_METHODS, A2_PAIRS, gbt=True)
    keep_preds("primary", "A2", a2, p2)
    undef = [r for r in a2 if r["s"]["dG_cross_mp"] is None]
    r2["dG_cross_mp_undefined"] = {"n": len(undef), "n_A2_positive": sum(r["yA"] for r in undef),
                                   "ids": [r["id"] for r in undef]}
    r2["n_missing_scores"] = {k: sum(r["s"][v] is None for r in a2) for k, (v, _) in RULES.items()}
    a1 = make_rows(L, FE, RE, mpt, "merge", "A1", EHULL_PRIMARY)
    r1, p1 = run(a1, groups, pre, A1_METHODS, [("dG_single_mp", "dE0_single_mp"), ("dG_single_mp", "tammann")])
    keep_preds("primary", "A1", a1, p1)
    r1["n_missing_scores"] = {k: sum(r["s"][v] is None for r in a1) for k, (v, _) in RULES.items()}
    out["A2"] = r2
    out["A1"] = r1
    out["predictions"] = {
        "P-W1-1": {**r2["diffs"]["dG_cross_mp - dE0_cross_mp"], "verdict": verdict(r2["diffs"]["dG_cross_mp - dE0_cross_mp"])},
        "P-W1-2": {**r2["diffs"]["dG_cross_mp - tammann"], "verdict": verdict(r2["diffs"]["dG_cross_mp - tammann"])},
        "P-W1-3": p3(r1)}

    # ---- secondary [C]: rows where dG_cross_mp is defined (no imputation of the tested rule)
    ok = {r["id"] for r in a2 if r["s"]["dG_cross_mp"] is not None}
    a2d = make_rows(L, FE, RE, mpt, "merge", "A2", EHULL_PRIMARY, keep=lambda i: i in ok)
    rd, pd_ = run(a2d, groups, pre, ["tammann", "dG_cross_mp", "dE0_cross_mp"], [P1, P2])
    keep_preds("defined_subset", "A2", a2d, pd_)
    rd["n_missing_scores"] = {k: sum(r["s"][RULES[k][0]] is None for r in a2d) for k in ("tammann", "dG_cross_mp", "dE0_cross_mp")}
    out["secondary_A2_defined_subset"] = {**rd, "P-W1-1": verdict(rd["diffs"]["dG_cross_mp - dE0_cross_mp"]),
                                          "P-W1-2": verdict(rd["diffs"]["dG_cross_mp - tammann"])}

    # ---- secondary [C]: distinct label rule (P-W1-1..3 verdicts)
    a2x = make_rows(L, FE, RE, mpt, "distinct", "A2", EHULL_PRIMARY)
    rx2, px2 = run(a2x, groups, pre, ["tammann", "dG_cross_mp", "dE0_cross_mp"], [P1, P2])
    a1x = make_rows(L, FE, RE, mpt, "distinct", "A1", EHULL_PRIMARY)
    rx1, px1 = run(a1x, groups, pre, ["dG_single_mp", "tammann"], [])
    keep_preds("distinct", "A2", a2x, px2); keep_preds("distinct", "A1", a1x, px1)
    out["secondary_distinct_rule"] = {"A2": rx2, "A1": rx1,
                                      "A2_labels_identical_to_merge": [r["yA"] for r in a2x] == [r["yA"] for r in a2],
                                      "P-W1-1": verdict(rx2["diffs"]["dG_cross_mp - dE0_cross_mp"]),
                                      "P-W1-2": verdict(rx2["diffs"]["dG_cross_mp - tammann"]), "P-W1-3": p3(rx1)["verdict"]}

    # ---- secondary [C]: candidate and parent cutoff e_hull <= 0.05
    a2e = make_rows(L, FE, RE, mpt, "merge_e005", "A2", EHULL_ALT)
    re2, pe2 = run(a2e, groups, pre, ["tammann", "dG_cross_mp", "dE0_cross_mp"], [P1, P2])
    keep_preds("ehull_0.05", "A2", a2e, pe2)
    re2["n_dG_cross_mp_undefined"] = sum(r["s"]["dG_cross_mp"] is None for r in a2e)
    out["secondary_ehull_0.05"] = {**re2, "P-W1-2": verdict(re2["diffs"]["dG_cross_mp - tammann"])}

    # ---- secondary: per-chemistry (any carbonate precursor vs none), A2
    chem = {}
    for name, f in (("carbonate", True), ("no_carbonate", False)):
        sub = make_rows(L, FE, RE, mpt, "merge", "A2", EHULL_PRIMARY, keep=lambda i, f=f: any(
            r["id"] == i and r["carbonate"] == f for r in a2))
        rc, _ = run(sub, groups, pre, ["tammann", "dG_cross_mp", "dE0_cross_mp"], [P1, P2])
        chem[name] = rc
    out["secondary_by_chemistry"] = chem

    # ---- [E] p(H2O) variants (not pre-registered beyond naming them)
    ex = {}
    for ph in (0.001, 0.03):
        a2h = make_rows(L, FE, RE, mpt, "merge", "A2", EHULL_PRIMARY, ph=ph)
        rh, _ = run(a2h, groups, pre, ["tammann", "dG_cross_mp", "dE0_cross_mp"], [P1, P2])
        a1h = make_rows(L, FE, RE, mpt, "merge", "A1", EHULL_PRIMARY, ph=ph)
        rh1, _ = run(a1h, groups, pre, ["dG_single_mp"], [])
        ex[f"pH2O_{ph}"] = {"A2_diffs": rh["diffs"], "A2_dG_cross_mp": rh["scores"]["dG_cross_mp"],
                            "A1_dG_single_mp": rh1["scores"]["dG_single_mp"]}
    out["E_pH2O_variants"] = {"tag": "[E]", **ex}
    out["wall_s"] = round(time.time() - t0, 1)
    dump(out, RESULTS1 / "stage3_scores.json")
    p = RESULTS1 / "stage3_predictions.jsonl"
    if p.exists():
        raise FileExistsError(p)
    with open(p, "w") as fh:
        for d in allpred:
            fh.write(json.dumps(d) + "\n")
    print(json.dumps({k: out[k] for k in ("predictions",)}, indent=1))
    for blk in ("A2", "A1"):
        print(blk, {m: (v["point"], v["ci95"]) for m, v in out[blk]["scores"].items()})
        print(blk, {m: (v["point"], v["ci95"]) for m, v in out[blk]["diffs"].items()})


if __name__ == "__main__":
    main()
