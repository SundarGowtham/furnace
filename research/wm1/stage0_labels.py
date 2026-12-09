"""WM-1 Stage 0/1: phase-identity rules and the A1/A2 labels. Labels and counts only; no score is computed.

Rules: merge (primary; MP parent e_hull <= 0.1, L1 <= 0.02), distinct (every refined formula its own phase),
merge at the alternative cutoff e_hull <= 0.05, and the WM-0 labeling (results/wm0/stage0_inventory.json
near_parent_E, for the count of labels that change). Also an L1-band report (0.02 < L1 <= 0.05) for information.
Writes results/wm1/stage0_labels.json (summary) and results/wm1/labels.jsonl (per reaction, per rule).
Usage: uv run python research/wm1/stage0_labels.py
"""
import collections
import json
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from common1 import (EHULL_ALT, EHULL_PRIMARY, L1_TOL, RESULTS, RESULTS1, clean_reactions, dump, frac, git_commit,
                     label_reaction, parse, reaction_chemsys)

CONFIGS = {"merge": ("merge", EHULL_PRIMARY), "distinct": ("distinct", EHULL_PRIMARY), "merge_e005": ("merge", EHULL_ALT)}


def wm0_labels(R):
    inv = json.load(open(RESULTS / "stage0_inventory.json"))["phases"]
    ident = {f: (f if d["integer"] else ((d.get("near_parent_E") or {}).get("parent") or f)) for f, d in inv.items()}
    out = {}
    for r in R:
        pre = [parse(p["formula"]).reduced_formula for p in r["state"]["precursors"]]
        wf = collections.defaultdict(float)
        for p in r["next_state"]["phases"]:
            wf[ident[parse(p["formula"]).reduced_formula]] += p["weight_fraction"] or 0.0
        out[r["id"]] = int(any(w > 0 and f not in pre for f, w in wf.items()))
    return out


def summarize(L):
    n = len(L)
    a2 = [l for l in L if l["A2"] is not None]
    return {"n": n, "A_pos": sum(l["A"] for l in L), "A1_pos": sum(l["A1"] for l in L),
            "A1_base_rate": round(sum(l["A1"] for l in L) / n, 4),
            "A2_n": len(a2), "A2_pos": sum(l["A2"] for l in a2), "A2_base_rate": round(sum(l["A2"] for l in a2) / len(a2), 4),
            "A1_and_A2": sum(1 for l in a2 if l["A1"] and l["A2"]),
            "new_kinds": dict(collections.Counter(k for l in L for k in l["kinds"].values())),
            "n_reactions_with_a_mapped_product": sum(1 for l in L if l["mapped"])}


def main():
    R = clean_reactions()
    labs = {c: [label_reaction(r, rule, cut) for r in R] for c, (rule, cut) in CONFIGS.items()}
    out = {"script": "research/wm1/stage0_labels.py", "git_commit": git_commit(), "n_clean": len(R),
           "rules": {"merge": f"MP parent e_hull <= {EHULL_PRIMARY}, same elements, L1 <= {L1_TOL}",
                     "distinct": "every refined formula is its own phase",
                     "merge_e005": f"as merge with e_hull <= {EHULL_ALT}"},
           "note": "labels and counts only; computed before docs/WM1_PREREG.md was committed; no WM-1 score seen"}
    out["summary"] = {c: summarize(L) for c, L in labs.items()}
    shared = [l for l in labs["merge"] if l["shared_cation"]]
    out["shared_cation_reactions"] = [{"id": l["id"], "precursors": l["precursors"]} for l in shared]
    # changes vs WM-0's Task A label, and between rules
    w0 = wm0_labels(R)
    m = {l["id"]: l for l in labs["merge"]}
    out["A_changes_merge_vs_wm0"] = {"n_changed": sum(m[i]["A"] != w0[i] for i in w0),
                                    "wm0_pos_now_neg": sum(w0[i] == 1 and m[i]["A"] == 0 for i in w0),
                                    "wm0_neg_now_pos": sum(w0[i] == 0 and m[i]["A"] == 1 for i in w0),
                                    "wm0_A_pos": sum(w0.values())}
    for c in ("distinct", "merge_e005"):
        o = {l["id"]: l for l in labs[c]}
        out[f"label_changes_merge_vs_{c}"] = {t: sum(m[i][t] != o[i][t] for i in m) for t in ("A", "A1", "A2")}
    # mapped formulas under merge (product -> parent, L1) and the L1 band above the tolerance
    mp_all = reaction_chemsys()
    mapped, band = {}, {}
    for r in R:
        eh = mp_all[r["id"]]
        mps = {f for f, e in eh.items() if e <= EHULL_PRIMARY}
        for p in r["next_state"]["phases"]:
            f = parse(p["formula"]).reduced_formula
            if f in mps:
                continue
            x = frac(f)
            best = min(((g, sum(abs(x[e] - frac(g)[e]) for e in x)) for g in mps if set(frac(g)) == set(x)),
                       key=lambda t: t[1], default=None)
            if best is None:
                continue
            if best[1] <= L1_TOL:
                mapped[f] = (best[0], round(best[1], 4))
            elif best[1] <= 0.05:
                band[f] = (best[0], round(best[1], 4))
    out["merge_mapped_formulas"] = {"n": len(mapped), "map": dict(sorted(mapped.items()))}
    out["unmerged_L1_0.02_to_0.05"] = {"n": len(band), "map": dict(sorted(band.items())),
                                       "note": "for information: off-stoichiometric products just outside the frozen tolerance"}
    dump(out, RESULTS1 / "stage0_labels.json")
    p = RESULTS1 / "labels.jsonl"
    if p.exists():
        raise FileExistsError(p)
    with open(p, "w") as fh:
        for i in range(len(R)):
            fh.write(json.dumps({c: {k: labs[c][i][k] for k in ("id", "precursors", "shared_cation", "A", "A1", "A2", "new", "kinds", "mapped")}
                                 for c in CONFIGS}) + "\n")
    print(json.dumps({k: out[k] for k in ("summary", "A_changes_merge_vs_wm0", "label_changes_merge_vs_distinct",
                                          "label_changes_merge_vs_merge_e005")}, indent=1))
    print("mapped", out["merge_mapped_formulas"]["n"], "band", out["unmerged_L1_0.02_to_0.05"]["n"])


if __name__ == "__main__":
    main()
