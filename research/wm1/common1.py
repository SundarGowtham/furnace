"""Shared constants and helpers for WM-1 (spec misc/WM1_PROMPTS.md, prereg docs/WM1_PREREG.md).

Reuses WM-0 paths and helpers (research/wm0/common.py). Writes only under results/wm1 and data/features/wm1.
"""
import ast
import json
import os
import sys
from functools import lru_cache

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "wm0"))
from common import (FEAT_DIR, OPEN, REPO, RESULTS, STRUCT_DIR, dump, git_commit, is_clean,  # noqa: F401
                    load_transitions, melting_points, parse)

RESULTS1 = REPO / "results/wm1"
FEAT1 = FEAT_DIR / "wm1"

# ---- frozen in docs/WM1_PREREG.md
L1_TOL = 0.02            # merge tolerance, L1 distance between fractional compositions (WM-0 value)
EHULL_PRIMARY = 0.1      # eV/atom (MP): parent filter for merging and candidate cutoff
EHULL_ALT = 0.05         # secondary robustness cutoff (parents and candidates)
P_GAS = {"O2": 0.21, "CO2": 4e-4, "H2O": 0.01, "N2": 0.78}   # bar, air
SEED = 20261209          # WM-0 fold seed
K = 5
B = 2000


def cations(f):
    """Non-open elements of a formula (WM-0's OPEN = O, C, H, N)."""
    return frozenset(e.symbol for e in parse(f).elements) - OPEN


@lru_cache(maxsize=1)
def reaction_chemsys():
    """id -> {formula: MP e_hull} for every MP formula (lowest polymorph) in the reaction's chemical system
    with MP e_hull <= 0.1 (Stage 0 of WM-0; data/structures/reactions.json)."""
    X = json.load(open(STRUCT_DIR / "reactions.json"))
    out = {}
    for k, v in X.items():
        d = v["candidate_e_hull_mp"]
        out[k] = d if isinstance(d, dict) else ast.literal_eval(d)
    return out


def frac(f):
    c = parse(f).fractional_composition
    return {e.symbol: a for e, a in c.items()}


def identity(f, mp_set, rule, tol=L1_TOL):
    """Phase identity of a reduced formula under a label rule.
    rule 'distinct': f itself.  rule 'merge': f if f is in mp_set (MP formulas with e_hull <= cutoff), else the
    nearest same-element mp_set formula with L1 <= tol, else f. Returns (identity, l1 or None)."""
    if rule == "distinct" or f in mp_set:
        return f, (0.0 if f in mp_set else None)
    x = frac(f)
    best = None
    for g in mp_set:
        y = frac(g)
        if set(y) != set(x):
            continue
        d = sum(abs(x[e] - y[e]) for e in x)
        if best is None or d < best[1]:
            best = (g, d)
    if best and best[1] <= tol + 1e-12:
        return best[0], best[1]
    return f, None


def label_reaction(r, rule, cut=EHULL_PRIMARY, tol=L1_TOL):
    """Labels for one clean reaction. Returns dict with new phases, A, A1, A2 (None if precursors share a cation)."""
    eh = reaction_chemsys()[r["id"]]
    mp_set = {f for f, e in eh.items() if e <= cut + 1e-12}
    pre_raw = [parse(p["formula"]).reduced_formula for p in r["state"]["precursors"]]
    pre = [identity(p, mp_set, rule, tol)[0] for p in pre_raw]
    cats = [cations(p) for p in pre_raw]
    shared = bool(cats[0] & cats[1])
    wf = {}
    mapped = {}
    for p in r["next_state"]["phases"]:
        w = p["weight_fraction"] or 0.0
        f = parse(p["formula"]).reduced_formula
        g, _ = identity(f, mp_set, rule, tol)
        if g != f:
            mapped[f] = g
        wf[g] = wf.get(g, 0.0) + w
    new = {g: w for g, w in wf.items() if w > 0 and g not in pre}
    kinds = {}
    for g in new:
        c = cations(g)
        if not c:
            kinds[g] = "open_only"
        elif shared:
            kinds[g] = "single" if any(c <= x for x in cats) else "cross"
        elif c & cats[0] and c & cats[1]:
            kinds[g] = "cross"
        elif c <= cats[0] or c <= cats[1]:
            kinds[g] = "single"
        else:
            kinds[g] = "other"
    a1 = int(any(k == "single" for k in kinds.values()))
    a2 = None if shared else int(any(k == "cross" for k in kinds.values()))
    return {"id": r["id"], "precursors": pre_raw, "precursor_identity": pre, "shared_cation": shared,
            "new": new, "kinds": kinds, "mapped": mapped, "A": int(bool(new)), "A1": a1, "A2": a2}


def clean_reactions():
    return [r for r in load_transitions() if is_clean(r)]


# ---- WM-0 folds and bootstrap, reproduced on the 46 precursors of the 655 clean reactions
def fold_groups(all_rows_precursors):
    pre = sorted({p for ps in all_rows_precursors for p in ps})
    rng = np.random.default_rng(SEED)
    perm = list(rng.permutation(pre))
    return [sorted(perm[i::K]) for i in range(K)], pre


def folds_for(rows, groups):
    """rows: list of dicts with 'precursors'. Same rule as WM-0 stage2_baselines.folds."""
    out = []
    for k, g in enumerate(groups):
        gs = set(g)
        te = [i for i, r in enumerate(rows) if gs & set(r["precursors"])]
        tr = [i for i, r in enumerate(rows) if not gs & set(r["precursors"])]
        anchor = {i: sorted(gs & set(rows[i]["precursors"]))[0] for i in te}
        out.append({"k": k, "held_out": g, "train": tr, "test": te, "anchor": anchor})
    return out
