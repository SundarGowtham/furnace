"""WM-0 Stage 1 analysis (CPU): formation energies, MP sanity check, UMA vs MACE, reaction energies, Gate W0.

Reads  data/structures/{structures,reactions}.json, data/features/{uma,mace}/{features,relaxed_structures}.json
Writes data/features/derived_energies.json     per phase, per source: E_f (corrected and raw)
       data/features/reaction_energies.json    per reaction: dE to each observed product and each candidate
       results/wm0/stage1_summary.json         every number in the Gate W0 report
Energy sources: "mp" (MIRA cache / MP API, MP-corrected), "uma", "mace". MLIP formation energies use
elemental references relaxed with the same potential; MP2020 compatibility corrections are applied to
MLIP energies (primary) and raw MLIP formation energies are reported alongside.

Reaction energy toward product X (per atom of X), from the reaction's own precursors:
  nonopen(X) must be covered exactly by a nonnegative combination of precursors whose nonopen elements
  are a subset of nonopen(X) (else undefined: X cannot form from these precursors without leftovers);
  the open elements O, C, H, N are balanced with O2, CO2, H2O, N2 (gas consumed or released).
  dE = E_f(X) - sum_i a_i E_f(P_i) - sum_g n_g E_f(g), all as totals per formula unit, per atom of X.
Usage: uv run python research/wm0/stage1_analysis.py
"""
import collections
import json
import os
import sys

import numpy as np
from pymatgen.core import Composition, Structure
from pymatgen.entries.compatibility import MaterialsProject2020Compatibility
from pymatgen.entries.computed_entries import ComputedStructureEntry
from scipy.optimize import nnls

sys.path.insert(0, os.path.dirname(__file__))
from common import FEAT_DIR, OPEN, RESULTS, STRUCT_DIR, dump, git_commit, is_clean, load_transitions

POTS = ["uma", "mace"]
SOURCES = ["mp"] + POTS
U_EL = {"Co", "Cr", "Fe", "Mn", "Mo", "Ni", "V", "W"}
MP_OUTLIER = 0.2
PAIR_OUTLIER = 0.1


def mlip_entry(struct, e_total):
    els = {e.symbol for e in struct.composition.elements}
    plus_u = bool(els & {"O", "F"}) and bool(els & U_EL)
    hub = {e: v for e, v in COMPAT.u_settings["O" if "O" in els else "F"].items() if e in els} if plus_u else {}
    return ComputedStructureEntry(struct, e_total, parameters={
        "run_type": "GGA+U" if plus_u else "GGA", "is_hubbard": plus_u, "hubbards": hub, "potcar_spec": []})


COMPAT = MaterialsProject2020Compatibility(check_potcar=False)


PARTIAL = "--partial" in sys.argv  # debug on an unfinished run: read progress.jsonl, write to --out only
OUT = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else None


def mlip_energies(pot, S):
    if PARTIAL:
        P = [json.loads(l) for l in open(FEAT_DIR / pot / "progress.jsonl")]
        feats = {r["formula"]: r for r in P}
        rel = {r["formula"]: r.get("relaxed_structure") for r in P}
    else:
        feats = json.load(open(FEAT_DIR / pot / "features.json"))
        rel = json.load(open(FEAT_DIR / pot / "relaxed_structures.json"))
    out = {}
    for f, r in feats.items():
        if not r.get("ok"):
            continue
        st = Structure.from_dict(rel[f])
        e = mlip_entry(st, r["e_total"])
        try:
            p = COMPAT.process_entry(e, clean=True, on_error="ignore")
        except Exception:
            p = None
        out[f] = {"raw_per_atom": r["e_total"] / len(st), "corr_per_atom": (p.energy_per_atom if p is not None else None),
                  "converged": r["converged"], "natoms": len(st)}
    return out


def formation(E, refs, key):
    """E: formula -> {raw_per_atom, corr_per_atom}; refs: element -> formula. Returns formula -> E_f per atom."""
    mu = {}
    for el, rf in refs.items():
        if rf in E:
            mu[el] = E[rf]["raw_per_atom"]  # elemental refs carry no MP2020 correction
    out = {}
    for f, v in E.items():
        if v[key] is None:
            continue
        c = Composition(f)
        if not all(e.symbol in mu for e in c.elements):
            continue
        out[f] = v[key] - sum(c.get_atomic_fraction(e) * mu[e.symbol] for e in c.elements)
    return out


def balance(precursors, X):
    """Coefficients (per atom of X) of precursors and gases forming X, or None."""
    x = Composition(X).fractional_composition
    sx = {e.symbol for e in x.elements} - OPEN
    if not sx:
        return None
    P = []
    for p in dict.fromkeys(precursors):
        c = Composition(p)
        sp = {e.symbol for e in c.elements} - OPEN
        if sp and sp <= sx:
            P.append((p, c))
    if not P or set().union(*[{e.symbol for e in c.elements} - OPEN for _, c in P]) != sx:
        return None
    els = sorted(sx)
    A = np.array([[c[e] for _, c in P] for e in els], float)
    b = np.array([x[e] for e in els], float)
    a, res = nnls(A, b)
    if res > 1e-6:
        return None
    r = {e: x[e] - sum(ai * c[e] for ai, (_, c) in zip(a, P)) for e in OPEN}
    g = {"CO2": r["C"], "H2O": r["H"] / 2, "N2": r["N"] / 2}
    g["O2"] = (r["O"] - 2 * g["CO2"] - g["H2O"]) / 2
    return {"precursors": {p: float(ai) for ai, (p, _) in zip(a, P) if ai > 1e-12},
            "gases": {k: float(v) for k, v in g.items() if abs(v) > 1e-12}}


def rxn_energy(bal, X, Ef):
    """Ef: formula -> formation energy per atom. Gases enter as consumed (positive) or released (negative)."""
    if bal is None or X not in Ef:
        return None
    tot = Ef[X]  # X normalized to one atom
    for p, a in bal["precursors"].items():
        if p not in Ef:
            return None
        tot -= a * Ef[p] * Composition(p).num_atoms
    for g, n in bal["gases"].items():
        if g not in Ef:
            return None
        tot -= n * Ef[g] * Composition(g).num_atoms
    return float(tot)


def mae(a, b):
    k = sorted(set(a) & set(b))
    d = np.array([a[f] - b[f] for f in k])
    return k, d


def main():
    S = json.load(open(STRUCT_DIR / "structures.json"))
    refs, structs = S["elem_refs"], S["structures"]
    RX = json.load(open(STRUCT_DIR / "reactions.json"))
    inv = json.load(open(RESULTS / "stage0_inventory.json"))["phases"]
    R = {r["id"]: r for r in load_transitions()}

    Ef = {"mp": {f: v["mp_form_energy_per_atom"] for f, v in structs.items()}}
    Ef_raw = {}
    conv = {}
    for pot in POTS:
        E = mlip_energies(pot, structs)
        Ef[pot] = formation(E, refs, "corr_per_atom")
        Ef_raw[pot] = formation(E, refs, "raw_per_atom")
        conv[pot] = {f: v["converged"] for f, v in E.items()}
    from pathlib import Path
    od = Path(OUT) if PARTIAL else FEAT_DIR
    rd = Path(OUT) if PARTIAL else RESULTS
    od.mkdir(parents=True, exist_ok=True)
    json.dump({"Ef": Ef, "Ef_raw": Ef_raw, "converged": conv}, open(od / "derived_energies.json", "w"))

    inv_int = {f for f, d in inv.items() if d.get("has_structure")}
    summ = {"script": "research/wm0/stage1_analysis.py", "git_commit": git_commit(),
            "n_structures": len(structs), "n_inventory_phases_with_structure": len(inv_int)}

    # ---- sanity: MLIP vs MP
    def stats(a, b, subset, thr):
        k, d = mae({f: a[f] for f in a if f in subset}, {f: b[f] for f in b if f in subset})
        out = {"n": len(k), "mae": round(float(np.abs(d).mean()), 4) if k else None,
               "median_abs": round(float(np.median(np.abs(d))), 4) if k else None,
               "mean_signed": round(float(d.mean()), 4) if k else None,
               f"n_off_gt_{thr}": int((np.abs(d) > thr).sum())}
        off = sorted([(f, round(float(x), 3)) for f, x in zip(k, d) if abs(x) > thr], key=lambda t: -abs(t[1]))
        return out, off
    summ["vs_mp"] = {}
    for pot in POTS:
        blk = {}
        for name, subset in (("inventory", inv_int), ("all_structures", set(structs))):
            s, off = stats(Ef[pot], Ef["mp"], subset, MP_OUTLIER)
            s_raw, _ = stats(Ef_raw[pot], Ef["mp"], subset, MP_OUTLIER)
            s["outliers"] = off if name == "inventory" else off[:40]
            s["raw_uncorrected"] = s_raw
            nconv = sum(conv[pot].get(f, False) for f in subset if f in conv[pot])
            s["n_relaxed_ok"] = sum(f in conv[pot] for f in subset); s["n_converged"] = nconv
            blk[name] = s
        summ["vs_mp"][pot] = blk
    summ["uma_vs_mace"] = {}
    for name, subset in (("inventory", inv_int), ("all_structures", set(structs))):
        s, off = stats(Ef["uma"], Ef["mace"], subset, PAIR_OUTLIER)
        s["disagree_gt_0.1"] = off if name == "inventory" else off[:40]
        summ["uma_vs_mace"][name] = s
    summ["uma_vs_mace"]["tag"] = "[E] descriptive"

    # ---- reaction energies
    out = {}
    sign_rows, argmin_rows = [], []
    for rid, v in RX.items():
        pre = v["precursors"]
        new = sorted(set(v["observed"]) - set(pre))
        rec = {"clean": v["clean"], "chemsys": v["chemsys"], "precursors": pre, "new_observed": new,
               "observed": {}, "candidates": {}}
        for X in new:
            bal = balance(pre, X)
            rec["observed"][X] = {s: rxn_energy(bal, X, Ef[s]) for s in SOURCES}
            rec["observed"][X]["balanced"] = bal is not None
            e = rec["observed"][X]
            if all(e[s] is not None for s in SOURCES):
                sign_rows.append((rid, X, v["clean"], [np.sign(round(e[s], 6)) for s in SOURCES]))
        for X in v["candidates"]:
            if X in pre:
                continue
            bal = balance(pre, X)
            if bal is None:
                continue
            rec["candidates"][X] = {s: rxn_energy(bal, X, Ef[s]) for s in SOURCES}
        common = {X: e for X, e in rec["candidates"].items() if all(e[s] is not None for s in SOURCES)}
        rec["most_negative"] = {s: (min(common, key=lambda X: common[X][s]) if common else None) for s in SOURCES}
        rec["most_negative_dE"] = {s: (common[rec["most_negative"][s]][s] if common else None) for s in SOURCES}
        rec["n_candidates_common"] = len(common)
        if common:
            argmin_rows.append((rid, v["clean"], [rec["most_negative"][s] for s in SOURCES]))
        out[rid] = rec
    json.dump(out, open(od / "reaction_energies.json", "w"))

    def agree_block(rows, clean_only):
        rs = [r for r in rows if (r[2] if len(r) == 4 else r[1]) or not clean_only]
        return rs
    blk = {}
    for name, co in (("all", False), ("clean", True)):
        sr = [r for r in sign_rows if r[2] or not co]
        sg = [r[3] for r in sr]
        ar = [r for r in argmin_rows if r[1] or not co]
        am = [r[2] for r in ar]
        blk[name] = {
            "sign": {"n_pairs": len(sg), "n_reactions": len({r[0] for r in sr}),
                     "all_three_agree": sum(len(set(x)) == 1 for x in sg),
                     "mp_uma": sum(x[0] == x[1] for x in sg), "mp_mace": sum(x[0] == x[2] for x in sg),
                     "uma_mace": sum(x[1] == x[2] for x in sg),
                     "frac_negative": {s: round(float(np.mean([x[i] < 0 for x in sg])), 4) if sg else None for i, s in enumerate(SOURCES)}},
            "most_negative_product": {"n_reactions": len(am), "all_three_agree": sum(len(set(x)) == 1 for x in am),
                                      "mp_uma": sum(x[0] == x[1] for x in am), "mp_mace": sum(x[0] == x[2] for x in am),
                                      "uma_mace": sum(x[1] == x[2] for x in am)},
        }
        for k in ("sign", "most_negative_product"):
            n = blk[name][k]["n_pairs" if k == "sign" else "n_reactions"]
            blk[name][k]["frac_all_three_agree"] = round(blk[name][k]["all_three_agree"] / n, 4) if n else None
    n_new = sum(len(v["new_observed"]) for v in out.values())
    n_bal = sum(e["balanced"] for v in out.values() for e in v["observed"].values())
    blk["observed_new_product_pairs"] = {"n": n_new, "balanced_from_precursors": n_bal,
                                         "with_all_three_energies": len(sign_rows)}
    blk["observed_in_candidates"] = sum(X in v["candidates"] for v in out.values() for X in v["new_observed"])
    blk["candidates_per_reaction_common"] = {
        "median": float(np.median([v["n_candidates_common"] for v in out.values()])),
        "n_reactions_with_any": sum(v["n_candidates_common"] > 0 for v in out.values())}
    summ["reactions"] = blk

    # ---- Gate W0: clean records with full features from both potentials
    feats_ok = {pot: set(Ef[pot]) for pot in POTS}
    full = []
    for rid, v in out.items():
        if not v["clean"]:
            continue
        need = set(v["precursors"]) | set(v["new_observed"])
        if all(f in feats_ok[p] for f in need for p in POTS) and all(f in Ef["mp"] for f in need):
            full.append(rid)
    pre_ok = [rid for rid, v in out.items() if v["clean"] and all(f in feats_ok[p] for f in v["precursors"] for p in POTS)]
    summ["gate"] = {"n_clean": sum(v["clean"] for v in out.values()),
                    "clean_full_features_both": len(full),
                    "clean_precursors_featured_both": len(pre_ok),
                    "definition": "full = every precursor and every new observed product (reduced formula) has an MP, UMA and MACE formation energy"}
    dump(summ, rd / ("stage1_summary_partial_%d.json" % os.getpid() if PARTIAL else "stage1_summary.json"))
    print(json.dumps(summ, indent=1, default=str)[:12000])


if __name__ == "__main__":
    main()
