"""WM-1 Stage 2: reaction free energies at each reaction's dwell temperature, in air. CPU. No scores.

Solids: Bartel et al. 2018 SISSO G^delta(T) via pymatgen GibbsComputedStructureEntry, from formation enthalpies per
atom (source "mp": MP-2020-corrected, MP structure; source "uma": UMA with MP2020 corrections, UMA-relaxed
structure; both from WM-0 data/features/derived_energies.json). Elements have dG_f = 0.
Gases: pymatgen's NIST-JANAF dG_f(T) table (CO2, H2O; linear interpolation between its 100 K grid points;
O2 and N2 are elements, dG_f = 0) plus kT ln p, air partial pressures (common1.P_GAS). Gas released into air
is at the same pressure. Reaction balance: WM-0's (research/wm0/stage1_analysis.balance), per atom of product X:
  dG(X, T) = G_f(X) - sum_i a_i G_f(P_i) - sum_g n_g mu_g(T, p_g)
Candidates: WM-0 Stage 0 candidate list (MP lowest polymorph per formula in the reaction chemsys, MP e_hull <= 0.1),
non-open element present, not a precursor, formable (balance defined). Kind: "cross" if its non-open elements meet
both precursors' (precursors share none), "single" if they lie within one precursor's.
Also the WM-0 0 K energy dE0 on the same candidate with the same source (stage1_analysis.rxn_energy).
p(H2O) primary 0.01 bar; [E] variants 0.001 and 0.03 bar are computed alongside (other pressures unchanged).

Writes data/features/wm1/free_energies.json (per reaction, per candidate) and
       results/wm1/stage2_free_energy.json (coverage, temperature range, sanity reactions).
Usage: uv run python research/wm1/stage2_free_energy.py
"""
import json
import os
import sys
import time
import warnings
from functools import lru_cache

import numpy as np
from pymatgen.core import Composition, Structure
from pymatgen.entries.computed_entries import GibbsComputedStructureEntry
import pymatgen.entries.computed_entries as pce

sys.path.insert(0, os.path.dirname(__file__))
from common1 import (FEAT1, FEAT_DIR, P_GAS, RESULTS1, STRUCT_DIR, cations, clean_reactions, dump, git_commit,
                     parse, reaction_chemsys)

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "wm0"))
from stage1_analysis import balance, rxn_energy  # noqa: E402

warnings.filterwarnings("ignore")
KB = 8.617333262e-5  # eV/K
SOURCES = ["mp", "uma"]
PH2O_VARIANTS = [0.01, 0.001, 0.03]
T_RANGE = (300.0, 2000.0)  # Bartel descriptor / pymatgen table range

S = json.load(open(STRUCT_DIR / "structures.json"))["structures"]
EF = json.load(open(FEAT_DIR / "derived_energies.json"))["Ef"]
UMA_REL = json.load(open(FEAT_DIR / "uma" / "relaxed_structures.json"))
G_GASES = pce.G_GASES


@lru_cache(maxsize=None)
def structure(f, src):
    if src == "mp":
        return Structure.from_dict(S[f]["structure"]) if f in S else None
    return Structure.from_dict(UMA_REL[f]) if UMA_REL.get(f) else None


@lru_cache(maxsize=None)
def gf_solid(f, src, T):
    """dG_f per atom of formula f at T (eV/atom), or None."""
    c = Composition(f)
    if c.is_element:
        return 0.0
    h = EF[src].get(f)
    st = structure(f, src)
    if h is None or st is None:
        return None
    try:
        e = GibbsComputedStructureEntry(st, formation_enthalpy_per_atom=h, temp=T)
        return float(e.energy) / st.composition.num_atoms
    except Exception:
        return None


@lru_cache(maxsize=None)
def gf_gas_std(g, T):
    """dG_f of gas g per formula unit at T, 1 bar (eV)."""
    if g in ("O2", "N2"):
        return 0.0
    key = Composition(g).get_integer_formula_and_factor()[0]
    d = G_GASES[key]
    ts = sorted(int(t) for t in d if int(t) >= 300)
    return float(np.interp(T, ts, [d[str(t)] for t in ts]))


def mu_gas(g, T, ph2o):
    p = ph2o if g == "H2O" else P_GAS[g]
    return gf_gas_std(g, T) + KB * T * np.log(p)


def dG(bal, X, src, T, ph2o, p_override=None):
    gx = gf_solid(X, src, T)
    if bal is None or gx is None:
        return None
    tot = gx
    for p, a in bal["precursors"].items():
        gp = gf_solid(p, src, T)
        if gp is None:
            return None
        tot -= a * gp * Composition(p).num_atoms
    for g, n in bal["gases"].items():
        mu = mu_gas(g, T, ph2o) if p_override is None else gf_gas_std(g, T) + KB * T * np.log(p_override.get(g, P_GAS.get(g)))
        tot -= n * mu
    return float(tot)


def sanity(precursors, X, temps, ph2o=0.01):
    bal = balance(precursors, X)
    out = {"reaction": f"{' + '.join(precursors)} -> {X} (+ gases)", "balance_per_atom_X": bal}
    for src in SOURCES:
        out[f"dE0_{src}"] = None if bal is None else rxn_energy(bal, X, EF[src])
        out[f"dG_air_{src}"] = {int(T): (None if bal is None else (round(v, 4) if (v := dG(bal, X, src, T, ph2o)) is not None else None))
                                for T in temps}
        out[f"dG_1bar_{src}"] = {int(T): (None if bal is None else (round(v, 4) if (v := dG(bal, X, src, T, ph2o, {"O2": 1, "CO2": 1, "H2O": 1, "N2": 1})) is not None else None))
                                 for T in temps}
    return out


def main():
    t0 = time.time()
    R = clean_reactions()
    eh_all = reaction_chemsys()
    out = {}
    temps = []
    n_out_of_range = 0
    for r in R:
        T = r["action"]["T_C"] + 273.15
        temps.append(T)
        if not (T_RANGE[0] <= T <= T_RANGE[1]):
            n_out_of_range += 1
        pre = [parse(p["formula"]).reduced_formula for p in r["state"]["precursors"]]
        cats = [cations(p) for p in pre]
        shared = bool(cats[0] & cats[1])
        cands = {}
        for X, eh in eh_all[r["id"]].items():
            cx = cations(X)
            if not cx or X in pre:
                continue
            bal = balance(pre, X)
            if bal is None:
                continue
            if not shared and cx & cats[0] and cx & cats[1]:
                kind = "cross"
            elif any(cx <= c for c in cats):
                kind = "single"
            else:
                kind = "cross"  # shared-cation reactions: both precursors' elements needed
            rec = {"e_hull_mp": eh, "kind": kind}
            for src in SOURCES:
                rec[f"dE0_{src}"] = rxn_energy(bal, X, EF[src])
                for ph in PH2O_VARIANTS:
                    rec[f"dG_{src}_pH2O{ph}"] = dG(bal, X, src, T, ph)
            cands[X] = rec
        out[r["id"]] = {"T_K": T, "precursors": pre, "shared_cation": shared, "candidates": cands,
                        "precursor_gf_missing": {src: [p for p in pre if gf_solid(p, src, T) is None] for src in SOURCES}}
    FEAT1.mkdir(parents=True, exist_ok=True)
    p = FEAT1 / "free_energies.json"
    if p.exists():
        raise FileExistsError(p)
    json.dump(out, open(p, "w"))

    import importlib.metadata as md
    summ = {"script": "research/wm1/stage2_free_energy.py", "git_commit": git_commit(),
            "pymatgen": md.version("pymatgen"), "gibbs_model": "SISSO (Bartel et al. 2018, doi 10.1038/s41467-018-06682-4)",
            "gas_table": "pymatgen G_GASES (NIST-JANAF dG_f), linear interpolation; O2, N2 dG_f = 0",
            "p_gas_bar": P_GAS, "pH2O_primary": 0.01, "pH2O_E_variants": PH2O_VARIANTS[1:],
            "n_reactions": len(R), "T_K_min": min(temps), "T_K_max": max(temps), "n_outside_300_2000K": n_out_of_range,
            "atmospheres": sorted({r["action"]["atmosphere"] for r in R})}
    cov = {}
    for src in SOURCES:
        k = f"dG_{src}_pH2O0.01"
        nx = [v for d in out.values() for v in d["candidates"].values()]
        cov[src] = {"n_candidate_rows": len(nx), "n_dG_defined": sum(v[k] is not None for v in nx),
                    "n_dE0_defined": sum(v[f"dE0_{src}"] is not None for v in nx),
                    "reactions_with_precursor_missing": sum(bool(d["precursor_gf_missing"][src]) for d in out.values()),
                    "missing_precursors": sorted({p for d in out.values() for p in d["precursor_gf_missing"][src]})}
        for kind in ("cross", "single"):
            cov[src][f"reactions_with_defined_{kind}_dG"] = sum(
                any(v["kind"] == kind and v[k] is not None for v in d["candidates"].values()) for d in out.values() if not d["shared_cation"])
    summ["coverage"] = cov
    temps_s = [300, 500, 700, 900, 1000, 1100, 1200, 1300, 1500]
    sanity_set = [(["BaCO3", "TiO2"], "BaTiO3"), (["CaCO3"], "CaO"), (["BaCO3"], "BaO"), (["SrCO3"], "SrO"),
                  (["Li2CO3"], "Li2O"), (["Ag2O"], "Ag"), (["Al(HO)3"], "Al2O3"), (["Fe3O4"], "Fe2O3"),
                  (["CaCO3", "TiO2"], "CaTiO3"), (["SrCO3", "TiO2"], "SrTiO3"), (["Li2CO3", "Fe2O3"], "LiFeO2")]
    summ["sanity"] = []
    for pre, X in sanity_set:
        if all(f in S for f in pre + [X]):
            summ["sanity"].append(sanity(pre, X, temps_s))
        else:
            summ["sanity"].append({"reaction": f"{' + '.join(pre)} -> {X}", "skipped": "no MP structure for " +
                                   ", ".join(f for f in pre + [X] if f not in S)})
    summ["wall_s"] = round(time.time() - t0, 1)
    dump(summ, RESULTS1 / "stage2_free_energy.json")
    print(json.dumps(summ, indent=1, default=str)[:6000])


if __name__ == "__main__":
    main()
