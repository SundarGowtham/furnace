"""WM-0 Stage 0: phase inventory, MIRA cache reuse check, one MP structure per phase.

CPU only. Reads ../MIRA in place (transitions.jsonl, pd_shards, mp_formula_set.pkl, data/raw/summary.json).
Writes:
  data/structures/structures.json      every phase needed downstream (strict formula match only)
  data/structures/reactions.json       per reaction: chemsys, candidate products, observed products
  results/wm0/stage0_inventory.json    counts, coverage, reuse report
Phase identity = pymatgen reduced formula after stripping ICSD tags. For each formula the
lowest-energy (MP-corrected, per atom) entry is taken from its home shard (the smallest cached
chemical system containing it). Non-integer refined compositions get no strict match ("no
structure"); a nearest-stoichiometric-parent mapping is reported separately and tagged [E].

Usage: uv run python research/wm0/stage0_inventory.py
"""
import collections
import json
import os
import pickle
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(__file__))
from common import (E_HULL_CANDIDATE, GASES, MIRA, MIRA_COMMIT, OPEN, RESULTS, STRUCT_DIR, chemsys_of, dump,
                    git_commit, home_shard, is_clean, is_integer_comp, load_shard, load_transitions, parse)

NEAR_TOL = 0.02  # [E] max L1 distance in atomic fractions for a near-stoichiometric parent


def entry_record(pd, e, key):
    st = e.structure
    return {
        "formula": e.composition.reduced_formula,
        "mp_id": str(e.data.get("material_id") or e.entry_id),
        "entry_id": str(e.entry_id),
        "run_type": e.parameters.get("run_type"),
        "mp_energy_per_atom": e.energy_per_atom,
        "mp_uncorrected_energy_per_atom": e.uncorrected_energy_per_atom,
        "mp_correction_per_atom": e.correction_per_atom,
        "mp_form_energy_per_atom": pd.get_form_energy_per_atom(e),
        "mp_e_hull": pd.get_e_above_hull(e),
        "nsites": len(st),
        "elements": sorted(el.symbol for el in e.composition.elements),
        "source": f"MIRA cache pd_shards/{key}.pkl",
        "structure": st.as_dict(),
    }


def lowest_by_formula(pd, elements=None):
    best = {}
    for e in pd.all_entries:
        els = {el.symbol for el in e.composition.elements}
        if elements is not None and not els <= elements:
            continue
        f = e.composition.reduced_formula
        if f not in best or e.energy_per_atom < best[f].energy_per_atom:
            best[f] = e
    return best


def work_reaction_shard(args):
    """For one shard: candidate products for every reaction chemsys mapped to it."""
    key, systems = args
    pd = load_shard(key)
    out = {}
    for cs in systems:
        els = set(cs.split("-"))
        best = lowest_by_formula(pd, els)
        cands = []
        for f, e in best.items():
            fe = {el.symbol for el in e.composition.elements}
            if fe <= OPEN:
                continue
            eh = pd.get_e_above_hull(e)
            if eh <= E_HULL_CANDIDATE:
                cands.append((f, round(eh, 4)))
        out[cs] = sorted(cands)
    return key, out


def work_home_shard(args):
    key, formulas = args
    pd = load_shard(key)
    best = lowest_by_formula(pd)
    out = {}
    for f in formulas:
        out[f] = entry_record(pd, best[f], key) if f in best else None
    # near-stoichiometric candidates (formulas in this shard) for [E] mapping
    return key, out, {f: {el.symbol: amt for el, amt in e.composition.fractional_composition.items()} for f, e in best.items()}


def main():
    t0 = time.time()
    RESULTS.mkdir(parents=True, exist_ok=True)
    STRUCT_DIR.mkdir(parents=True, exist_ok=True)
    R = load_transitions()
    clean_ids = {r["id"] for r in R if is_clean(r)}

    # ---- 1. inventory
    inv = {}
    for r in R:
        for role, items in (("precursor", r["state"]["precursors"]), ("product", r["next_state"]["phases"])):
            for p in items:
                raw = p["formula"]
                c = parse(raw)
                f = c.reduced_formula
                d = inv.setdefault(f, {"formula": f, "raw_formulas": set(), "roles": set(), "n_records": 0,
                                       "n_clean_records": 0, "integer": is_integer_comp(c), "_ids": set()})
                d["raw_formulas"].add(raw); d["roles"].add(role)
                if r["id"] not in d["_ids"]:
                    d["_ids"].add(r["id"]); d["n_records"] += 1; d["n_clean_records"] += r["id"] in clean_ids
    for d in inv.values():
        d["raw_formulas"] = sorted(d["raw_formulas"]); d["roles"] = sorted(d["roles"]); del d["_ids"]
    n_pre = sum("precursor" in d["roles"] for d in inv.values())
    print(f"phases: {len(inv)} reduced formulas ({n_pre} precursors), raw strings "
          f"{len({x for d in inv.values() for x in d['raw_formulas']})}", flush=True)

    # ---- 2. reaction chemical systems -> candidate products
    rxn = {}
    for r in R:
        els = set()
        for p in r["state"]["precursors"]:
            els |= {e.symbol for e in parse(p["formula"]).elements}
        rxn[r["id"]] = {"chemsys": chemsys_of(els), "clean": r["id"] in clean_ids,
                        "precursors": [parse(p["formula"]).reduced_formula for p in r["state"]["precursors"]],
                        "observed": [parse(p["formula"]).reduced_formula for p in r["next_state"]["phases"]]}
    systems = sorted({v["chemsys"] for v in rxn.values()})
    by_shard = collections.defaultdict(list)
    no_shard_sys = []
    for cs in systems:
        k = home_shard(cs.split("-"))
        (by_shard[k].append(cs) if k else no_shard_sys.append(cs))
    print(f"reaction chemsys: {len(systems)}; shards to load {len(by_shard)}; uncovered {len(no_shard_sys)}", flush=True)
    cand = {}
    with Pool(24) as pool:
        for i, (k, out) in enumerate(pool.imap_unordered(work_reaction_shard, sorted(by_shard.items()))):
            cand.update(out)
            if i % 100 == 0:
                print(f"  rxn shards {i}/{len(by_shard)}  {time.time()-t0:.0f}s", flush=True)
    api_pd_recs = {}
    if no_shard_sys:
        api_cand, api_pd_recs = fetch_chemsys(no_shard_sys)
        cand.update(api_cand)
    for v in rxn.values():
        v["candidates"] = [f for f, _ in cand.get(v["chemsys"], [])]
        v["candidate_e_hull_mp"] = dict(cand.get(v["chemsys"], []))
        v["chemsys_source"] = "mp_api" if v["chemsys"] in no_shard_sys else "MIRA cache"

    # ---- 3. every formula needed: inventory (integer only) + candidates + elemental refs + gases
    need = {f for f, d in inv.items() if d["integer"]}
    need |= {f for v in rxn.values() for f in v["candidates"]}
    elements = {e for f in need for e in parse(f).elements}
    elem_refs = {e.symbol: Composition_ref(e.symbol) for e in elements}
    need |= set(elem_refs.values()) | set(GASES)
    by_home = collections.defaultdict(list)
    no_home = []
    for f in sorted(need):
        k = home_shard({e.symbol for e in parse(f).elements})
        (by_home[k].append(f) if k else no_home.append(f))
    print(f"formulas needed: {len(need)}; home shards {len(by_home)}; no home shard {len(no_home)}", flush=True)
    recs, shard_formulas = {}, {}
    with Pool(24) as pool:
        for i, (k, out, fr) in enumerate(pool.imap_unordered(work_home_shard, sorted(by_home.items()))):
            recs.update(out); shard_formulas[k] = fr
            if i % 100 == 0:
                print(f"  home shards {i}/{len(by_home)}  {time.time()-t0:.0f}s", flush=True)
    missing = sorted([f for f, v in recs.items() if v is None] + no_home)
    print(f"strict matches in cache: {sum(v is not None for v in recs.values())}; missing: {len(missing)} {missing[:30]}", flush=True)

    # ---- 4. MP API for the missing ones only (first from the uncovered-chemsys PDs already fetched)
    api = {f: api_pd_recs[f] for f in missing if f in api_pd_recs}
    api.update(fetch_missing([f for f in missing if f not in api]))
    for f, v in api.items():
        recs[f] = v

    # ---- 5. [E] near-stoichiometric parent for non-integer refined compositions
    near = {}
    for f, d in inv.items():
        if d["integer"]:
            continue
        c = parse(f)
        k = home_shard({e.symbol for e in c.elements})
        fr = shard_formulas.get(k)
        if fr is None and k:
            _, _, fr = work_home_shard((k, []))
            shard_formulas[k] = fr
        best = None
        if fr:
            x = {el.symbol: a for el, a in c.fractional_composition.items()}
            for g, y in fr.items():
                if set(y) != set(x):
                    continue
                dist = sum(abs(x[e] - y[e]) for e in x)
                if best is None or dist < best[1]:
                    best = (g, dist)
        near[f] = {"parent": best[0] if best and best[1] <= NEAR_TOL else None,
                   "nearest": best[0] if best else None, "l1": round(best[1], 4) if best else None}

    # ---- assemble
    for f, d in inv.items():
        d["has_structure"] = recs.get(f) is not None if d["integer"] else False
        d["source"] = (recs[f]["source"] if d["has_structure"] else "no structure")
        if not d["integer"]:
            d["near_parent_E"] = near[f]
    for f in elem_refs.values():
        if recs.get(f):
            recs[f]["is_elemental_ref"] = True
    for g in GASES:
        if recs.get(g):
            recs[g]["is_gas_ref"] = True
    structures = {f: v for f, v in recs.items() if v is not None}
    pickle_free = {"elem_refs": elem_refs, "gases": GASES, "structures": structures}
    json.dump(pickle_free, open(STRUCT_DIR / "structures.json", "w"))
    json.dump(rxn, open(STRUCT_DIR / "reactions.json", "w"))

    # ---- coverage
    def cov(pred):
        ph = [f for f, d in inv.items() if pred(d)]
        ok = [f for f in ph if inv[f]["has_structure"]]
        return {"n": len(ph), "with_structure": len(ok), "frac": round(len(ok) / len(ph), 4) if ph else None}
    clean_phases = {f for r in R if r["id"] in clean_ids for f in
                    [parse(p["formula"]).reduced_formula for p in r["state"]["precursors"] + r["next_state"]["phases"]]}
    occ_clean = [parse(p["formula"]).reduced_formula for r in R if r["id"] in clean_ids for p in r["next_state"]["phases"]]
    near_ok = {f for f, v in near.items() if v["parent"] and v["parent"] in structures}
    summary = {
        "script": "research/wm0/stage0_inventory.py", "git_commit": git_commit(), "mira_commit": MIRA_COMMIT,
        "inputs": {"transitions": "../MIRA/results/phase24/transitions.jsonl", "pd_cache": "../MIRA/data/cache/pd_shards"},
        "n_records": len(R), "n_clean": len(clean_ids),
        "n_phases": len(inv), "n_precursors": n_pre, "n_product_only": len(inv) - n_pre,
        "n_noninteger_phases": sum(not d["integer"] for d in inv.values()),
        "coverage_all_phases": cov(lambda d: True),
        "coverage_precursors": cov(lambda d: "precursor" in d["roles"]),
        "coverage_products": cov(lambda d: "product" in d["roles"]),
        "coverage_clean_phases": {"n": len(clean_phases), "with_structure": sum(inv[f]["has_structure"] for f in clean_phases),
                                  "frac": round(sum(inv[f]["has_structure"] for f in clean_phases) / len(clean_phases), 4)},
        "coverage_clean_product_occurrences": {"n": len(occ_clean), "with_structure": sum(inv[f]["has_structure"] for f in occ_clean),
                                               "frac": round(sum(inv[f]["has_structure"] for f in occ_clean) / len(occ_clean), 4)},
        "E_near_parent_coverage_clean_phases": {"n": len(clean_phases), "with_structure_or_parent": sum(inv[f]["has_structure"] or f in near_ok for f in clean_phases),
                                                "frac": round(sum(inv[f]["has_structure"] or f in near_ok for f in clean_phases) / len(clean_phases), 4),
                                                "tol_l1": NEAR_TOL, "tag": "[E]"},
        "source_counts_inventory": dict(collections.Counter(("api" if "mp_api" in d["source"] else "cache" if "MIRA" in d["source"] else "none") for d in inv.values())),
        "n_structures_total": len(structures),
        "source_counts_all_structures": dict(collections.Counter(("api" if "mp_api" in v["source"] else "cache") for v in structures.values())),
        "n_reaction_chemsys": len(systems), "reaction_chemsys_uncached": no_shard_sys,
        "candidate_rule": f"lowest-energy MP polymorph per formula in the reaction's chemsys, MP e_hull <= {E_HULL_CANDIDATE} eV/atom, >=1 element outside {sorted(OPEN)}",
        "candidates_per_reaction": summarize([len(v["candidates"]) for v in rxn.values()]),
        "n_unique_candidates": len({f for v in rxn.values() for f in v["candidates"]}),
        "elemental_refs": elem_refs, "missing_after_cache": missing, "fetched_from_api": sorted(api),
        "still_missing": sorted(f for f in missing if f not in api or api[f] is None),
        "no_structure_integer_phases": sorted(f for f, d in inv.items() if d["integer"] and not d["has_structure"]),
        "phases": inv,
        "wall_s": round(time.time() - t0, 1),
    }
    summary["cache_report"] = cache_report(inv)
    dump(summary, RESULTS / "stage0_inventory.json")
    print(json.dumps({k: v for k, v in summary.items() if k not in ("phases", "cache_report")}, indent=1, default=str)[:4000])
    print(json.dumps(summary["cache_report"], indent=1)[:2000])


def Composition_ref(sym):
    return parse(sym).reduced_formula


def summarize(xs):
    xs = sorted(xs)
    return {"n": len(xs), "min": xs[0], "median": xs[len(xs) // 2], "max": xs[-1], "mean": round(sum(xs) / len(xs), 2)}


def fetch_missing(formulas):
    """Fetch only formulas absent from MIRA's cache. Lowest-energy entry of that formula, from a PD of its chemsys."""
    out = {}
    if not formulas:
        return out
    from dotenv import load_dotenv
    load_dotenv(os.path.join(os.path.dirname(__file__), "../../.env"))
    from mp_api.client import MPRester
    from pymatgen.analysis.phase_diagram import PhaseDiagram
    with MPRester(os.environ["MP_API_KEY"]) as mpr:
        for f in formulas:
            els = sorted(e.symbol for e in parse(f).elements)
            try:
                ents = mpr.get_entries_in_chemsys(els, additional_criteria={"thermo_types": ["GGA_GGA+U_R2SCAN"]})
            except Exception as ex:
                print("  api error", f, ex); out[f] = None; continue
            pd = PhaseDiagram(ents)
            best = lowest_by_formula(pd).get(f)
            if best is None:
                out[f] = None; print("  api: no entry for", f); continue
            rec = entry_record(pd, best, chemsys_of(els))
            rec["source"] = f"mp_api get_entries_in_chemsys({chemsys_of(els)}) {time.strftime('%Y-%m-%d')}"
            out[f] = rec
            print("  api:", f, rec["mp_id"])
    return out


def fetch_chemsys(systems):
    """Reaction chemical systems with no cached superset shard: candidates from an MP API phase diagram."""
    from dotenv import load_dotenv
    load_dotenv(os.path.join(os.path.dirname(__file__), "../../.env"))
    from mp_api.client import MPRester
    from pymatgen.analysis.phase_diagram import PhaseDiagram
    cand, recs = {}, {}
    with MPRester(os.environ["MP_API_KEY"]) as mpr:
        for cs in systems:
            els = cs.split("-")
            ents = mpr.get_entries_in_chemsys(els, additional_criteria={"thermo_types": ["GGA_GGA+U_R2SCAN"]})
            pd = PhaseDiagram(ents)
            best = lowest_by_formula(pd)
            cl = []
            for f, e in best.items():
                if {el.symbol for el in e.composition.elements} <= OPEN:
                    continue
                eh = pd.get_e_above_hull(e)
                if eh <= E_HULL_CANDIDATE:
                    cl.append((f, round(eh, 4)))
                    r = entry_record(pd, e, cs)
                    r["source"] = f"mp_api get_entries_in_chemsys({cs}) {time.strftime('%Y-%m-%d')}"
                    recs.setdefault(f, r)
            cand[cs] = sorted(cl)
            print(f"  api chemsys {cs}: {len(ents)} entries, {len(cl)} candidates", flush=True)
    return cand, recs


def cache_report(inv):
    """What MIRA's cache holds, checked directly."""
    rep = {}
    k = next(iter(sorted(json.load(open(MIRA / 'data/cache/pd_index.json')))))
    pd = load_shard(k)
    e = pd.all_entries[0]
    rep["pd_shards"] = {"n_index_entries": len(json.load(open(MIRA / 'data/cache/pd_index.json'))),
                        "object": type(pd).__name__, "entry_type": type(e).__name__,
                        "has_structure": hasattr(e, "structure"),
                        "energy": "MP corrected (GGA/GGA+U/r2SCAN mixing), e.g. " + ", ".join(a.name for a in e.energy_adjustments)}
    fs = pickle.load(open(MIRA / "data/cache/mp_formula_set.pkl", "rb"))
    rep["mp_formula_set"] = {"n": len(fs), "contents": "formula strings only (no energies, no structures)"}
    try:
        summ = json.load(open(MIRA / "data/raw/summary.json"))
        docs = summ if isinstance(summ, list) else summ.get("docs", summ)
        n = len(docs)
        fset = {d.get("formula_pretty") for d in docs if isinstance(d, dict)}
        hit = sorted(f for f in inv if f in fset)
        rep["data_raw_summary_json"] = {"n_docs": n, "fields": "material_id, formula_pretty, structure, energy_above_hull, is_stable, nsites (data_curation/data_pull_3.py)",
                                        "n_inventory_phases_present": len(hit), "note": "summary docs for MIRA synthesis targets; no energies beyond e_hull; not used (pd shards carry structure + energy)"}
    except Exception as ex:
        rep["data_raw_summary_json"] = {"error": str(ex)}
    rep["phase24_reaction_energies"] = ("Phase 24 computed none itself: transitions.jsonl carries the paper's per-pair "
                                        "reaction_energy_ev_per_atom (ledger field, nominal mixture composition), which is reused "
                                        "as-is in the 'paper' energy column; MIRA's research/phase24/*.py never calls PhaseDiagram.")
    return rep


if __name__ == "__main__":
    main()
