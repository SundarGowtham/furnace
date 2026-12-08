"""Shared paths and helpers for WM-0. Reads MIRA files in place, never writes there."""
import json
import os
import pickle
import re
import subprocess
from functools import lru_cache
from pathlib import Path

from pymatgen.core import Composition

REPO = Path(__file__).resolve().parents[2]
MIRA = (REPO / ".." / "MIRA").resolve()
MIRA_COMMIT = "ef0fec9"
TRANSITIONS = MIRA / "results/phase24/transitions.jsonl"
LEDGER = MIRA / "data/precursor_genome/ledger_precursor_genome.json"
PD_INDEX = MIRA / "data/cache/pd_index.json"

DATA = REPO / "data"
STRUCT_DIR = DATA / "structures"
FEAT_DIR = DATA / "features"
RESULTS = REPO / "results/wm0"

OPEN = {"O", "C", "H", "N"}          # elements that can leave or enter as gas
GASES = ["O2", "CO2", "H2O", "N2"]   # balancing species, one per open element
E_HULL_CANDIDATE = 0.1               # eV/atom, MP; candidate products in a chemical system


def git_commit(path=REPO):
    try:
        return subprocess.check_output(["git", "-C", str(path), "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        return None


def load_transitions():
    return [json.loads(l) for l in open(TRANSITIONS)]


def is_clean(r):
    f = r["flags"]
    return f["expert_quality"] == 1 and f["has_temperature"] and f["has_phases"] and not f["physical_failure"]


_ICSD_TAG = re.compile(r"\(\d{3,}\)$")


def clean_formula(f):
    """Strip a trailing ICSD collection code, e.g. 'WO3(32001)' -> 'WO3'. Deterministic, not a guess."""
    return _ICSD_TAG.sub("", f.strip())


def parse(f):
    return Composition(clean_formula(f))


def reduced(f):
    return parse(f).reduced_formula


def is_integer_comp(c, tol=1e-6):
    return all(abs(v - round(v)) < tol for v in c.values())


def chemsys_of(elements):
    return "-".join(sorted(elements))


@lru_cache(maxsize=1)
def pd_index():
    return json.load(open(PD_INDEX))


@lru_cache(maxsize=1)
def _index_sets():
    return [(frozenset(k.split("-")), k) for k in pd_index()]


def home_shard(elements):
    """Smallest cached chemical system that contains `elements` (None if none does)."""
    els = frozenset(elements)
    best = None
    for s, k in _index_sets():
        if els <= s and (best is None or len(s) < len(best[0]) or (len(s) == len(best[0]) and k < best[1])):
            best = (s, k)
    return best[1] if best else None


def load_shard(key):
    return pickle.load(open(MIRA / pd_index()[key], "rb"))


def melting_points():
    """Precursor melting points (deg C) from the Precursor Genome ledger (paper Table 1)."""
    led = json.load(open(LEDGER))
    mp = {}
    for s in led["samples"]:
        for p in s["precursors"]:
            if p.get("melting_point_c") is not None:
                mp[p["formula"]] = p["melting_point_c"]
    return mp


def dump(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"refusing to overwrite {path}")
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, default=str)
