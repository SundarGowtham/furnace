"""WM-0 Stage 1: relax every structure with one potential; store energies and embeddings.

GPU. One script, two potentials; settings come from configs/wm0_relax.json (identical for both).
Reads  data/structures/structures.json
Writes data/features/<potential>/progress.jsonl   (append-only, one line per phase; resumable)
       data/features/<potential>/embeddings.npz   (formula -> mean-pooled last-layer embedding)
       data/features/<potential>/features.json    (per-phase scalars, after all phases finish)
       data/features/<potential>/manifest.json
Usage: uv run python research/wm0/stage1_mlip.py --potential uma|mace [--limit N]
"""
import argparse
import importlib.metadata as md
import json
import os
import sys
import time
import traceback

import numpy as np
import torch
from ase.filters import FrechetCellFilter
from ase.optimize import FIRE
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor

sys.path.insert(0, os.path.dirname(__file__))
from common import FEAT_DIR, REPO, STRUCT_DIR, git_commit

CFG = json.load(open(REPO / "configs/wm0_relax.json"))


class UMA:
    def __init__(self):
        from dotenv import load_dotenv
        load_dotenv(REPO / ".env")
        from fairchem.core import FAIRChemCalculator, pretrained_mlip
        c = CFG["potentials"]["uma"]
        self.pu = pretrained_mlip.get_predict_unit(c["model"], device="cuda")
        self.calc = FAIRChemCalculator(self.pu, task_name=c["task_name"])
        mm = self.pu.model.module if hasattr(self.pu.model, "module") else self.pu.model
        self._emb = None
        mm.backbone.register_forward_hook(self._hook)
        self.info = {"model": c["model"], "task_name": c["task_name"], "package": "fairchem-core " + md.version("fairchem-core"),
                     "checkpoint": "facebook/UMA uma-s-1p1 (HF hub, HF_HOME=/models/huggingface)"}

    def _hook(self, mod, inp, out):
        self._emb = out["node_embedding"][:, 0, :].detach()

    def embedding(self, atoms):
        self._emb = None
        self.calc.reset()  # ASE caches results for an unchanged geometry; force a real forward pass
        a = atoms.copy(); a.calc = self.calc
        a.get_potential_energy()
        e = self._emb
        assert e is not None and e.shape[0] == len(a), (None if e is None else e.shape, len(a))
        return e.float().mean(0).cpu().numpy()


class MACE:
    def __init__(self):
        from mace.calculators import mace_mp
        self.calc = mace_mp(model="medium", device="cuda", default_dtype="float64")
        self.info = {"model": "MACE-MP-0 medium", "package": "mace-torch " + md.version("mace-torch"),
                     "checkpoint": "~/.cache/mace/20231203mace128L1_epoch199model", "dtype": "float64"}

    def embedding(self, atoms):
        d = self.calc.get_descriptors(atoms, invariants_only=True, num_layers=-1)
        assert d.shape[1] == 256, d.shape
        return np.asarray(d[:, 128:256]).mean(0)


def relax(atoms, calc):
    atoms = atoms.copy(); atoms.calc = calc
    e0 = atoms.get_potential_energy()
    filt = FrechetCellFilter(atoms)
    opt = FIRE(filt, logfile=None)
    t = time.time()
    conv = opt.run(fmax=CFG["fmax_eV_per_A"], steps=CFG["max_steps"])
    fmax_final = float(np.sqrt((filt.get_forces() ** 2).sum(1)).max())
    return atoms, {"e0_total": float(e0), "e_total": float(atoms.get_potential_energy()), "steps": int(opt.nsteps),
                   "converged": bool(conv), "fmax_final": fmax_final, "relax_wall_s": round(time.time() - t, 3)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--potential", choices=["uma", "mace"], required=True)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    out = FEAT_DIR / (a.potential + ("_smoke" if a.limit else ""))  # smoke runs never feed the real output
    out.mkdir(parents=True, exist_ok=True)
    S = json.load(open(STRUCT_DIR / "structures.json"))["structures"]
    order = sorted(S, key=lambda f: (S[f]["nsites"], f))
    if a.limit:
        order = order[: a.limit]
    prog = out / "progress.jsonl"
    done = set()
    if prog.exists():
        done = {json.loads(l)["formula"] for l in open(prog)}
    embf = out / "embeddings_partial"
    embf.mkdir(exist_ok=True)
    print(f"[{a.potential}] {len(order)} structures, {len(done)} already done", flush=True)
    pot = UMA() if a.potential == "uma" else MACE()
    torch.set_grad_enabled(True)
    t0 = time.time()
    with open(prog, "a") as fp:
        for i, f in enumerate(order):
            if f in done:
                continue
            rec = {"formula": f, "mp_id": S[f]["mp_id"], "natoms": S[f]["nsites"]}
            t = time.time()
            try:
                atoms = AseAtomsAdaptor.get_atoms(Structure.from_dict(S[f]["structure"]))
                ra, info = relax(atoms, pot.calc)
                rec.update(info)
                rec["e_per_atom"] = info["e_total"] / len(ra)
                rec["volume_ratio"] = ra.get_volume() / atoms.get_volume()
                emb = pot.embedding(ra)
                rec["emb_dim"] = int(emb.shape[0])
                np.save(embf / f"{f}.npy", emb.astype(np.float32))
                rec["relaxed_structure"] = AseAtomsAdaptor.get_structure(ra).as_dict()
                rec["ok"] = True
            except Exception as ex:
                rec["ok"] = False; rec["error"] = f"{type(ex).__name__}: {ex}"
                traceback.print_exc()
                torch.cuda.empty_cache()
            rec["wall_s"] = round(time.time() - t, 3)
            fp.write(json.dumps(rec) + "\n"); fp.flush()
            if i % 50 == 0:
                print(f"  [{a.potential}] {i}/{len(order)} {f} n={rec['natoms']} ok={rec['ok']} "
                      f"steps={rec.get('steps')} conv={rec.get('converged')} {time.time()-t0:.0f}s", flush=True)

    recs = {}
    for l in open(prog):
        r = json.loads(l); recs[r["formula"]] = r
    embs = {f: np.load(embf / f"{f}.npy") for f, r in recs.items() if r.get("ok")}
    if a.limit is None:
        np.savez_compressed(out / "embeddings.npz", **embs)
        feats = {f: {k: v for k, v in r.items() if k != "relaxed_structure"} for f, r in recs.items()}
        json.dump(feats, open(out / "features.json", "w"))
        json.dump({f: r.get("relaxed_structure") for f, r in recs.items()}, open(out / "relaxed_structures.json", "w"))
        man = {"potential": a.potential, **pot.info, "torch": torch.__version__, "cuda": torch.version.cuda,
               "e3nn": md.version("e3nn"), "ase": md.version("ase"), "gpu": torch.cuda.get_device_name(0),
               "relax_config": CFG, "git_commit": git_commit(), "n_structures": len(recs),
               "n_ok": sum(r.get("ok", False) for r in recs.values()),
               "n_converged": sum(bool(r.get("converged")) for r in recs.values()),
               "emb_dim": sorted({r.get("emb_dim") for r in recs.values() if r.get("ok")}),
               "total_wall_s": round(sum(r["wall_s"] for r in recs.values()), 1),
               "finished": time.strftime("%Y-%m-%d %H:%M:%S")}
        json.dump(man, open(out / "manifest.json", "w"), indent=1)
        print(json.dumps({k: v for k, v in man.items() if k != "relax_config"}, indent=1))


if __name__ == "__main__":
    main()
