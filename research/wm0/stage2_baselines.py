"""WM-0 Stage 2: baselines and small models on held-out precursors. Design fixed in docs/WM0_PREREG.md.

CPU. Reads data/features/{derived_energies,reaction_energies}.json, data/features/{uma,mace}/embeddings.npz,
results/wm0/stage0_inventory.json, ../MIRA/results/phase24/transitions.jsonl, the PG ledger (melting points).
Writes results/wm0/stage2_scores.json and results/wm0/stage2_predictions.jsonl (new files only).
Usage: uv run python research/wm0/stage2_baselines.py
"""
import collections
import json
import os
import sys
import time
import warnings

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(__file__))
from common import FEAT_DIR, RESULTS, dump, git_commit, is_clean, load_transitions, melting_points, parse

warnings.filterwarnings("ignore")
SEED = 20261209
K = 5
B = 2000
SOURCES = ["mp", "uma", "mace"]
POTS = ["uma", "mace"]
LR_GRID = [{"C": c} for c in (0.01, 0.1, 1.0)]
GB_GRID = [{"max_depth": d, "max_iter": n} for d in (2, 3) for n in (100, 300)]


# ------------------------------------------------------------------ data
def build():
    inv = json.load(open(RESULTS / "stage0_inventory.json"))["phases"]
    ident = {}
    for f, d in inv.items():
        p = (d.get("near_parent_E") or {}).get("parent")
        ident[f] = f if d["integer"] else (p or f)
    der = json.load(open(FEAT_DIR / "derived_energies.json"))
    Ef = der["Ef"]
    RE = json.load(open(FEAT_DIR / "reaction_energies.json"))
    emb = {p: dict(np.load(FEAT_DIR / p / "embeddings.npz")) for p in POTS}
    mpt = {parse(k).reduced_formula: v for k, v in melting_points().items()}
    rows = []
    for r in load_transitions():
        if not is_clean(r):
            continue
        pre = [parse(p["formula"]).reduced_formula for p in r["state"]["precursors"]]
        wf = collections.defaultdict(float)
        for p in r["next_state"]["phases"]:
            wf[ident[parse(p["formula"]).reduced_formula]] += p["weight_fraction"] or 0.0
        new = {f: w for f, w in wf.items() if f not in pre and w > 0}
        T = r["action"]["T_C"] + 273.15
        mps = [mpt.get(p) for p in pre]
        re = RE[r["id"]]
        rows.append({
            "id": r["id"], "precursors": sorted(set(pre)), "T_K": T,
            "tammann": T / (np.mean(mps) + 273.15) if all(m is not None for m in mps) else np.nan,
            "yA": int(len(new) > 0), "top": max(new, key=new.get) if new else None,
            "minE": {s: (re["most_negative_dE"][s] if re["most_negative_dE"][s] is not None else np.nan) for s in SOURCES},
            "Ef_pre": {s: [Ef[s].get(p, np.nan) for p in pre] for s in SOURCES},
            "cands": {X: e for X, e in re["candidates"].items() if all(e[s] is not None for s in SOURCES)},
        })
    return rows, Ef, emb


def folds(rows):
    pre = sorted({p for r in rows for p in r["precursors"]})
    rng = np.random.default_rng(SEED)
    perm = list(rng.permutation(pre))
    groups = [sorted(perm[i::K]) for i in range(K)]
    out = []
    for k, g in enumerate(groups):
        gs = set(g)
        te = [i for i, r in enumerate(rows) if gs & set(r["precursors"])]
        tr = [i for i, r in enumerate(rows) if not gs & set(r["precursors"])]
        anchor = {i: sorted(gs & set(rows[i]["precursors"]))[0] for i in te}
        out.append({"k": k, "held_out": g, "train": tr, "test": te, "anchor": anchor})
    return out, pre


# ------------------------------------------------------------------ features
def featA(r, src, emb=None):
    e = r["Ef_pre"][src]
    x = [r["T_K"], r["minE"][src], np.nanmean(e), np.nanmin(e) if not np.all(np.isnan(e)) else np.nan,
         np.nanmax(e) if not np.all(np.isnan(e)) else np.nan]
    if emb is not None:
        v = [emb.get(p) for p in r["precursors"]]
        if any(a is None for a in v):
            x += [np.nan] * 256
        else:
            v = np.stack(v) if len(v) > 1 else np.stack([v[0], v[0]])
            x += list(v.mean(0)) + list(np.abs(v[0] - v[-1]))
    return np.array(x, float)


def featB_rows(r, src, Ef, emb=None):
    C = sorted(r["cands"])
    if not C:
        return C, np.zeros((0, 4 + (256 if emb is not None else 0)))
    dE = np.array([r["cands"][X][src] for X in C])
    X = []
    pe = None
    if emb is not None:
        v = [emb.get(p) for p in r["precursors"]]
        pe = np.stack(v).mean(0) if all(a is not None for a in v) else np.full(128, np.nan)
    for j, c in enumerate(C):
        x = [r["T_K"], dE[j], Ef[src].get(c, np.nan), dE[j] - dE.min()]
        if emb is not None:
            ce = emb.get(c)
            x += list(ce if ce is not None else np.full(128, np.nan)) + list(pe)
        X.append(x)
    return C, np.array(X, float)


def model(kind, hp):
    if kind == "lr":
        return make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(),
                             LogisticRegression(C=hp["C"], max_iter=5000, class_weight="balanced"))
    return HistGradientBoostingClassifier(learning_rate=0.05, random_state=SEED, class_weight="balanced", **hp)


def inner_groups(rows, idx):
    pre = sorted({p for i in idx for p in rows[i]["precursors"]})
    rng = np.random.default_rng(SEED + 1)
    perm = list(rng.permutation(pre))
    out = []
    for g in [set(perm[j::3]) for j in range(3)]:
        te = [i for i in idx if g & set(rows[i]["precursors"])]
        tr = [i for i in idx if not g & set(rows[i]["precursors"])]
        out.append((tr, te))
    return out


def safe_auc(y, s, w=None):
    y = np.asarray(y)
    if len(set(y)) < 2:
        return np.nan
    return roc_auc_score(y, s, sample_weight=w)


# ------------------------------------------------------------------ Task A
def taskA_fit_predict(rows, tr, te, kind, src, emb):
    X = lambda idx: np.stack([featA(rows[i], src, emb) for i in idx])
    y = np.array([r["yA"] for r in rows])
    grid = LR_GRID if kind == "lr" else GB_GRID
    best, best_s = grid[0], -1
    for hp in grid:
        sc = []
        for itr, ite in inner_groups(rows, tr):
            if len(set(y[itr])) < 2 or len(set(y[ite])) < 2:
                continue
            m = model(kind, hp).fit(X(itr), y[itr])
            sc.append(safe_auc(y[ite], m.predict_proba(X(ite))[:, 1]))
        s = np.nanmean(sc) if sc else -1
        if s > best_s:
            best, best_s = hp, s
    m = model(kind, best).fit(X(tr), y[tr])
    return m.predict_proba(X(te))[:, 1], best


def taskA(rows, F, emb):
    y = np.array([r["yA"] for r in rows])
    preds = collections.defaultdict(list)  # method -> list of (fold, i, score)
    chosen = collections.defaultdict(list)
    for fo in F:
        tr, te = fo["train"], fo["test"]
        # majority: constant
        maj = float(np.mean(y[tr]) >= 0.5)
        for i in te:
            preds["majority"].append((fo["k"], i, maj))
        # Tammann ratio (higher -> reacts); NaN -> train median
        med = np.nanmedian([rows[i]["tammann"] for i in tr])
        for i in te:
            t = rows[i]["tammann"]
            preds["tammann"].append((fo["k"], i, med if np.isnan(t) else t))
        # reaction-energy rule per source: score = -min dE; NaN -> train median
        for s in SOURCES:
            med = np.nanmedian([-rows[i]["minE"][s] for i in tr])
            for i in te:
                v = -rows[i]["minE"][s]
                preds[f"rule_dE_{s}"].append((fo["k"], i, med if np.isnan(v) else v))
        for kind in ("lr", "gbt"):
            for s in SOURCES:
                p, hp = taskA_fit_predict(rows, tr, te, kind, s, None)
                preds[f"{kind}_E+T_{s}"] += [(fo["k"], i, float(v)) for i, v in zip(te, p)]
                chosen[f"{kind}_E+T_{s}"].append(hp)
            for pot in POTS:
                p, hp = taskA_fit_predict(rows, tr, te, kind, pot, emb[pot])
                preds[f"{kind}_E+T+emb_{pot}"] += [(fo["k"], i, float(v)) for i, v in zip(te, p)]
                chosen[f"{kind}_E+T+emb_{pot}"].append(hp)
        # threshold-fit accuracy for rules (train folds only)
    return preds, chosen


# ------------------------------------------------------------------ Task B
def taskB(rows, F, Ef, emb):
    preds = collections.defaultdict(list)  # method -> (fold, i, picked formula or None)
    chosen = collections.defaultdict(list)
    Bidx = {i for i, r in enumerate(rows) if r["yA"] == 1}
    for fo in F:
        tr = [i for i in fo["train"] if i in Bidx]
        te = [i for i in fo["test"] if i in Bidx]
        freq = collections.Counter(rows[i]["top"] for i in tr)
        for i in te:
            C = sorted(rows[i]["cands"])
            pick = max(C, key=lambda c: (freq.get(c, 0), [-ord(ch) for ch in c])) if C else None
            preds["majority"].append((fo["k"], i, pick))
            for s in SOURCES:
                pk = min(C, key=lambda c: rows[i]["cands"][c][s]) if C else None
                preds[f"rule_most_negative_{s}"].append((fo["k"], i, pk))
        for kind in ("lr", "gbt"):
            for src, e in [(s, None) for s in SOURCES] + [(p, emb[p]) for p in POTS]:
                name = f"{kind}_E+T{'+emb' if e is not None else ''}_{src}"
                picks, hp = taskB_fit_predict(rows, tr, te, kind, src, Ef, e)
                preds[name] += [(fo["k"], i, pk) for i, pk in zip(te, picks)]
                chosen[name].append(hp)
    return preds, chosen


def stackB(rows, idx, src, Ef, emb):
    Xs, ys, gid = [], [], []
    for i in idx:
        C, X = featB_rows(rows[i], src, Ef, emb)
        if not C:
            continue
        Xs.append(X); ys += [int(c == rows[i]["top"]) for c in C]; gid += [i] * len(C)
    if not Xs:
        return None, None, None
    return np.vstack(Xs), np.array(ys), np.array(gid)


def pickB(m, rows, idx, src, Ef, emb):
    out = []
    for i in idx:
        C, X = featB_rows(rows[i], src, Ef, emb)
        out.append(C[int(np.argmax(m.predict_proba(X)[:, 1]))] if C else None)
    return out


def taskB_fit_predict(rows, tr, te, kind, src, Ef, emb):
    grid = LR_GRID if kind == "lr" else GB_GRID
    best, best_s = grid[0], -1
    for hp in grid:
        sc = []
        for itr, ite in inner_groups(rows, tr):
            X, y, _ = stackB(rows, itr, src, Ef, emb)
            if X is None or y.sum() == 0 or not ite:
                continue
            m = model(kind, hp).fit(X, y)
            pk = pickB(m, rows, ite, src, Ef, emb)
            sc.append(np.mean([p is not None and p == rows[i]["top"] for p, i in zip(pk, ite)]))
        s = np.mean(sc) if sc else -1
        if s > best_s:
            best, best_s = hp, s
    X, y, _ = stackB(rows, tr, src, Ef, emb)
    m = model(kind, best).fit(X, y)
    return pickB(m, rows, te, src, Ef, emb), best


# ------------------------------------------------------------------ metrics + bootstrap
def boot_weights(F, pre, rng):
    draw = rng.choice(len(pre), len(pre), replace=True)
    cnt = collections.Counter(pre[j] for j in draw)
    return {(fo["k"], i): cnt.get(fo["anchor"][i], 0) for fo in F for i in fo["test"]}


def metric(task, P, rows, w=None):
    if task == "A":
        y = [rows[i]["yA"] for _, i, _ in P]; s = [v for *_, v in P]
        ww = None if w is None else [w[(k, i)] for k, i, _ in P]
        return safe_auc(y, s, ww)
    hit = np.array([p is not None and p == rows[i]["top"] for _, i, p in P], float)
    ww = np.ones(len(P)) if w is None else np.array([w[(k, i)] for k, i, _ in P], float)
    return float((hit * ww).sum() / ww.sum()) if ww.sum() > 0 else np.nan


def evaluate(task, preds, rows, F, pre, pairs):
    rng = np.random.default_rng(SEED + 7)
    W = [boot_weights(F, pre, rng) for _ in range(B)]
    res = {}
    for m, P in preds.items():
        pt = metric(task, P, rows)
        bs = np.array([metric(task, P, rows, w) for w in W])
        res[m] = {"point": round(float(pt), 4), "ci95": [round(float(np.nanpercentile(bs, 2.5)), 4), round(float(np.nanpercentile(bs, 97.5)), 4)],
                  "n_rows": len(P), "n_reactions": len({i for _, i, _ in P})}
    diffs = {}
    for a, b in pairs:
        if a not in preds or b not in preds:
            continue
        pt = metric(task, preds[a], rows) - metric(task, preds[b], rows)
        bs = np.array([metric(task, preds[a], rows, w) - metric(task, preds[b], rows, w) for w in W])
        diffs[f"{a} - {b}"] = {"point": round(float(pt), 4), "ci95": [round(float(np.nanpercentile(bs, 2.5)), 4), round(float(np.nanpercentile(bs, 97.5)), 4)]}
    return res, diffs


def main():
    t0 = time.time()
    rows, Ef, emb = build()
    F, pre = folds(rows)
    print(f"clean rows {len(rows)}; precursors {len(pre)}; Task A positives {sum(r['yA'] for r in rows)}; "
          f"fold test sizes {[len(f['test']) for f in F]} train {[len(f['train']) for f in F]}", flush=True)
    pA, chA = taskA(rows, F, emb)
    print(f"Task A fitted {time.time()-t0:.0f}s", flush=True)
    pB, chB = taskB(rows, F, Ef, emb)
    print(f"Task B fitted {time.time()-t0:.0f}s", flush=True)

    rules_A = ["tammann"] + [f"rule_dE_{s}" for s in SOURCES]
    rules_B = [f"rule_most_negative_{s}" for s in SOURCES]
    # best rule = highest point estimate among rules on the pooled held-out rows (conservative for P-W0-2/3)
    mA = {m: metric("A", pA[m], rows) for m in rules_A}
    best_A = max(mA, key=mA.get)
    mB = {m: metric("B", pB[m], rows) for m in rules_B}
    best_B = max(mB, key=mB.get)
    pairsA = [(f"rule_dE_{p}", "majority") for p in POTS] + \
             [(f"{k}_E+T+emb_{p}", best_A) for k in ("lr", "gbt") for p in POTS] + \
             [(f"{k}_E+T+emb_uma", f"{k}_E+T+emb_mace") for k in ("lr", "gbt")] + \
             [(f"{k}_E+T+emb_{p}", f"{k}_E+T_{p}") for k in ("lr", "gbt") for p in POTS]
    pairsB = [(f"{k}_E+T+emb_{p}", best_B) for k in ("lr", "gbt") for p in POTS] + \
             [(f"rule_most_negative_{p}", "majority") for p in POTS] + \
             [(f"{k}_E+T+emb_{p}", f"{k}_E+T_{p}") for k in ("lr", "gbt") for p in POTS]
    resA, dA = evaluate("A", pA, rows, F, pre, pairsA)
    resB, dB = evaluate("B", pB, rows, F, pre, pairsB)

    Brows = [r for r in rows if r["yA"]]
    out = {
        "script": "research/wm0/stage2_baselines.py", "git_commit": git_commit(), "seed": SEED, "K": K, "B": B,
        "n_clean": len(rows), "n_precursors": len(pre), "taskA_base_rate": round(float(np.mean([r["yA"] for r in rows])), 4),
        "folds": [{"k": f["k"], "held_out": f["held_out"], "n_train": len(f["train"]), "n_test": len(f["test"])} for f in F],
        "taskB": {"n_reactions": len(Brows), "top_in_candidates": sum(r["top"] in r["cands"] for r in Brows),
                  "median_candidates": float(np.median([len(r["cands"]) for r in Brows]))},
        "A": resA, "A_diffs": dA, "A_best_rule": best_A, "A_hyperparams": chA,
        "B": resB, "B_diffs": dB, "B_best_rule": best_B, "B_hyperparams": chB,
        "wall_s": round(time.time() - t0, 1),
    }
    dump(out, RESULTS / "stage2_scores.json")
    with open(RESULTS / "stage2_predictions.jsonl", "x") as fp:
        for task, P in (("A", pA), ("B", pB)):
            for m, L in P.items():
                for k, i, v in L:
                    fp.write(json.dumps({"task": task, "method": m, "fold": k, "id": rows[i]["id"], "pred": v}) + "\n")
    print(json.dumps({k: v for k, v in out.items() if "hyperparams" not in k}, indent=1, default=str))


if __name__ == "__main__":
    main()
