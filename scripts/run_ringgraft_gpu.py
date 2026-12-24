"""Held-out ring-graft test with other energy models: ANI-2x and DFT as judges, and a search on the ANI-2x surface.

uv run --extra gpu --extra dft python scripts/run_ringgraft_gpu.py judge     # ANI-2x relaxation of the lowest minima
uv run --extra gpu --extra dft python scripts/run_ringgraft_gpu.py dft       # B3LYP-D3(BJ)/def2-TZVP single points
uv run --extra gpu --extra dft python scripts/run_ringgraft_gpu.py search    # basin hopping on ANI-2x
uv run python scripts/run_ringgraft_gpu.py analyse                           # -> results/ringgraft/gpu.json

Design: results/ringgraft/PREREGISTRATION.md and PROTOCOL_ANI.md. ``dft`` and ``search`` resume from checkpoints.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import pickle
import sys
import time

import numpy as np
from rdkit import Chem
from run_ringgraft import OUT, WINDOW, molecules
from scipy.stats import t, wilcoxon

from perlin_mole.ablation import _holm
from perlin_mole.ml_judge import supported
from perlin_mole.search import SymmetryRMSD, deduplicate

JUDGED = ("etkdg", "plain", "graft", "both")
DFT_ARMS = ("plain", "graft", "both")
ANI_ARMS = {"plain": (0.0, False, 1.0), "graft": (0.25, True, 1.0), "both": (0.25, True, 0.5)}
ANI_MOLECULES, ANI_SEEDS, ANI_STEPS = 12, range(100, 110), 200
E_HIT = 0.1


def numbers(smiles: str) -> np.ndarray:
    return np.array([a.GetAtomicNum() for a in Chem.AddHs(Chem.MolFromSmiles(smiles)).GetAtoms()])


def read(path) -> list:
    out = []
    if path.exists():
        with open(path, "rb") as fh:
            while True:
                try:
                    out.append(pickle.load(fh))
                except (EOFError, pickle.UnpicklingError):
                    break
    return out


def judge() -> None:
    from perlin_mole.ani_search import pad, relax

    mols = molecules("confirm")
    recs = {r["key"]: r["full"] for r in read(OUT / "confirm_full.pkl")}
    items = [
        (k, e, x)
        for k, full in recs.items()
        if k[1] in JUDGED and supported(numbers(mols[k[0]]["smiles"]))
        for e, x, _ in full
    ]
    items.sort(key=lambda i: i[2].shape[0])  # similar sizes together: less padding
    best: dict = {}
    failed = 0
    t0 = time.time()
    for i in range(0, len(items), 400):
        part = items[i : i + 400]
        zs = [numbers(mols[k[0]]["smiles"]) for k, _, _ in part]
        xyz, e, ok = relax(*pad(zs, [x for _, _, x in part]))
        failed += int((~ok).sum())
        for (k, _, _), z, x, en in zip(part, zs, xyz, e, strict=True):
            if k not in best or en < best[k][0]:
                best[k] = (float(en), x[: len(z)])
        print(f"{i + len(part)}/{len(items)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    with open(OUT / "ani_judge.pkl", "wb") as fh:
        pickle.dump({"best": best, "n": len(items), "unconverged": failed}, fh)


def dft_jobs() -> tuple[list, dict]:
    """Unique ANI-2x structures per molecule, and which one each run ends in."""
    mols = molecules("confirm")
    with open(OUT / "ani_judge.pkl", "rb") as fh:
        best = pickle.load(fh)["best"]
    jobs, owner = [], {}
    for m, info in mols.items():
        keys = [k for k in best if k[0] == m and k[1] in DFT_ARMS and info["puckered"]]
        if not keys:
            continue
        keys.sort(key=lambda k: best[k][0])
        z = numbers(info["smiles"])
        heavy = np.stack([best[k][1][z > 1] for k in keys])
        rep = deduplicate(np.array([best[k][0] for k in keys]), heavy, SymmetryRMSD(Chem.MolFromSmiles(info["smiles"])))
        for i, k in enumerate(keys):
            owner[k] = (m, int(rep[i]))
        jobs += [((m, int(i)), z, best[keys[i]][1]) for i in np.unique(rep)]
    return sorted(jobs, key=lambda j: len(j[1])), owner


def dft(part: int = 0, parts: int = 1) -> None:
    from run_dft import single_point

    jobs, _ = dft_jobs()
    path = OUT / f"dft_{part}.pkl"
    done = {r["id"] for p in OUT.glob("dft_*.pkl") for r in read(p)}
    todo = [j for i, j in enumerate(jobs) if i % parts == part and j[0] not in done]
    print(f"{len(jobs)} structures, {len(todo)} to do here", flush=True)
    table = Chem.GetPeriodicTable()
    with open(path, "ab") as fh:
        for i, (key, z, xyz) in enumerate(todo, 1):
            t0 = time.time()
            e, conv = single_point([table.GetElementSymbol(int(a)) for a in z], xyz, "def2-tzvp")
            pickle.dump({"id": key, "energy": e, "converged": conv, "seconds": time.time() - t0}, fh)
            fh.flush()
            print(f"{i}/{len(todo)}  {key}  {len(z)} atoms  {time.time() - t0:.0f} s  converged={conv}", flush=True)


def ani_molecules() -> dict:
    mols = {k: v for k, v in molecules("confirm").items() if v["puckered"] and supported(numbers(v["smiles"]))}
    return dict(list(mols.items())[:ANI_MOLECULES])  # manifest order = selection order


def search() -> None:
    from perlin_mole import ani_search

    ckpt, start = OUT / "ani_search_state.pkl", 0
    if ckpt.exists():
        with open(ckpt, "rb") as fh:
            start, runs = pickle.load(fh)
        print("resuming after step", start - 1, flush=True)
    else:
        runs = [
            ani_search.Run((m, lab, s), info["smiles"], "gauss-corr", s, *arm, ANI_STEPS)
            for m, info in ani_molecules().items()
            for lab, arm in ANI_ARMS.items()
            for s in ANI_SEEDS
        ]
    t0 = time.time()

    def log(step: int) -> None:
        if step % 5 == 0 or step == ANI_STEPS:
            tmp = ckpt.with_suffix(".tmp")
            with open(tmp, "wb") as fh:
                pickle.dump((step + 1, runs), fh)
            tmp.replace(ckpt)
            print(f"step {step}/{ANI_STEPS}  {(time.time() - t0) / 60:.1f} min", flush=True)

    ani_search.search(runs, ANI_STEPS, jobs=int(os.environ.get("CPU_JOBS", "6")), first=start, log=log)
    with open(OUT / "ani_search.pkl", "wb") as fh:
        for r in runs:
            e = np.array([m[0] for m in r.minima])
            low = np.flatnonzero(e <= e.min() + WINDOW)
            rec = {"key": r.key, "low": [r.minima[i] for i in low], "trace": np.array(r.trace)}
            pickle.dump({**rec, "accepted": r.accepted, "rejected_stereo": r.rejected_stereo}, fh)
    print("finished", flush=True)


def test(per_molecule: dict, a: str, b: str, higher: bool) -> dict:
    """Paired by molecule: mean difference a - b, t interval over molecules, Wilcoxon signed-rank test."""
    d = np.array([v[a] - v[b] for v in per_molecule.values()])
    half = t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
    sign = 1 if higher else -1
    return {
        "a": a,
        "b": b,
        "n_molecules": len(d),
        "mean": float(d.mean()),
        "median": float(np.median(d)),
        "ci95": [float(d.mean() - half), float(d.mean() + half)],
        "p": float(wilcoxon(d).pvalue) if (np.abs(d) > 1e-9).sum() >= 5 else 1.0,
        "better": int((sign * d > 1e-9).sum()),
        "worse": int((sign * d < -1e-9).sum()),
        "per_molecule": {m: float(x) for m, x in zip(per_molecule, d, strict=True)},
    }


def family(per_molecule: dict, higher: bool, arms: tuple = ("graft", "both")) -> list[dict]:
    rows = [test(per_molecule, a, "plain", higher) for a in arms]
    for r, p in zip(rows, _holm([r["p"] for r in rows]), strict=True):
        r["p_holm"] = p
    return rows


def grouped(energy: dict, arms: tuple) -> dict:
    """Mean over seeds of the energy of a run above the lowest energy that any judged run of the molecule has."""
    out = {}
    for m in dict.fromkeys(k[0] for k in energy):
        vals = {a: [e for k, e in energy.items() if k[0] == m and k[1] == a] for a in arms}
        low = min(min(v) for v in vals.values())
        out[m] = {a: float(np.mean(v)) - low for a, v in vals.items()}
    return out


def analyse() -> None:
    mols = molecules("confirm")
    out: dict = {}
    with open(OUT / "ani_judge.pkl", "rb") as fh:
        ani = pickle.load(fh)
    e = {k: v[0] for k, v in ani["best"].items() if mols[k[0]]["puckered"]}
    gaps = grouped(e, JUDGED)
    out["ani_judge"] = {
        "structures": ani["n"],
        "unconverged": ani["unconverged"],
        "mean_gap": {a: float(np.mean([g[a] for g in gaps.values()])) for a in JUDGED},
        "tests": family(gaps, higher=False),
    }
    jobs, owner = dft_jobs()
    energy = {r["id"]: r["energy"] for p in OUT.glob("dft_*.pkl") for r in read(p) if r["converged"]}
    lost = [j[0] for j in jobs if j[0] not in energy]
    bad = {m for m, _ in lost}  # a molecule needs all of its structures
    gaps = grouped({k: energy[o] for k, o in owner.items() if k[0] not in bad}, DFT_ARMS)
    out["dft"] = {
        "structures": len(jobs),
        "missing": [str(x) for x in lost],
        "mean_gap": {a: float(np.mean([g[a] for g in gaps.values()])) for a in DFT_ARMS},
        "tests": family(gaps, higher=False),
    }
    if (OUT / "ani_search.pkl").exists():
        recs = read(OUT / "ani_search.pkl")
        table: dict = {k: {} for k in ("coverage", "min", "gap")}
        size = {}
        for m in dict.fromkeys(r["key"][0] for r in recs):
            rr = [r for r in recs if r["key"][0] == m]
            en = np.array([x[0] for r in rr for x in r["low"]])
            xyz = np.stack([x[1] for r in rr for x in r["low"]]).astype(float)
            who = np.repeat(np.arange(len(rr)), [len(r["low"]) for r in rr])
            keep = np.flatnonzero(en <= en.min() + WINDOW)
            keep = keep[np.argsort(en[keep], kind="stable")]
            rep = deduplicate(en[keep], xyz[keep], SymmetryRMSD(Chem.MolFromSmiles(mols[m]["smiles"])), jobs=8)
            size[m] = len(np.unique(rep))
            cov = np.array([len(np.unique(rep[who[keep] == i])) / size[m] for i in range(len(rr))])
            gap = np.array([r["trace"][-1] - en.min() for r in rr])
            for name, v in (("coverage", cov), ("min", gap <= E_HIT), ("gap", gap)):
                table[name][m] = {
                    a: float(np.mean([v[i] for i, r in enumerate(rr) if r["key"][1] == a])) for a in ANI_ARMS
                }
        out["ani_search"] = {
            "n_reference": size,
            "arms": {
                k: {a: float(np.mean([v[a] for v in tab.values()])) for a in ANI_ARMS} for k, tab in table.items()
            },
            "tests": {k: family(tab, higher=k != "gap") for k, tab in table.items()},
        }
    (OUT / "gpu.json").write_text(json.dumps(out, indent=1))
    for part, v in out.items():
        print(part, {k: x for k, x in v.items() if k in ("structures", "missing", "mean_gap", "arms", "unconverged")})
        tests = v["tests"] if isinstance(v["tests"], dict) else {"gap": v["tests"]}
        for k, rows in tests.items():
            for r in rows:
                lo, hi = r["ci95"]
                head = f"  {k}: {r['a']} - {r['b']} {r['mean']:+.3f} [{lo:+.3f}, {hi:+.3f}]"
                print(
                    f"{head}  P {r['p']:.2g} Holm {r['p_holm']:.2g}  {r['better']}:{r['worse']}  n={r['n_molecules']}"
                )


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "dft":
        dft(*map(int, sys.argv[2:4]))
    else:
        {"judge": judge, "search": search, "analyse": analyse}[cmd]()
