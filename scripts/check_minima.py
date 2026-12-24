"""Are the stored structures true MMFF94 minima? Finite-difference Hessians of grid minima and of drug-molecule minima.

uv run python scripts/check_minima.py   ->  results/revision/hessians.json
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import pickle
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from rdkit.Chem import rdForceFieldHelpers as ffh

from perlin_mole.benchmark import KNOWN, MOLECULES, _system

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SMILES = {**MOLECULES, **KNOWN}
STEP, LINEAR = 1e-3, 1e-2  # displacement in A; eigenvalues above -LINEAR kcal/mol/A^2 count as zero


def hessian(args: tuple) -> tuple[float, float]:
    """Lowest eigenvalue without translations and rotations, and the largest force component."""
    smiles, xyz = args
    s = _system(smiles)
    x = np.asarray(xyz, dtype=float).ravel()

    def grad(v: np.ndarray) -> np.ndarray:
        # a new force field for every geometry: CalcGrad(positions) of RDKit gave wrong values away from the stored one
        s._load(v.reshape(-1, 3))
        return np.array(ffh.MMFFGetMoleculeForceField(s.mol, s.props).CalcGrad())

    h = np.empty((x.size, x.size))
    for i in range(x.size):
        d = np.zeros(x.size)
        d[i] = STEP
        h[i] = (grad(x + d) - grad(x - d)) / (2 * STEP)
    h = (h + h.T) / 2
    p = x.reshape(-1, 3) - x.reshape(-1, 3).mean(0)
    rigid = [np.tile(e, len(p)) for e in np.eye(3)] + [np.cross(e, p).ravel() for e in np.eye(3)]
    q = np.linalg.qr(np.array(rigid).T)[0]
    proj = np.eye(x.size) - q @ q.T
    w = np.linalg.eigvalsh(proj @ h @ proj + 1e6 * q @ q.T)
    return float(w[0]), float(np.abs(grad(x)).max())


def main() -> None:
    jobs, label = [], []
    for m in ("ala1", "decane", "tetraglyme", "ala3", "imatinib"):
        z = np.load(RES / "validation" / f"{m}_systematic.npz")
        e = z["energies"]
        full = z["full"]
        for k in np.flatnonzero(e <= e.min() + 3.0)[:100]:
            jobs.append((SMILES[m], full[k]))
            label.append("grid")
    mols = json.loads((ROOT / "data" / "heldout" / "manifest.json").read_text())
    rng = np.random.default_rng(0)
    pool: dict = {}
    with open(RES / "ringgraft" / "confirm_full.pkl", "rb") as fh:
        while True:
            try:
                r = pickle.load(fh)
            except EOFError:
                break
            pool.setdefault(r["key"][0], []).extend(x for _, x, _ in r["full"])
    for m, xs in sorted(pool.items()):
        for k in rng.choice(len(xs), 10, replace=False):
            jobs.append((mols[m]["smiles"], xs[k]))
            label.append("drugs")
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(hessian, jobs, chunksize=4))
    out = {}
    for g in ("grid", "drugs"):
        w = np.array([r for r, k in zip(res, label, strict=True) if k == g])
        out[g] = {
            "n": len(w),
            "saddles": int((w[:, 0] < -LINEAR).sum()),
            "lowest_eigenvalue": float(w[:, 0].min()),
            "median_max_force": float(np.median(w[:, 1])),
            "max_force": float(w[:, 1].max()),
        }
    (RES / "revision" / "hessians.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
