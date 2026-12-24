"""Checks of the ANI-2x part of the held-out ring test that were not in the plan -> results/ringgraft/gpu_checks.json

convergence  largest force of the last accepted structure of every run of the search on the ANI-2x surface
judge        ETKDG against the original search and against grafts, and medians, from the stored ANI-2x and DFT results

uv run --extra gpu python scripts/ringgraft_gpu_checks.py      (needs results/ringgraft/ani_search_state.pkl)
"""

import json
import pickle

import numpy as np
from run_ringgraft import OUT, molecules
from run_ringgraft_gpu import ANI_ARMS, JUDGED, grouped, test

from perlin_mole.ani_search import PAD, load_model, pad
from perlin_mole.ml_judge import HARTREE_TO_KCAL


def forces(runs: list) -> np.ndarray:
    import torch

    model, device = load_model()
    out = []
    for i in range(0, len(runs), 60):
        part = runs[i : i + 60]
        z, x = pad([r.numbers for r in part], [r.xyz for r in part])
        s = torch.tensor(z, device=device)
        pos = torch.tensor(x, dtype=torch.float64, device=device, requires_grad=True)
        (g,) = torch.autograd.grad(model((s, pos)).energies.sum() * HARTREE_TO_KCAL, pos)
        g = torch.where((s == PAD)[..., None], 0.0, g)
        out.append(g.norm(dim=-1).amax(-1).cpu().numpy())
    return np.concatenate(out)


def main() -> None:
    with open(OUT / "ani_search_state.pkl", "rb") as fh:
        _, runs = pickle.load(fh)
    f = forces(runs)
    arm = np.array([r.key[1] for r in runs])
    mols = molecules("confirm")
    with open(OUT / "ani_judge.pkl", "rb") as fh:
        best = pickle.load(fh)["best"]
    gaps = grouped({k: v[0] for k, v in best.items() if mols[k[0]]["puckered"]}, JUDGED)
    old = json.loads((OUT / "gpu.json").read_text())
    out = {
        "convergence": {
            "runs": len(runs),
            "above": int((f > 0.1).sum()),
            "above_by_arm": {a: int((f[arm == a] > 0.1).sum()) for a in ANI_ARMS},
            "largest": float(f.max()),
            "median_of_those": float(np.median(f[f > 0.1])),
        },
        "etkdg_minus_plain": test(gaps, "etkdg", "plain", False),
        "graft_minus_etkdg": test(gaps, "graft", "etkdg", False),
        "median": {p: next(r["median"] for r in old[p]["tests"] if r["a"] == "graft") for p in ("ani_judge", "dft")},
    }
    (OUT / "gpu_checks.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: {a: b for a, b in v.items() if a != "per_molecule"} for k, v in out.items()}, indent=1))


if __name__ == "__main__":
    main()
