"""One molecule in detail for the figures: what a graft does, and which ring shapes and amide rotamers a search visits.

uv run python scripts/ringmove_example.py [jobs]   ->  results/ringgraft/example.json, example_structures.npz
uv run python scripts/ringmove_example.py curves   ->  results/ringgraft/curves.json (coverage of every molecule)

Repeats the runs of the experiment with better starts (run_ringgraft_starts.py) for ibrutinib (1E8): the original search
and grafts, from one default geometry and from the lowest of ten. The gain of ibrutinib is close to the median of the 40
molecules. The state after every step is recorded; the energies must agree with the stored runs. Two features are
followed that torsion moves do not change: the shape of the piperidine ring (Cremer-Pople coordinates) and the rotamer
of the amide that carries its nitrogen (the oxygen on the side of one or the other ring neighbour).
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from rdkit import Chem
from run_ringgraft import BUDGET, OUT, load, molecules

from perlin_mole.benchmark import _start, _system
from perlin_mole.grafting import GRAFT_STREAM, START_STREAM, isomer_check
from perlin_mole.proposals import build_proposal
from perlin_mole.search import SymmetryRMSD, deduplicate

MOL, SEEDS = "1E8", range(200, 210)
ARMS = {"plain": (0.0, 1), "graft": (0.25, 1), "plain-10": (0.0, 10), "graft-10": (0.25, 10)}  # graft rate, starts


def ring_atoms(smiles: str) -> list[int]:
    """The six atoms of the piperidine ring, from the nitrogen on in the direction of the stereocentre."""
    mol = Chem.MolFromSmiles(smiles)
    (match,) = mol.GetSubstructMatches(Chem.MolFromSmarts("[NX3]1(C(=O))C[CH](n)CCC1"))
    n = match[0]
    ring = next(list(r) for r in mol.GetRingInfo().AtomRings() if n in r and len(r) == 6)
    k = ring.index(n)
    ring = ring[k:] + ring[:k]
    centre = next(i for i, _ in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False) if i in ring)
    return ring if ring.index(centre) <= 3 else [ring[0], *ring[:0:-1]]


def pucker(x: np.ndarray) -> tuple[float, float, float]:
    """Cremer-Pople amplitude Q and angles theta and phi (degrees) of a six-membered ring; theta 0 and 180: chairs."""
    r = x - x.mean(0)
    j = np.arange(6)
    a, b = (np.sin(2 * np.pi * j / 6) @ r), (np.cos(2 * np.pi * j / 6) @ r)
    n = np.cross(a, b)
    z = r @ (n / np.linalg.norm(n))
    c, s = np.sqrt(1 / 3) * z @ np.cos(4 * np.pi * j / 6), -np.sqrt(1 / 3) * z @ np.sin(4 * np.pi * j / 6)
    q2, q3 = np.hypot(c, s), np.sqrt(1 / 6) * float(z @ (-1.0) ** j)
    return float(np.hypot(q2, q3)), float(np.degrees(np.arctan2(q2, q3))), float(np.degrees(np.arctan2(s, c)) % 360)


def amide_atoms(smiles: str, ring: list[int]) -> list[int]:
    """O=C-N-C(ring), with the ring neighbour of the nitrogen on the side of the stereocentre."""
    mol = Chem.MolFromSmiles(smiles)
    o, c, n = mol.GetSubstructMatch(Chem.MolFromSmarts("O=C(C=C)[NX3]"))[:2] + (ring[0],)
    return [o, c, n, ring[1]]


def features(x: np.ndarray, ring: list[int], amide: list[int]) -> tuple[float, int]:
    """Puckering angle theta of the ring, and 1 if the amide oxygen lies on the side of the stereocentre, else 0."""
    p = x[amide]
    u, v, w = p[1] - p[0], p[2] - p[1], p[3] - p[2]
    m, n = np.cross(u, v), np.cross(v, w)
    cos = float(m @ n / np.linalg.norm(m) / np.linalg.norm(n))
    return pucker(x[ring])[1], int(cos > 0)


def trace(job: tuple) -> dict:
    """The loop of ``grafting.run`` for one seed, with a record of every step."""
    smiles, label, seed = job
    rate, n_starts = ARMS[label]
    system = _system(smiles)
    heavy, right, ring = system.heavy_idx, isomer_check(smiles), ring_atoms(smiles)
    amide = amide_atoms(smiles, ring)
    proposal = build_proposal("gauss-corr", system.dof_coordinates(3), np.deg2rad(60.0), 4.0, seed=seed, n_steps=BUDGET)
    rng = np.random.default_rng([seed, zlib.crc32(b"gauss-corr")])
    graft_rng = np.random.default_rng([seed, GRAFT_STREAM])
    start_rng = np.random.default_rng([seed, START_STREAM])
    xyz, e, _ = system.minimize(_start(system, seed))
    best, states, events = [e], [(e, *features(xyz[heavy], ring, amide))], []
    for step in range(1, BUDGET + 1):
        if step < n_starts:
            trial, e_t, _ = system.minimize(system.embed_random(int(start_rng.integers(1, 2**31 - 1)), False))
            if right(trial[heavy]) and e_t < e:
                xyz, e = trial, e_t
            best.append(min(best[-1], e))
            states.append((e, *features(xyz[heavy], ring, amide)))
            continue
        delta = proposal.sample(rng)
        graft = rate > 0 and graft_rng.random() < rate
        fresh = None
        if graft:
            g = int(graft_rng.integers(1, 2**31 - 1))
            fresh = system.embed_random(g, False)
            raw = system.apply_delta(system.graft(xyz, g, False), delta)
        else:
            raw = system.apply_delta(xyz, delta)
        trial, e_t, _ = system.minimize(raw)
        ok = right(trial[heavy])
        best.append(min(best[-1], e_t) if ok else best[-1])
        if ok and (e_t <= e or rng.random() < np.exp(-(e_t - e))):
            if graft:
                events.append({"step": step, "e": [e, e_t], "xyz": np.stack([xyz, fresh, raw, trial])})
            xyz, e = trial, e_t
        states.append((e, *features(xyz[heavy], ring, amide)))
    return {"key": (MOL, label, seed), "best": np.array(best), "states": np.array(states), "events": events}


def main() -> None:
    info = molecules("confirm")[MOL]
    smiles, ring = info["smiles"], ring_atoms(info["smiles"])
    amide = amide_atoms(smiles, ring)
    jobs = [(smiles, lab, s) for s in SEEDS for lab in ARMS]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()) as pool:
        runs = list(pool.map(trace, jobs))
    stored = {r["key"]: r for r in load("starts") if r["key"][0] == MOL}
    worst = max(float(np.abs(r["best"] - stored[r["key"]]["best_trace"]).max()) for r in runs)
    assert worst < 1e-6, f"not the stored runs: energies differ by {worst}"

    # the pooled low-energy minima of all searches of this molecule, with the runs that found them
    recs = list(stored.values())
    e = np.concatenate([r["low"][0] for r in recs])
    x = np.concatenate([r["low"][1] for r in recs]).astype(float)
    who = np.repeat(np.arange(len(recs)), [len(r["low"][0]) for r in recs])
    order = np.argsort(e, kind="stable")
    order = order[e[order] <= e.min() + 3.0]
    e, x, who = e[order], x[order], who[order]
    rep = deduplicate(e, x, SymmetryRMSD(Chem.MolFromSmiles(smiles)))
    minima = []
    for k in np.flatnonzero(rep == np.arange(len(rep))):
        found = {recs[w]["key"][1:] for w in who[rep == k]}
        theta, side = features(x[k], ring, amide)
        minima.append(
            {
                "e": float(e[k] - e[0]),
                "theta": theta,
                "amide": side,
                "runs": {lab: sum(a == lab for a, _ in found) for lab in ARMS},
            }
        )
    # the graft shown: the first accepted one, in the runs from one default geometry, that changes both the kind of ring
    # shape and the amide rotamer and lowers the energy
    heavy = _system(smiles).heavy_idx
    shown = None
    for r in runs:
        for ev in r["events"]:
            (t0, s0), (t1, s1) = (features(ev["xyz"][i][heavy], ring, amide) for i in (0, 3))
            if shown is None and r["key"][1] == "graft" and abs(t1 - t0) > 45 and s0 != s1 and ev["e"][1] < ev["e"][0]:
                shown = {
                    "seed": r["key"][2],
                    "step": ev["step"],
                    "energies": ev["e"],
                    "theta": [t0, t1],
                    "amide": [s0, s1],
                }
                np.savez_compressed(OUT / "example_structures.npz", xyz=ev["xyz"].astype(np.float32))
    out = {
        "molecule": MOL,
        "smiles": smiles,
        "ring_atoms": ring,
        "amide_atoms": amide,
        "largest_energy_difference_to_stored_runs": worst,
        "shown": shown,
        "minima": minima,
        "runs": {
            lab: [
                {
                    "seed": r["key"][2],
                    "energy": r["states"][:, 0].round(3).tolist(),
                    "theta": r["states"][:, 1].round(1).tolist(),
                    "amide": r["states"][:, 2].astype(int).tolist(),
                }
                for r in runs
                if r["key"][1] == lab
            ]
            for lab in ARMS
        },
    }
    (OUT / "example.json").write_text(json.dumps(out))
    print(len(minima), "minima; largest difference", worst, "shown", shown)


def curves() -> None:
    """Mean coverage of every new drug molecule against the number of relaxations, for the gallery.

    Molecules with a puckered ring: runs from the lowest of ten geometries (better starts). The others were run from one
    default geometry only.
    """
    from analyse_ringgraft import score

    mols = molecules("confirm")
    jobs: dict = {}
    for phase, puckered, arms in (
        ("starts", True, {"plain-10": "plain", "graft-10": "graft"}),
        ("confirm", False, {"plain": "plain", "graft": "graft"}),
    ):
        for r in load(phase):
            if mols[r["key"][0]]["puckered"] == puckered:
                jobs.setdefault(r["key"][0], ([], arms))[0].append(r)
    with ProcessPoolExecutor(6) as pool:
        scored = pool.map(score, [(m, mols[m]["smiles"], rs) for m, (rs, _) in jobs.items()])
    out = {}
    for s, (_, arms) in zip(scored, jobs.values(), strict=True):
        by: dict = {}
        for (lab, _), v in s["rows"].items():
            if lab in arms:
                by.setdefault(arms[lab], []).append(v["curve"])
        out[s["molecule"]] = {lab: np.mean(c, axis=0).round(4).tolist() for lab, c in by.items()}
    (OUT / "curves.json").write_text(json.dumps({"step": 10, "curves": out}))
    print(len(out), "molecules")


if __name__ == "__main__":
    curves() if sys.argv[1:] == ["curves"] else main()
