"""Torsion basin hopping that also moves rings, by grafting the current torsions onto fresh ETKDG geometries.

A torsion kick cannot change a ring conformation except by accident. With probability ``rate`` a step therefore keeps
the current torsions and redraws everything else (``TorsionSystem.graft``), or proposes an independent geometry. The
relaxation, the Metropolis test and the archive are those of ``perlin_mole.search.basin_hopping``, which stays
untouched because its checksum belongs to the frozen equivalence run. With ``rate = 0`` this loop gives the same result
as that function.
"""

from __future__ import annotations

import time
import zlib

import numpy as np
from rdkit import Chem
from rdkit.Geometry import Point3D

from perlin_mole.benchmark import _start, _system
from perlin_mole.isomers import cip_labels
from perlin_mole.proposals import build_proposal
from perlin_mole.search import ConformerArchive, SymmetryRMSD

GRAFT_STREAM = 0x67726166
START_STREAM = 0x73746172


def isomer_check(smiles: str):
    """``f(heavy_xyz) -> bool``: the structure is the input stereoisomer, double bonds and ring centres included.

    The CIP comparison used so far covers tetrahedral centres with an R or S label. It misses E/Z isomers and rings
    whose centres are only pseudo-asymmetric, such as cis- and trans-1,3-disubstituted cyclobutane.
    """
    ref = Chem.MolFromSmiles(smiles)

    def check(heavy_xyz: np.ndarray) -> bool:
        mol = Chem.MolFromSmiles(smiles)
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, p in enumerate(np.asarray(heavy_xyz, dtype=float)):
            conf.SetAtomPosition(i, Point3D(*p))
        mol.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
        return mol.HasSubstructMatch(ref, useChirality=True)

    return check


def has_puckered_ring(smiles: str) -> bool:
    """True if a ring has at least three sp3 atoms (the split used for the experimental structures)."""
    m = Chem.MolFromSmiles(smiles)
    sp3 = Chem.HybridizationType.SP3
    return any(sum(m.GetAtomWithIdx(i).GetHybridization() == sp3 for i in r) >= 3 for r in m.GetRingInfo().AtomRings())


def run(
    smiles: str,
    method: str,
    seed: int,
    n_steps: int,
    rate: float = 0.0,
    kick: bool = False,
    keep: float = 1.0,
    sigma_deg: float = 60.0,
    corr_length: float = 4.0,
    kT: float = 1.0,
    n_full: int = 5,
    n_starts: int = 1,
    small_rings: bool = False,
    strict: bool = False,
    pool: int = 0,
) -> dict:
    """One search from the start shared by all methods of a seed. ``method`` is ``etkdg`` or a kick of ``proposals``.

    Structures whose stereocentres differ from the input are rejected for every method. Grafts have a random stream of
    their own. Kicks share theirs with the Metropolis test, as in ``basin_hopping``, so arms that differ only in
    ``rate`` have the same start and the same first kick, but their kicks differ once their acceptance tests do.
    A fraction ``keep`` of the grafts carries the current torsions over. The others are independent ETKDG proposals,
    which bring new rings and new torsions at once; they never get a kick.
    The search starts from the lowest of ``n_starts`` relaxed embeddings; those after the first are steps 1, 2, ... of
    the budget. ``small_rings`` is passed to ETKDG for starts and moves. ``strict`` replaces the CIP check by
    ``isomer_check``. With ``pool > 0`` only the first ``pool`` grafts generate a new geometry; the later ones reuse
    one of these at random, which saves most of the cost of the embeddings.
    All-atom coordinates are returned for the ``n_full`` lowest minima, for re-scoring with other energy models.
    """
    system = _system(smiles)
    heavy = system.heavy_idx
    ref = cip_labels(smiles)
    archive = ConformerArchive(SymmetryRMSD(system.heavy_mol()))
    proposal = None
    if method != "etkdg":
        coords = system.dof_coordinates(3)
        proposal = build_proposal(method, coords, np.deg2rad(sigma_deg), corr_length, seed=seed, n_steps=n_steps)
    rng = np.random.default_rng([seed, zlib.crc32(method.encode())])
    graft_rng = np.random.default_rng([seed, GRAFT_STREAM])

    if strict:
        right = isomer_check(smiles)
    else:
        right = lambda x: not ref or cip_labels(smiles, x) == ref  # noqa: E731
    start = system.embed_random(10_000 + seed, small_rings) if small_rings else _start(system, seed)
    c0 = time.process_time()
    xyz, e, _ = system.minimize(start)
    archive.add(xyz[heavy], e, 0)
    full = {0: xyz}  # all-atom coordinates of the archived minima, by step
    best, cpu = [e], [time.process_time() - c0]
    count = {"grafts": 0, "grafts_accepted": 0, "accepted": 0, "rejected_stereo": 0, "unconverged": 0}
    start_rng = np.random.default_rng([seed, START_STREAM])
    stock: list[np.ndarray] = []
    for step in range(1, n_steps + 1):
        graft = False
        if step < n_starts and proposal is not None:
            trial, e_t, conv = system.minimize(system.embed_random(int(start_rng.integers(1, 2**31 - 1)), small_rings))
            count["unconverged"] += not conv
            if right(trial[heavy]):
                if archive.add(trial[heavy], e_t, step):
                    full[step] = trial
                if e_t < e:
                    xyz, e = trial, e_t
            else:
                count["rejected_stereo"] += 1
            best.append(min(best[-1], e))
            cpu.append(time.process_time() - c0)
            continue
        if proposal is None:
            trial = system.embed_random(seed * 1_000_003 + step, small_rings)
        else:
            delta = proposal.sample(rng)
            graft = rate > 0 and graft_rng.random() < rate
            if graft:
                g = int(graft_rng.integers(1, 2**31 - 1))
                if keep >= 1 or (keep > 0 and graft_rng.random() < keep):
                    fresh = None
                    if pool > 0:
                        if len(stock) < pool:
                            stock.append(system.embed_random(g, small_rings))
                            fresh = stock[-1]
                        else:
                            fresh = stock[g % pool]
                    trial = system.graft(xyz, g, small_rings, fresh)
                    trial = system.apply_delta(trial, delta) if kick else trial
                else:
                    trial = system.embed_random(g, small_rings)
            else:
                trial = system.apply_delta(xyz, delta)
        trial, e_t, conv = system.minimize(trial)
        count["grafts"] += graft
        count["unconverged"] += not conv
        if not right(trial[heavy]):
            count["rejected_stereo"] += 1
            best.append(best[-1])
        else:
            if archive.add(trial[heavy], e_t, step):
                full[step] = trial
            best.append(min(best[-1], e_t))
            if proposal is not None and (e_t <= e or rng.random() < np.exp(-(e_t - e) / kT)):
                xyz, e = trial, e_t
                count["accepted"] += 1
                count["grafts_accepted"] += graft
        cpu.append(time.process_time() - c0)
    lowest = sorted(archive.minima, key=lambda m: m.energy)[:n_full]
    return {
        "full": [(m.energy, full[m.step], m.step) for m in lowest],
        "minima": [(m.energy, m.heavy_xyz, m.step) for m in archive.minima],
        "best_trace": np.array(best),
        "cpu": np.array(cpu),
        **count,
    }
