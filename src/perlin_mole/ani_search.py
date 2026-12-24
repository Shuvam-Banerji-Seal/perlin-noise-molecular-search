"""Basin hopping on the ANI-2x surface: many runs advance together, and the GPU relaxes all of them in one batch.

``relax`` is a batched L-BFGS minimiser for structures of different molecules (padded). ``search`` runs the moves of
``perlin_mole.grafting`` with ANI-2x instead of MMFF94 as the energy that is minimised and tested for acceptance. MMFF94
only cleans up the kicked geometry first, because ANI-2x is not defined for overlapping atoms.
"""

from __future__ import annotations

import zlib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from types import SimpleNamespace

import numpy as np

from perlin_mole.benchmark import _start, _system
from perlin_mole.grafting import GRAFT_STREAM
from perlin_mole.isomers import cip_labels
from perlin_mole.ml_judge import HARTREE_TO_KCAL
from perlin_mole.proposals import build_proposal

PAD = -1  # TorchANI ignores atoms of this species


_FAST: dict = {}


def load_model(device: str | None = None):
    """ANI-2x with its eight networks evaluated together: same energies as ``ml_judge``, fewer GPU calls.

    TorchANI's fused ensemble takes one structure. Atomic energies do not depend on each other once the atomic
    environments are known, so all atoms of a batch are passed as one structure and summed per molecule afterwards.
    """
    import torch
    import torchani

    device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    if device not in _FAST:
        base = torchani.models.ANI2x(periodic_table_index=True).to(device).double().to_infer_model()
        nnp = base.potentials["nnp"]

        def model(inputs):
            species, xyz = inputs
            elements = base.species_converter(species)
            aev = nnp.aev_computer(elements, xyz, None, None)
            atoms = nnp.neural_networks(elements.reshape(1, -1), aev.reshape(1, -1, aev.shape[-1]), True)
            return SimpleNamespace(energies=atoms.view_as(elements).sum(-1) + base.energy_shifter(elements))

        _FAST[device] = model
    return _FAST[device], device


def atomic_numbers(smiles: str) -> np.ndarray:
    return np.array([a.GetAtomicNum() for a in _system(smiles).mol.GetAtoms()])


def pad(zs: list[np.ndarray], xs: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    n = max(len(z) for z in zs)
    species, xyz = np.full((len(zs), n), PAD), np.zeros((len(zs), n, 3))
    for i, (z, x) in enumerate(zip(zs, xs, strict=True)):
        species[i, : len(z)], xyz[i, : len(z)] = z, x
    return species, xyz


def relax(
    species: np.ndarray,
    xyz: np.ndarray,
    fmax: float = 0.1,
    max_iter: int = 1000,
    memory: int = 12,
    max_move: float = 0.15,
    device: str | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batched L-BFGS with a cap on atomic moves. ``fmax`` in kcal/mol/A, energies in kcal/mol.

    A step that raises the energy is undone, halved and repeated without curvature memory. Finished structures leave
    the batch. Returns (coordinates, energies, converged).
    """
    import torch

    model, device = load_model(device)
    s = torch.tensor(species, dtype=torch.long, device=device)
    x = torch.tensor(xyz, dtype=torch.float64, device=device)
    b, n = s.shape

    def evaluate(idx, pos):
        pos = pos.detach().requires_grad_(True)
        e = model((s[idx], pos)).energies * HARTREE_TO_KCAL
        (g,) = torch.autograd.grad(e.sum(), pos)
        return e.detach(), torch.where((s[idx] == PAD)[..., None], 0.0, g)

    every = torch.arange(b, device=device)
    e, g = evaluate(every, x)
    hs = torch.zeros((memory, b, n, 3), dtype=torch.float64, device=device)
    hy, rho = torch.zeros_like(hs), torch.zeros((memory, b), dtype=torch.float64, device=device)
    gamma = torch.full((b,), 1e-3, dtype=torch.float64, device=device)  # inverse of a typical bond stiffness
    scale = torch.ones(b, dtype=torch.float64, device=device)
    active = g.norm(dim=-1).amax(-1) > fmax
    for it in range(max_iter):
        k = torch.nonzero(active).flatten()
        if not len(k):
            break
        # two-loop recursion; empty memory slots have rho = 0 and drop out
        q, alphas = g[k].clone(), []
        order = [(it - 1 - j) % memory for j in range(memory)]
        for j in order:
            a = rho[j, k] * (hs[j, k] * q).sum((1, 2))
            alphas.append(a)
            q -= a[:, None, None] * hy[j, k]
        q *= gamma[k][:, None, None]
        for j, a in zip(reversed(order), reversed(alphas), strict=True):
            q += (a - rho[j, k] * (hy[j, k] * q).sum((1, 2)))[:, None, None] * hs[j, k]
        longest = q.norm(dim=-1).amax(-1)
        step = -q * (scale[k] * torch.clamp(max_move / (longest + 1e-300), max=1.0))[:, None, None]
        e_new, g_new = evaluate(k, x[k] + step)
        ok = e_new <= e[k] + 1e-7
        y = g_new - g[k]
        sy = (step * y).sum((1, 2))
        slot = it % memory
        keep = ok & (sy > 1e-12)
        hs[slot, k], hy[slot, k] = step, y
        rho[slot, k] = torch.where(keep, 1.0 / sy, 0.0)
        gamma[k] = torch.where(keep, sy / (y * y).sum((1, 2)).clamp(min=1e-300), gamma[k])
        bad = k[~ok]
        rho[:, bad] = 0.0
        gamma[bad] = 1e-3
        scale[k] = torch.where(ok, 1.0, scale[k] * 0.5)
        good = k[ok]
        x[good] += step[ok]
        e[good], g[good] = e_new[ok], g_new[ok]
        active[k] = (g[k].norm(dim=-1).amax(-1) > fmax) & (scale[k] > 1e-6)
    done = g.norm(dim=-1).amax(-1) <= fmax
    return x.cpu().numpy(), e.cpu().numpy(), done.cpu().numpy()


@dataclass
class Run:
    """State of one search. The random streams are those of ``grafting.run``."""

    key: tuple
    smiles: str
    method: str
    seed: int
    rate: float
    kick: bool
    keep: float
    n_steps: int
    xyz: np.ndarray | None = None
    energy: float = np.inf
    minima: list = field(default_factory=list)  # (energy, heavy-atom coordinates, step), not de-duplicated
    trace: list = field(default_factory=list)
    accepted: int = 0
    rejected_stereo: int = 0

    def __post_init__(self) -> None:
        coords = _system(self.smiles).dof_coordinates(3)
        self.proposal = build_proposal(self.method, coords, np.deg2rad(60.0), 4.0, seed=self.seed, n_steps=self.n_steps)
        self.rng = np.random.default_rng([self.seed, zlib.crc32(self.method.encode())])
        self.graft_rng = np.random.default_rng([self.seed, GRAFT_STREAM])
        self.numbers = atomic_numbers(self.smiles)
        self.heavy = _system(self.smiles).heavy_idx
        self.labels = cip_labels(self.smiles)

    def move(self) -> tuple:
        delta = self.proposal.sample(self.rng)
        if self.rate > 0 and self.graft_rng.random() < self.rate:
            g = int(self.graft_rng.integers(1, 2**31 - 1))
            if self.keep >= 1 or (self.keep > 0 and self.graft_rng.random() < self.keep):
                return self.smiles, self.xyz, delta if self.kick else None, g
            return self.smiles, None, None, g
        return self.smiles, self.xyz, delta, None

    def update(self, step: int, xyz: np.ndarray, energy: float, kT: float) -> None:
        ok = not self.labels or cip_labels(self.smiles, xyz[self.heavy]) == self.labels
        if ok:
            self.minima.append((float(energy), xyz[self.heavy].astype(np.float32), step))
            if energy <= self.energy or self.rng.random() < np.exp(-(energy - self.energy) / kT):
                self.xyz, self.energy = xyz, float(energy)
                self.accepted += 1
        else:
            self.rejected_stereo += 1
        best = self.trace[-1] if self.trace else np.inf
        self.trace.append(min(best, float(energy)) if ok else best)


def prepare(job: tuple) -> np.ndarray:
    """Build one trial geometry and remove its clashes with MMFF94 (runs in a CPU worker)."""
    smiles, xyz, delta, graft = job
    system = _system(smiles)
    if graft is not None:
        xyz = system.embed_random(graft) if xyz is None else system.graft(xyz, graft)
    if delta is not None:
        xyz = system.apply_delta(xyz, delta)
    return system.minimize(xyz)[0]


def start(job: tuple) -> np.ndarray:
    smiles, seed = job
    system = _system(smiles)
    return system.minimize(_start(system, seed))[0]


def search(
    runs: list[Run], n_steps: int, kT: float = 1.0, jobs: int = 8, batch: int = 400, first: int = 0, log=None
) -> None:
    """Advance all runs together for ``n_steps`` relaxations each, from step ``first`` when resuming."""

    def energies(trials: list[np.ndarray]) -> list[tuple[np.ndarray, float]]:
        out = []
        for i in range(0, len(trials), batch):
            part = runs[i : i + batch]
            xyz, e, _ = relax(*pad([r.numbers for r in part], trials[i : i + batch]), max_iter=400)
            out += [(x[: len(r.numbers)], en) for r, x, en in zip(part, xyz, e, strict=True)]
        return out

    with ProcessPoolExecutor(jobs) as pool:
        for step in range(first, n_steps + 1):
            if step == 0:
                trials = list(pool.map(start, [(r.smiles, r.seed) for r in runs], chunksize=4))
            else:
                trials = list(pool.map(prepare, [r.move() for r in runs], chunksize=4))
            for r, (x, e) in zip(runs, energies(trials), strict=True):
                r.update(step, x, e, kT)
            if log:
                log(step)
