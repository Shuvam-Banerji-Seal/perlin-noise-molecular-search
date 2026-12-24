"""Ring grafts: torsions survive a graft, a rate of zero is the original search, streams stay paired."""

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from perlin_mole.benchmark import Task, _system, run_task
from perlin_mole.grafting import has_puckered_ring, isomer_check, run

MORPHOLINE = "CCOc1ccc(CN2CCOCC2)cc1"


def ring_state(system, xyz):
    """The six torsions of the morpholine ring, in degrees."""
    mol = Chem.MolFromSmiles(MORPHOLINE)
    ring = next(r for r in mol.GetRingInfo().AtomRings() if not mol.GetAtomWithIdx(r[0]).GetIsAromatic())
    conf = system._load(xyz)
    return np.array([rdMolTransforms.GetDihedralDeg(conf, *[ring[(i + j) % 6] for j in range(4)]) for i in range(6)])


def test_graft_keeps_torsions_and_changes_the_rest():
    system = _system(MORPHOLINE)
    xyz = system.minimize(system.embed_random(1))[0]
    before = system.torsion_values(xyz)
    rings = []
    for seed in range(1, 9):
        new = system.graft(xyz, seed)
        delta = np.angle(np.exp(1j * (system.torsion_values(new) - before)))
        assert np.abs(delta).max() < 1e-6
        rings.append(np.sign(ring_state(system, new)))
    assert len({tuple(r) for r in rings}) > 1  # the ring conformation is redrawn


def test_graft_is_reproducible():
    system = _system(MORPHOLINE)
    xyz = system.minimize(system.embed_random(1))[0]
    assert np.array_equal(system.graft(xyz, 5), system.graft(xyz, 5))


@pytest.mark.parametrize("method", ["gauss-corr", "perlin", "etkdg"])
def test_zero_rate_is_the_original_search(method):
    new = run(MORPHOLINE, method, 3, 25)
    old = run_task(Task("m", MORPHOLINE, method, 3, 25, 60.0, 4.0, 1.0, True))
    assert np.allclose(new["best_trace"], old["best_trace"], atol=1e-9)
    assert [m[2] for m in new["minima"]] == [m[2] for m in old["minima"]]
    assert new["grafts"] == 0


def test_rate_and_returned_structures():
    r = run(MORPHOLINE, "gauss-corr", 0, 60, rate=0.25, kick=True, keep=0.5)
    assert 5 <= r["grafts"] <= 27
    assert r["grafts_accepted"] <= r["accepted"]
    assert len(r["cpu"]) == len(r["best_trace"]) == 61
    assert np.all(np.diff(r["cpu"]) >= 0)
    system = _system(MORPHOLINE)
    for e, xyz, step in r["full"]:
        assert system.energy(xyz) == pytest.approx(e, abs=1e-6)
        heavy = next(m[1] for m in r["minima"] if m[2] == step)
        assert np.allclose(heavy, xyz[system.heavy_idx])


def test_pool_of_geometries(monkeypatch):
    """A large pool changes nothing; a small one embeds only that many geometries."""
    new = run(MORPHOLINE, "gauss-corr", 1, 40, rate=0.5, kick=True)
    same = run(MORPHOLINE, "gauss-corr", 1, 40, rate=0.5, kick=True, pool=100)
    assert np.array_equal(new["best_trace"], same["best_trace"])
    system = _system(MORPHOLINE)
    calls = []
    embed = type(system).embed_random
    monkeypatch.setattr(type(system), "embed_random", lambda self, *a: calls.append(a) or embed(self, *a))
    r = run(MORPHOLINE, "gauss-corr", 1, 40, rate=0.5, kick=True, pool=3)
    assert r["grafts"] > 3
    assert len(calls) - 3 <= 1  # the start may come from the same function


def test_best_of_several_starts():
    one = run(MORPHOLINE, "gauss-corr", 1, 12, n_starts=1)
    ten = run(MORPHOLINE, "gauss-corr", 1, 12, n_starts=10)
    assert len(ten["best_trace"]) == len(one["best_trace"]) == 13  # the extra starts count towards the budget
    assert one["best_trace"][0] == ten["best_trace"][0]
    assert ten["accepted"] <= 3  # steps 1-9 are starts, only 10-12 are moves


@pytest.mark.parametrize(
    ("smiles", "other"),
    [
        ("C/C=C/CO", "C/C=C\\CO"),  # E/Z
        ("C[C@H]1C[C@@H](O)C1", "C[C@H]1C[C@H](O)C1"),  # cis/trans cyclobutane, no R/S labels
        ("C[C@H](O)CC", "C[C@@H](O)CC"),  # tetrahedral centre
    ],
    ids=["double-bond", "ring", "centre"],
)
def test_isomer_check(smiles, other):
    def heavy(smi):
        system = _system(smi)
        return system.minimize(system.embed_random(1))[0][system.heavy_idx]

    assert isomer_check(smiles)(heavy(smiles))
    assert not isomer_check(smiles)(heavy(other))  # same atom order in both SMILES


def test_puckered_ring_definition():
    assert has_puckered_ring(MORPHOLINE)
    assert not has_puckered_ring("CCCCOc1ccccc1")
    assert not has_puckered_ring("c1ccc2c(c1)OCO2")  # one sp3 ring atom


def test_batched_lbfgs_finds_the_minimum_of_a_model(monkeypatch):
    """The optimiser itself, on a harmonic surface with a known minimum and padded atoms."""
    torch = pytest.importorskip("torch")
    from types import SimpleNamespace

    from perlin_mole import ani_search

    target = torch.arange(15, dtype=torch.float64).reshape(1, 5, 3) * 0.3
    stiff = torch.tensor([900.0, 40.0, 300.0], dtype=torch.float64) / ani_search.HARTREE_TO_KCAL

    def model(inputs):
        s, x = inputs
        return SimpleNamespace(energies=(stiff * ((x - target) ** 2) * (s >= 0)[..., None]).sum((1, 2)))

    monkeypatch.setattr(ani_search, "load_model", lambda device=None: (model, "cpu"))
    species = np.array([[6, 6, 6, 6, 6], [6, 6, 6, ani_search.PAD, ani_search.PAD]])
    rng = np.random.default_rng(0)
    start = target.numpy() + rng.normal(0, 0.5, (2, 5, 3))
    xyz, e, ok = ani_search.relax(species, start, fmax=1e-4)
    assert ok.all() and np.abs(e).max() < 1e-6
    assert np.allclose(xyz[0], target[0].numpy(), atol=1e-4)
    assert np.allclose(xyz[1, 3:], start[1, 3:])  # padding never moves
