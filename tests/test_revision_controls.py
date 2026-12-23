"""Exact kernel, space-time matched drift control and adaptive baseline."""

import numpy as np

from perlin_mole.noise import FractalNoise
from perlin_mole.noise.kernel import exact_correlation, octave_covariance, perlin_kernel
from perlin_mole.proposals import AdaptiveGaussianProposal, GaussianDriftProposal, PerlinFieldProposal, build_proposal

CHAIN = np.c_[np.arange(8.0), np.zeros((8, 2))]


def test_exact_kernel_matches_monte_carlo():
    rng = np.random.default_rng(0)
    radii = np.array([0.0, 0.5, 1.0, 2.0])
    num = np.zeros(len(radii))
    for seed in range(40):
        f = FractalNoise(3, octaves=2, period=64, seed=seed)
        y = rng.uniform(0, 64, (4000, 3))
        u = rng.standard_normal((4000, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        f0 = f(y)
        num += [np.mean(f0 * f(y + r * u)) for r in radii]
    assert np.allclose(num / num[0], perlin_kernel(radii), atol=0.02)
    assert np.isclose(num[0] / 40, 1.25 * octave_covariance(np.zeros(3)), rtol=0.03)


def test_exact_correlation_is_psd_and_close_to_calibration():
    k = exact_correlation(CHAIN, 4.0)
    assert np.allclose(np.diag(k), 1.0)
    assert np.linalg.eigvalsh(k).min() > -1e-6
    c = np.mean([PerlinFieldProposal(CHAIN, 1.0, 4.0, seed=s).correlation() for s in range(6)], axis=0)
    assert np.abs(c - k).max() < 0.05


def _autocorr(kicks: list[np.ndarray], lag: int) -> float:
    a = np.concatenate([k[: len(k) - lag].ravel() for k in kicks])
    b = np.concatenate([k[lag:].ravel() for k in kicks])
    return float(np.mean(a * b) / np.sqrt(np.mean(a**2) * np.mean(b**2)))


def test_drift_control_matches_perlin_at_all_lags():
    rng = np.random.default_rng(1)
    per, gau = [], []
    for s in range(60):
        p = PerlinFieldProposal(CHAIN, 1.0, 4.0, seed=s, drift=0.25, n_calibration=512)
        g = GaussianDriftProposal(CHAIN, 1.0, 4.0, 0.25, 120)
        per.append(np.array([p.sample(rng) for _ in range(120)]))
        gau.append(np.array([g.sample(rng) for _ in range(120)]))
    for lag in (1, 5, 15, 40):
        assert abs(_autocorr(per, lag) - _autocorr(gau, lag)) < 0.12
    assert abs(np.std(np.concatenate(gau)) - 1.0) < 0.1


def test_adaptive_learns_correlation_and_stays_in_bounds():
    rng = np.random.default_rng(2)
    p = AdaptiveGaussianProposal(3, 1.0)
    for _ in range(600):
        d = p.sample(rng)
        p.update(d, bool(d[0] * d[1] > 0), bool(d[0] * d[1] > 0))
    c = p._root @ p._root.T
    assert c[0, 1] > 0.3 and abs(c[0, 2]) < 0.3
    assert p.bounds[0] <= p._sigma <= p.bounds[1]
    assert isinstance(build_proposal("gauss-adaptive", CHAIN, 1.0, 4.0), AdaptiveGaussianProposal)
    assert isinstance(build_proposal("gauss-drift", CHAIN, 1.0, 4.0, n_steps=10), GaussianDriftProposal)


def test_reference_structures_have_the_published_stereochemistry():
    """(S)-(+)-ibuprofen: the corrected COD 2209438 coordinates, not the (R) set of the original deposition."""
    import json
    from pathlib import Path

    from rdkit import Chem

    data = Path(__file__).resolve().parents[1] / "data" / "experimental"
    manifest = json.loads((data / "manifest.json").read_text())
    assert manifest["ibuprofen-crystal"]["id"] == "2209438"
    for name in ("ibuprofen-crystal", "ibuprofen"):
        mol = Chem.MolFromMolFile(str(data / f"{name}.sdf"))
        Chem.AssignStereochemistryFrom3D(mol)
        assert [c for _, c in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)] == ["S"]
    for name, info in manifest.items():  # every stored 3-D structure agrees with its own SMILES
        mol = Chem.MolFromMolFile(str(data / info["file"]))
        Chem.AssignStereochemistryFrom3D(mol)
        assert Chem.MolToSmiles(mol) == Chem.CanonSmiles(info["smiles"]), name
