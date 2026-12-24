"""Generate every figure of the study from the saved results in results/ (written to figures/).

Usage: uv run --extra plot python scripts/make_figures.py
Figures whose inputs are missing are skipped with a message.
"""

from __future__ import annotations

import json
import pickle
import re
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from perlin_mole.benchmark import MOLECULES
from perlin_mole.chem import TorsionSystem
from perlin_mole.landscape import gradient_correlation
from perlin_mole.noise import FractalNoise
from perlin_mole.proposals import CorrelatedGaussianProposal, PerlinFieldProposal

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 8,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8,
        "legend.fontsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 600,  # raster parts (imshow) of the vector PDFs: ACS asks >= 300 dpi
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    }
)
C_PERLIN, C_GCORR, C_IID, C_RESET, C_ETKDG = "#c0392b", "#2471a3", "#7f8c8d", "#b9770e", "#1c1c1c"
PALETTE_L = {2.0: "#1b9e77", 4.0: "#d95f02", 8.0: "#7570b3"}
NICE = {
    "ala1": "alanine dipeptide",
    "decane": "n-decane",
    "tetraglyme": "tetraglyme",
    "ala3": "Ac-(Ala)$_3$-NHMe",
    "imatinib": "imatinib",
}


KCAL = "kcal mol$^{-1}$"
PLAIN = {  # program names -> names used in the text
    "etkdg": "ETKDG",
    "reset": "reset",
    "gauss-iid": "independent",
    "gauss-corr": "matched Gaussian",
    "perlin": "Perlin",
    "gauss-ar1": "Gaussian, one-step memory",
    "gauss-drift": "Gaussian, full memory",
    "perlin-drift": "drifting Perlin noise",
    "gauss-anneal": "matched Gaussian, coarse-to-fine",
    "perlin-anneal": "Perlin, coarse-to-fine",
}


def plain(label: str, length: bool = True) -> str:
    """'gauss-corr(L=4)' -> 'matched Gaussian, $L$ = 4'."""
    name, _, L = label.rstrip(")").partition("(L=")
    return PLAIN[name] + (f", $L$ = {L}" if L and length else "")


_PANEL = re.compile(r"^\(([a-z])\)\s*(.*)$", re.S)


def _bold_panel_labels(fig) -> None:
    """Scientific Reports style: '(a) title' -> bold 'a' followed by the title."""
    for ax in fig.axes:
        m = _PANEL.match(ax.get_title())
        if m:
            ax.title.set_text(rf"$\mathbf{{{m.group(1)}}}$  {m.group(2)}")  # keeps size and pad


def save(fig, name: str) -> None:
    _bold_panel_labels(fig)
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=200)
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------- molecules (2-D)
def fig_molecules() -> None:
    mols, legends, hl_atoms, hl_bonds = [], [], [], []
    for name, smi in MOLECULES.items():
        s = TorsionSystem.from_smiles(smi)
        m = Chem.MolFromSmiles(smi)
        bonds = [m.GetBondBetweenAtoms(j, k).GetIdx() for _, j, k, _ in s.torsions]
        atoms = sorted({a for _, j, k, _ in s.torsions for a in (j, k)})
        mols.append(m)
        legends.append(f"{NICE[name].replace('$_3$', '3')}  ({s.n_dof} rotatable torsions)")
        hl_atoms.append(atoms)
        hl_bonds.append(bonds)
    d = rdMolDraw2D.MolDraw2DSVG(4 * 420, 330, 420, 330)
    opts = d.drawOptions()
    opts.legendFontSize = 22
    opts.highlightBondWidthMultiplier = 14
    opts.setHighlightColour((0.98, 0.72, 0.62, 1.0))
    d.DrawMolecules(mols, legends=legends, highlightAtoms=hl_atoms, highlightBonds=hl_bonds)
    d.FinishDrawing()
    svg = FIG / "molecules.svg"
    svg.write_text(d.GetDrawingText())
    for fmt in ("pdf", "png"):
        subprocess.run(["rsvg-convert", "-f", fmt, "-o", str(FIG / f"molecules.{fmt}"), str(svg)], check=True)
    print("wrote molecules")


# ---------------------------------------------------------------- Perlin field + kicks
def fig_field() -> None:
    s = TorsionSystem.from_smiles(MOLECULES["tetraglyme"])
    coords = s.dof_coordinates(3)
    L = 4.0
    rng = np.random.default_rng(7)
    fig = plt.figure(figsize=(7.0, 4.4))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1, 1], hspace=0.6, wspace=0.55)

    ax = fig.add_subplot(gs[:, 0])
    field = FractalNoise(2, octaves=2, period=64, seed=0)
    g = np.linspace(0, 8, 400)
    X, Y = np.meshgrid(g, g)
    Z = field(np.stack([X, Y], -1))
    ax.imshow(Z, origin="lower", extent=(0, 8, 0, 8), cmap="RdBu_r", vmin=-0.6, vmax=0.6)
    theta = 0.6
    pts = coords[:, 0] / L
    px, py = (
        1.2 + pts * np.cos(theta) - pts.min() * np.cos(theta),
        2.0 + pts * np.sin(theta) - pts.min() * np.sin(theta),
    )
    ax.plot(px, py, "-", color="k", lw=1)
    ax.scatter(
        px, py, s=22, c=field(np.stack([px, py], -1)), cmap="RdBu_r", vmin=-0.6, vmax=0.6, edgecolor="k", zorder=3
    )
    white = {"boxstyle": "round,pad=0.15", "fc": "w", "ec": "none", "alpha": 0.85}
    for i, off in ((0, (5, 5)), (len(px) - 1, (-8, -13))):
        ax.annotate(
            f"torsion {i + 1}", (px[i], py[i]), textcoords="offset points", xytext=off, fontsize=6.5, bbox=white
        )
    ax.set_title("(a) Perlin noise read at\nthe 12 torsion positions")
    ax.set_xticks([])
    ax.set_yticks([])

    perlin = PerlinFieldProposal(coords, sigma=np.deg2rad(60), corr_length=L, seed=0)
    gauss = CorrelatedGaussianProposal.matched_to(perlin)
    idx = np.arange(1, s.n_dof + 1)
    for col, (prop, title, c) in enumerate(
        [(perlin, "(b) Perlin kicks", C_PERLIN), (gauss, "(c) matched Gaussian kicks", C_GCORR)]
    ):
        ax = fig.add_subplot(gs[0, 1 + col])
        for k in range(3):
            ax.plot(idx, np.rad2deg(prop.sample(rng)), "-o", ms=2.5, lw=1, color=c, alpha=1 - 0.3 * k)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_ylim(-190, 190)
        ax.set_xlabel("torsion number along the chain")
        ax.set_ylabel("change of torsion (deg)")
        ax.set_title(title)

    ax = fig.add_subplot(gs[1, 1])
    dist = np.abs(coords[:, None, 0] - coords[None, :, 0])
    for Lc in (2.0, 4.0, 8.0):
        C = PerlinFieldProposal(coords, sigma=1.0, corr_length=Lc, seed=0).correlation()
        ds = np.arange(0, 8)
        ax.plot(ds, [C[np.isclose(dist, d)].mean() for d in ds], "-o", ms=3, color=PALETTE_L[Lc], label=f"{Lc:g}")
    ax.plot(ds, [0.0] * len(ds), color="0.7", lw=0.6)
    ax.set_xlabel("distance between torsions (bonds)")
    ax.set_ylabel("correlation")
    ax.set_title("(d) correlation between torsions")
    ax.legend(frameon=False, title="$L$ (bonds)", title_fontsize=7, handlelength=1.6)

    ax = fig.add_subplot(gs[1, 2])
    cal = perlin._calibration.ravel()
    bins = np.linspace(-4, 4, 61)
    ax.hist(cal, bins=bins, density=True, color=C_PERLIN, alpha=0.55, label="Perlin")
    z = np.linspace(-4, 4, 200)
    ax.plot(z, np.exp(-z * z / 2) / np.sqrt(2 * np.pi), color=C_GCORR, lw=1.4, label="Gaussian")
    ax.set_xlabel(r"change / kick size $\sigma$")
    ax.set_ylabel("probability density")
    ax.set_title("(e) change of one torsion")
    ax.set_ylim(0, 0.62)
    ax.legend(frameon=False, loc="upper center", fontsize=7, ncol=2, columnspacing=1.0, handlelength=1.4)
    save(fig, "field")


# ---------------------------------------------------------------- Perlin landscape over the torsion angles
def fig_landscape() -> None:
    path = RES / "landscape.txt"
    if not path.exists():
        print("skip landscape")
        return
    rows = [ln.split() for ln in path.read_text().splitlines()[2:] if ln.strip()]
    n = np.array([int(r[0]) for r in rows])
    us = np.array([float(r[1]) for r in rows])
    corr = np.array([float(r[2]) if r[2] != "nan" else np.nan for r in rows])
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.3))
    ax = axes[0]
    ax.semilogy(n, us, "o-", color=C_PERLIN, ms=3, label="measured")
    ax.semilogy(n, us[5] * 2.0 ** (n - n[5]) * (n / n[5]), "--", color="0.5", lw=1, label=r"$\propto n\,2^n$")
    ax.axhline(14e3, color=C_GCORR, lw=0.8, ls=":")
    ax.text(1.0, 17e3, "one relaxation (n-decane)", fontsize=6.5, color=C_GCORR)
    ax.set_xlabel("number of torsions $n$")
    ax.set_ylabel(r"time per evaluation ($\mu$s)")
    ax.set_title("(a) cost of the noise")
    ax.legend(frameon=False, loc="lower right")
    ax = axes[1]
    ax.plot(n, corr, "o-", color=C_PERLIN, ms=3, label="largest |correlation|")
    ax.fill_between(n, 0, 3 / np.sqrt(4000), color="0.85", label="sampling error (3 s.e.)")
    ax.set_ylim(0, 0.3)
    ax.set_xlabel("number of torsions $n$")
    ax.set_ylabel("correlation of two slopes")
    ax.set_title("(b) slopes are uncorrelated")
    ax.legend(frameon=False, fontsize=6.5)
    ax = axes[2]
    C = gradient_correlation(6, n_points=20000)
    im = ax.imshow(C, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xlabel("torsion")
    ax.set_ylabel("torsion")
    ax.set_title("(c) slopes for six torsions")
    ax.set_xticks(range(6), range(1, 7))
    ax.set_yticks(range(6), range(1, 7))
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="correlation")
    fig.tight_layout()
    save(fig, "landscape")


# ---------------------------------------------------------------- coverage curves (sigma=60)
def _report(name: str) -> dict | None:
    p = RES / name / "report.json"
    return json.loads(p.read_text()) if p.exists() else None


def fig_coverage() -> None:
    rep = _report("sigma60") or _report("main")
    if rep is None:
        print("skip coverage")
        return
    cps = rep["config"]["checkpoints"]
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.35), sharey=True)
    for ax, (mol, r) in zip(axes, rep["molecules"].items(), strict=True):
        for label, curve in r["coverage_curves"].items():
            if label in ("etkdg", "reset", "gauss-iid"):
                c = {"etkdg": C_ETKDG, "reset": C_RESET, "gauss-iid": C_IID}[label]
                style = {"etkdg": "-", "reset": "-.", "gauss-iid": ":"}[label]
                ax.plot(cps, curve, color=c, lw=1.1, ls=style, label=plain(label))
            else:
                L = float(label.split("L=")[1].rstrip(")"))
                ax.plot(
                    cps,
                    curve,
                    color=PALETTE_L[L],
                    lw=1.5,
                    ls="-" if label.startswith("perlin") else "--",
                    label=plain(label),
                )
        ax.set_title(f"{NICE[mol]}\n({r['n_dof']} torsions)")
        ax.set_xlabel("MMFF94 relaxations")
        ax.set_ylim(0, 1)
    axes[0].set_ylabel("coverage of pooled minima")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.17))
    fig.tight_layout()
    save(fig, "coverage")


# ---------------------------------------------------------------- sigma sensitivity (common reference)
def fig_sigma() -> None:
    p = RES / "discoveries" / "discoveries.json"
    if not p.exists():
        print("skip sigma")
        return
    d = json.loads(p.read_text())
    sigmas = [30, 60, 120]
    series = [
        ("gauss-iid", C_IID, ":"),
        ("gauss-corr(L=4)", PALETTE_L[4.0], "--"),
        ("perlin(L=4)", PALETTE_L[4.0], "-"),
        ("gauss-corr(L=8)", PALETTE_L[8.0], "--"),
        ("perlin(L=8)", PALETTE_L[8.0], "-"),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.3))
    for ax, (mol, r) in zip(axes, d["molecules"].items(), strict=True):
        for key, c, ls in series:
            pts = [
                (sg, *r["coverage_common"][f"{key} @{sg}"]) for sg in sigmas if f"{key} @{sg}" in r["coverage_common"]
            ]
            if not pts:
                continue
            sg, m, sd = map(np.array, zip(*pts, strict=True))
            ax.errorbar(
                sg, m, yerr=sd / np.sqrt(10), color=c, ls=ls, marker="o", ms=3, lw=1.3, capsize=2, label=plain(key)
            )
        ax.set_xscale("log")
        ax.set_xticks(sigmas, [f"{s}°" for s in sigmas])
        ax.minorticks_off()
        ax.set_xlabel(r"kick size $\sigma$")
        ax.set_title(NICE[mol])
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel("coverage of pooled minima")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.17))
    fig.tight_layout()
    save(fig, "sigma")


# ---------------------------------------------------------------- alanine dipeptide ground truth
def fig_alanine() -> None:
    p = RES / "validation" / "alanine_dipeptide.json"
    if not p.exists():
        print("skip alanine")
        return
    d = json.loads(p.read_text())
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.7), gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    ph = np.array([m["phi"] for m in d["minima"]])
    ps = np.array([m["psi"] for m in d["minima"]])
    de = np.array([m["dE"] for m in d["minima"]])
    sc = ax.scatter(ph, ps, c=de, cmap="viridis", s=40, edgecolor="k", zorder=3)
    seen = set()
    for m in d["minima"]:
        if m["basin"] not in seen and m["basin"] != "other":
            seen.add(m["basin"])
            lab = {"alphaL": r"$\alpha_L$", "alpha'": r"$\alpha'$", "beta2": r"$\beta_2$", "alphaR": r"$\alpha_R$"}
            off = (6, -8) if m["basin"] == "C5" else (5, 4)
            ax.annotate(lab.get(m["basin"], m["basin"]), (m["phi"], m["psi"]), xytext=off, textcoords="offset points")
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_xticks(range(-180, 181, 90))
    ax.set_yticks(range(-180, 181, 90))
    ax.axhline(0, color="0.85", lw=0.6)
    ax.axvline(0, color="0.85", lw=0.6)
    ax.set_xlabel(r"$\phi$ (deg)")
    ax.set_ylabel(r"$\psi$ (deg)")
    ax.set_title(f"(a) all {len(de)} MMFF94 minima (grid of {d['n_starts']} points)")
    fig.colorbar(sc, ax=ax, label=rf"$\Delta E$ ({KCAL})", fraction=0.046)
    ax = axes[1]
    names = ["etkdg", "reset", "gauss-iid", "gauss-corr", "perlin"]
    cols = [C_ETKDG, C_RESET, C_IID, C_GCORR, C_PERLIN]
    ax.bar(range(5), [d["methods"][n]["recall_mean"] for n in names], color=cols)
    ax.scatter(range(5), [d["methods"][n]["recall_min"] for n in names], marker="_", s=120, color="w", zorder=3)
    ax.scatter([], [], marker="_", s=120, color="k", label="white line: lowest of 10 seeds")
    turned = {"rotation": 30, "ha": "right", "rotation_mode": "anchor"}
    ax.set_xticks(range(5), [plain(n) for n in names], fontsize=7, **turned)
    ax.set_ylim(0, 1.18)
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.set_ylabel(f"recall of the minima\nbelow 5 {KCAL}")
    ax.set_title("(b) recall after 100 relaxations")
    ax.legend(frameon=False, loc="upper left", handlelength=0, handletextpad=0, markerscale=0, borderpad=0)
    fig.tight_layout()
    save(fig, "alanine")


# ---------------------------------------------------------------- energy distributions (ETKDG vs BH)
def fig_energy_hist() -> None:
    p = RES / "sigma60" / "raw.pkl"
    if not p.exists():
        print("skip energy_hist")
        return
    runs = pickle.load(open(p, "rb"))
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.1))
    for ax, mol in zip(axes, MOLECULES, strict=True):
        es = {}
        for lab in ("etkdg", "gauss-iid", "perlin(L=4)"):
            es[lab] = np.concatenate(
                [[m[0] for m in r["minima"]] for r in runs if r["task"]["molecule"] == mol and r["label"] == lab]
            )
        e0 = min(v.min() for v in es.values())
        bins = np.linspace(0, 25, 51)
        for lab, c in (("etkdg", C_ETKDG), ("gauss-iid", C_IID), ("perlin(L=4)", C_PERLIN)):
            ax.hist(es[lab] - e0, bins=bins, histtype="step", density=True, color=c, lw=1.2, label=plain(lab))
        ax.set_title(NICE[mol])
        ax.set_xlabel(rf"$E-E_{{\rm min}}$ ({KCAL})")
    axes[0].set_ylabel("density of distinct minima")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.1))
    fig.tight_layout()
    save(fig, "energy_hist")


# ---------------------------------------------------------------- 3-D renders


def _hbonds(mol: Chem.Mol, xyz: np.ndarray) -> list[tuple[int, int]]:
    out = []
    for h in mol.GetAtoms():
        if h.GetSymbol() != "H":
            continue
        d = h.GetNeighbors()[0]
        if d.GetSymbol() not in ("N", "O"):
            continue
        for a in mol.GetAtoms():
            if a.GetSymbol() != "O" or a.GetIdx() == d.GetIdx():
                continue
            r = np.linalg.norm(xyz[h.GetIdx()] - xyz[a.GetIdx()])
            v1, v2 = xyz[d.GetIdx()] - xyz[h.GetIdx()], xyz[a.GetIdx()] - xyz[h.GetIdx()]
            ang = np.degrees(np.arccos(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2)))
            if r < 2.5 and ang > 120:
                out.append((h.GetIdx(), a.GetIdx()))
    return out


def render(ax, mol: Chem.Mol, title: str = "", hide_h: bool = False) -> None:
    """Ball-and-stick picture seen along the shortest axis of the molecule, with dashed hydrogen bonds."""
    from render3d import ATOM, principal_view, sticks

    xyz = mol.GetConformer().GetPositions()
    xyz = (xyz - xyz.mean(0)) @ principal_view(xyz).T
    keep = [a.GetIdx() for a in mol.GetAtoms() if not (hide_h and a.GetSymbol() == "H")]
    at = {a: k for k, a in enumerate(keep)}
    symbols = [mol.GetAtomWithIdx(a).GetSymbol() for a in keep]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    img, ext = sticks(
        xyz[keep],
        [ATOM.get(x, "#a0a0a0") for x in symbols],
        [(at[i], at[j]) for i, j in bonds if i in at and j in at],
        radius=0.12,
        atom_radius=[0.17 if x == "H" else 0.27 for x in symbols],
        scale=60,
        fade=0.3,
    )
    ax.imshow(img, extent=ext, interpolation="antialiased", zorder=2)
    for h, a in _hbonds(mol, xyz):
        ax.plot([xyz[h, 0], xyz[a, 0]], [xyz[h, 1], xyz[a, 1]], ls=(0, (1.5, 1.5)), color="#2e86c1", lw=1.1, zorder=3)
    ax.axis("off")
    ax.set_title(title, fontsize=7.5)


def _sdf(mol: str) -> list[Chem.Mol]:
    p = RES / "discoveries" / "sdf" / f"{mol}_low_energy.sdf"
    return [m for m in Chem.SDMolSupplier(str(p), removeHs=False)] if p.exists() else []


def fig_global_minima() -> None:
    mols = {m: _sdf(m) for m in MOLECULES}
    if not all(mols.values()):
        print("skip global_minima")
        return
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.2), gridspec_kw={"width_ratios": [1.6, 1.2, 1, 1.5]})
    for ax, (name, ms) in zip(axes, mols.items(), strict=True):
        m = ms[0]
        grid = {"yes": "on the grid", "no": "not on the grid"}[m.GetProp("in_grid_reference")]
        e = f"{float(m.GetProp('E_MMFF94_kcal')):.2f}".replace("-", "\u2212")
        render(ax, m, f"{NICE[name]}\n$E$ = {e} {KCAL}\n({grid})")
    fig.tight_layout()
    save(fig, "global_minima")


def fig_gallery(mol: str, n: int = 8) -> None:
    ms = _sdf(mol)
    if not ms:
        print("skip gallery", mol)
        return
    # skip mirror-image duplicates (identical energy) to show structural variety
    picked, last = [], None
    for m in ms:
        e = float(m.GetProp("E_MMFF94_kcal"))
        if last is not None and abs(e - last) < 1e-3:
            continue
        picked.append(m)
        last = e
        if len(picked) == n:
            break
    cols = 4
    rows = int(np.ceil(len(picked) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(7.2, 1.9 * rows))
    for ax, m in zip(axes.ravel(), picked, strict=False):
        tag = {"yes": "", "no": ", not on the grid", "n/a": ""}[m.GetProp("in_grid_reference")]
        render(
            ax,
            m,
            f"$\\Delta E$ = {float(m.GetProp('dE_kcal')):.2f} {KCAL}{tag}\nfound in {m.GetProp('n_runs_found')} runs",
            hide_h=mol != "ala3",
        )
    for ax in axes.ravel()[len(picked) :]:
        ax.axis("off")
    fig.tight_layout()
    save(fig, f"gallery_{mol}")


# ---------------------------------------------------------------- ingredients of Perlin noise + global minimum found
# (variant, reference) of a paired comparison -> row label; every correlated kick has L = 4 bonds
INGREDIENTS = {
    ("perlin", "gauss-corr"): "Perlin $-$ matched Gaussian",
    ("gauss-corr", "gauss-iid"): "matched Gaussian $-$ independent Gaussian",
    ("perlin", "gauss-iid"): "Perlin $-$ independent Gaussian",
    ("perlin", "reset"): "Perlin $-$ reset of 1\u20133 torsions",
    ("perlin-gaussmarg", "perlin"): "Perlin with Gaussian kick sizes $-$ Perlin",
    ("gauss-perlinmarg", "gauss-corr"): "matched Gaussian with Perlin kick sizes $-$ matched Gaussian",
    ("perlin-oct1", "perlin"): "Perlin, one octave $-$ Perlin (two octaves)",
    ("perlin-oct4", "perlin"): "Perlin, four octaves $-$ Perlin (two octaves)",
    ("perlin-oct1", "gauss-corr-oct1"): "Perlin, one octave $-$ its matched Gaussian",
    ("perlin-oct4", "gauss-corr-oct4"): "Perlin, four octaves $-$ its matched Gaussian",
    ("perlin-norot", "perlin"): "Perlin without rotation $-$ Perlin",
    ("perlin-norot", "gauss-corr-norot"): "Perlin without rotation $-$ its matched Gaussian",
    ("perlin-shuffled", "perlin"): "Perlin, torsion positions shuffled $-$ Perlin",
    ("gauss-corr-shuffled", "gauss-corr"): "matched Gaussian, positions shuffled $-$ matched Gaussian",
    ("perlin-drift", "perlin"): "drifting Perlin noise $-$ Perlin",
    ("perlin-drift", "gauss-ar1"): "drifting Perlin noise $-$ Gaussian with one-step memory",
    ("gauss-ar1", "gauss-corr"): "Gaussian with one-step memory $-$ matched Gaussian",
}


def _ablation(path: Path | None = None) -> dict | None:
    p = path or (RES / "ablation" / "ablation.json")
    return json.loads(p.read_text()) if p.exists() else None


def fig_ablation_forest(path: Path | None = None) -> None:
    d = _ablation(path)
    if d is None:
        print("skip ablation_forest")
        return
    tests = {(t["variant"].split("(")[0], t["reference"].split("(")[0], t["metric"]): t for t in d["tests"]}
    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, 4.3), sharey=True, gridspec_kw={"wspace": 0.08, "left": 0.415, "right": 0.995}
    )
    for ax, metric, xl in (
        (axes[0], "recall_final", "difference in recall\n(positive: first better)"),
        (axes[1], "t_global", "difference in relaxations to the\nglobal minimum (negative: first better)"),
    ):
        for i, key in enumerate(INGREDIENTS):
            t = tests[*key, metric]
            sig = t["p_holm"] < 0.05  # none is; a filled point would mark it
            ax.errorbar(
                t["mean_diff"],
                -i,
                xerr=[[t["mean_diff"] - t["ci95"][0]], [t["ci95"][1] - t["mean_diff"]]],
                fmt="o",
                mfc="0.35" if sig else "white",
                color="k" if i == 0 else "0.35",
                ms=4,
                capsize=2,
                lw=1,
            )
        ax.axvline(0, color="k", lw=0.6)
        ax.set_xlabel(xl)
        ax.grid(axis="x", alpha=0.3)
        ax.tick_params(axis="y", length=0)
    axes[0].set_xticks([-0.05, 0, 0.05])
    axes[1].set_xticks([-50, 0, 50])
    axes[0].set_yticks([-i for i in range(len(INGREDIENTS))], list(INGREDIENTS.values()), fontsize=7)
    axes[0].set_ylim(-len(INGREDIENTS) + 0.4, 0.6)
    axes[0].set_title("(a) recall")
    axes[1].set_title("(b) relaxations needed")
    save(fig, "ablation_forest")


def fig_known_survival(path: Path | None = None) -> None:
    d = _ablation(path)
    if d is None:
        print("skip known_survival")
        return
    show = [
        ("reset", C_RESET, "-."),
        ("gauss-iid", C_IID, ":"),
        ("gauss-corr(L=4)", C_GCORR, "--"),
        ("perlin(L=4)", C_PERLIN, "-"),
        ("gauss-ar1(L=4)", "#5b2c6f", "--"),
        ("perlin-drift(L=4)", "#e67e22", "-"),
    ]
    mols = list(d["summary"])
    b = d["budget"]
    fig, axes = plt.subplots(1, len(mols), figsize=(7.2, 2.2), sharey=True)
    for ax, mol in zip(np.atleast_1d(axes), mols, strict=True):
        for lab, c, ls in show:
            if lab not in d["summary"][mol]:
                continue
            surv = d["summary"][mol][lab]["survival"]
            xs = np.linspace(0, b, len(surv))
            ax.step(xs, surv, where="post", color=c, ls=ls, lw=1.3, label=plain(lab, length=False))
        ax.set_title(f"{NICE.get(mol, mol)}\n({d['targets'][mol]['n_known_low']} minima)", fontsize=7.5)
        ax.set_xlabel("relaxations")
        ax.set_ylim(0, 1.02)
    np.atleast_1d(axes)[0].set_ylabel("fraction of runs without\nthe global minimum")
    h, lab = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend(
        h, lab, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.1), fontsize=6.8, columnspacing=1.2
    )
    fig.tight_layout()
    save(fig, "known_survival")


# ---------------------------------------------------------------- isomers / enantiomers / constitutional
def _quantity(q: str) -> str:
    return q.replace("g+g+", "g$^+$g$^+$").replace(" - ", " $-$ ")


def fig_isomers() -> None:
    from perlin_mole.conformational import compare

    iso = RES / "isomers"
    if not (iso / "isomers.json").exists():
        print("skip isomers")
        return
    d = json.loads((iso / "isomers.json").read_text())
    room = {"left": 0.205, "right": 0.995, "top": 0.92, "bottom": 0.41, "wspace": 0.42}
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.0, 0.85, 1.4], **room})
    ax = axes[0]
    rows = compare(iso / "grids")
    lab = [f"{r['molecule']}: {_quantity(r['quantity'])}" for r in rows]
    y = np.arange(len(rows))
    ax.errorbar(
        [r["experiment"] for r in rows],
        y,
        xerr=[r["err"] for r in rows],
        fmt="s",
        color="k",
        ms=4,
        capsize=2,
        label="experiment (gas)",
    )
    ax.scatter([r["mmff94"] for r in rows], y, color=C_PERLIN, marker="o", s=22, zorder=3, label="MMFF94 (grid)")
    ax.axvline(0, color="0.7", lw=0.6)
    ax.set_yticks(y, lab, fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlabel(rf"$\Delta E$ ({KCAL})")
    ax.set_title("(a) conformer energies")
    below = {"frameon": False, "fontsize": 6.6, "loc": "upper center", "handlelength": 1.2, "columnspacing": 1.0}
    ax.legend(**below, bbox_to_anchor=(0.2, -0.32), ncol=1)
    ax = axes[1]
    pairs = d.get("enantiomers", {}).get("enantiomer_pairs", {})
    names = list(pairs)
    x = np.arange(len(names))
    grid = json.loads((RES / "revision" / "mirror.json").read_text())
    worse = [min(pairs[n]["mirror_match_a_in_b"], pairs[n]["mirror_match_b_in_a"]) for n in names]
    ax.bar(x - 0.2, worse, 0.4, color=C_GCORR, label="searches")
    ax.bar(x + 0.2, [min(grid[n]["a_in_b"], grid[n]["b_in_a"]) for n in names], 0.4, color="0.6", label="grid")
    turned = {"rotation": 35, "ha": "right", "rotation_mode": "anchor", "fontsize": 6.6}
    short = [n.split(" / ")[0].rsplit("-", 1)[0] for n in names]
    ax.set_xticks(x, [NICE.get(n, n) for n in short], **turned)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("fraction of minima matched")
    ax.set_title("(b) enantiomer pairs")
    ax.legend(**below, bbox_to_anchor=(0.35, -0.52), ncol=2)
    ax = axes[2]
    cs = d.get("constitutional", {}).get("ablation_summary", {})
    mols = list(cs)
    meths = [("reset", C_RESET), ("gauss-iid", C_IID), ("gauss-corr(L=4)", C_GCORR), ("perlin(L=4)", C_PERLIN)]
    x = np.arange(len(mols))
    for i, (m, c) in enumerate(meths):
        ax.bar(
            x + (i - 1.5) * 0.2,
            [cs[mol][m]["recall_final"] if m in cs[mol] else 0 for mol in mols],
            0.2,
            color=c,
            label=plain(m, length=False),
        )
    ax.set_xticks(x, mols, **turned)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("recall")
    ax.set_title(r"(c) C$_{10}$H$_{22}$ isomers")
    ax.legend(**below, bbox_to_anchor=(0.45, -0.52), ncol=2)
    save(fig, "isomers")


# ---------------------------------------------------------------- larger molecules, other conditions
def fig_hunt() -> None:
    reps = {
        sg: json.loads((RES / "hunt" / f"sigma{sg}" / "report.json").read_text())
        for sg in (60, 120)
        if (RES / "hunt" / f"sigma{sg}" / "report.json").exists()
    }
    if not reps:
        print("skip hunt")
        return
    order = [
        ("reset", C_RESET),
        ("gauss-iid", C_IID),
        ("gauss-corr(L=8)", C_GCORR),
        ("perlin(L=8)", C_PERLIN),
        ("gauss-anneal(L=8)", "#1b9e77"),
        ("perlin-anneal(L=8)", "#66c2a5"),
        ("gauss-ar1(L=8)", "#b3cde3"),
        ("perlin-drift(L=8)", "#f4b6ae"),
    ]
    hatch = {"gauss-ar1(L=8)": "////", "perlin-drift(L=8)": "////"}
    mols = list(next(iter(reps.values()))["molecules"])
    big = {
        "eicosane": "n-eicosane",
        "hexaglyme": "hexaglyme",
        "ala6": "Ac-(Ala)$_6$-NHMe",
        "methyl-oleate": "methyl oleate",
    }
    fig, axes = plt.subplots(len(reps), len(mols), figsize=(7.2, 2.1 * len(reps)), squeeze=False)
    for r_i, (sg, rep) in enumerate(reps.items()):
        for c_i, mol in enumerate(mols):
            ax = axes[r_i][c_i]
            sm = rep["molecules"][mol]["summary"]
            vals = [(lab, c, sm[lab]["coverage_mean"], sm[lab]["coverage_std"]) for lab, c in order if lab in sm]
            ax.bar(
                range(len(vals)),
                [v[2] for v in vals],
                yerr=[v[3] / np.sqrt(10) for v in vals],
                color=[v[1] for v in vals],
                hatch=[hatch.get(v[0], "") for v in vals],
                edgecolor=["k" if v[0] in hatch else v[1] for v in vals],
                linewidth=0.4,
                capsize=1.5,
            )
            ax.set_xticks([])
            ax.set_title(f"{big[mol]}\n{rep['molecules'][mol]['n_dof']} torsions, $\\sigma$ = {sg}°", fontsize=7.5)
            if c_i == 0:
                ax.set_ylabel("coverage of pooled minima")
    handles = [
        plt.Rectangle((0, 0), 1, 1, fc=c, ec="k" if m in hatch else c, hatch=hatch.get(m, ""), lw=0.4) for m, c in order
    ]
    names = [plain(lab, length=False) for lab, _ in order]
    fig.legend(handles, names, loc="lower center", ncol=4, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.1))
    fig.tight_layout(h_pad=1.2)
    save(fig, "hunt")


# ---------------------------------------------------------------- Perlin noise added to the energy (2-D)
def fig_bias2d() -> None:
    p = RES / "bias2d" / "bias2d.json"
    if not p.exists():
        print("skip bias2d")
        return
    from perlin_mole.bias2d import PerlinBias, Surface

    d = json.loads(p.read_text())
    grid = np.load(RES / "bias2d" / "surface.npy")
    surf = Surface(grid, 360.0 / grid.shape[0])
    a = np.linspace(-180, 180, 181)
    P, Q = np.meshgrid(a, a, indexing="ij")
    E = surf(P, Q)
    B = PerlinBias(4.0, cells=4, seed=0)(P, Q)
    fig, axes = plt.subplots(1, 4, figsize=(7.4, 2.15), gridspec_kw={"width_ratios": [1, 1.12, 1.15, 1.15]})
    for ax, Z, t in ((axes[0], E, "(a) MMFF94 energy"), (axes[1], E + B, "(b) with Perlin noise")):
        im = ax.contourf(P, Q, np.minimum(Z, 15), levels=16, cmap="viridis")
        ax.set_xlabel(r"$\phi$ (deg)")
        ax.set_ylabel(r"$\psi$ (deg)", labelpad=-6)
        ax.set_title(t, fontsize=7.5)
        ax.set_xticks([-180, 0, 180])
        ax.set_yticks([-180, 0, 180])
    fig.colorbar(im, ax=axes[1], fraction=0.05, label=KCAL, ticks=[0, 5, 10, 15])
    s = d["summary"]
    lams = [2.0, 4.0, 6.0]
    for ax, key, yl in (
        (axes[2], "transitions_per_1e5", "crossings per $10^5$ steps"),
        (axes[3], "dF_rmse", f"r.m.s. error ({KCAL})"),
    ):
        for k, (kind, c, ls, lab) in enumerate(
            (
                ("perlin", C_PERLIN, "-", "Perlin noise"),
                ("grf", C_GCORR, "--", "Gaussian field"),
                ("perlin-drift", "#e67e22", "-", "drifting Perlin noise"),
                ("grf-drift", "#5b2c6f", "--", "drifting Gaussian field"),
            )
        ):
            ys = np.array([s[f"{kind}@{lam:g}"][key] for lam in lams])
            x = np.array(lams) + (0.13 * (k - 1.5) if key == "dF_rmse" else 0)
            if key == "dF_rmse":  # 95% bootstrap intervals
                lo, hi = np.array([s[f"{kind}@{lam:g}"]["dF_rmse_ci95"] for lam in lams]).T
                ax.errorbar(x, ys, yerr=[ys - lo, hi - ys], fmt="none", ecolor=c, elinewidth=0.8, alpha=0.7)
            ax.plot(x, ys, ls=ls, marker="o", ms=3, color=c, label=lab)
        for ref, c, lab in (("none@0", "k", "nothing added"), ("metad@0", "#1b9e77", "metadynamics")):
            v = s.get(ref, {}).get(key)
            if v is not None:
                ax.axhline(v, color=c, lw=0.9, ls=":", label=lab)
        ax.set_xlabel(f"strength of the noise $\\lambda$\n({KCAL})")
        ax.set_ylabel(yl)
    axes[2].set_title("(c) barrier crossings", fontsize=7.5)
    axes[3].set_title("(d) free-energy difference", fontsize=7.5)
    h, lab = axes[2].get_legend_handles_labels()
    fig.legend(
        h, lab, loc="lower center", ncol=6, frameon=False, fontsize=6.8, columnspacing=1.2, bbox_to_anchor=(0.5, -0.09)
    )
    fig.tight_layout()
    save(fig, "bias2d")


# ---------------------------------------------------------------- direct displacement of the atoms
def fig_cartesian() -> None:
    p = RES / "cartesian" / "raw.pkl"
    a = RES / "cartesian" / "ablation.json"
    if not (p.exists() and a.exists()):
        print("skip cartesian")
        return
    runs = pickle.load(open(p, "rb"))
    abl = json.loads(a.read_text())
    meths = ["cart-iid", "cart-perlin@2", "cart-gauss-field@2", "cart-perlin@4", "cart-gauss-field@4"]
    names = {"cart-iid": "independent"}
    for L in (2, 4):
        names |= {
            f"cart-perlin@{L}": f"Perlin, $L$ = {L} \u00c5",
            f"cart-gauss-field@{L}": f"matched Gaussian, $L$ = {L} \u00c5",
        }
    cols = [C_IID, C_PERLIN, C_GCORR, "#e6a39b", "#8fb4d6"]
    mols = list(abl["summary"])
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.3))
    x = np.arange(len(mols))
    for i, (m, c) in enumerate(zip(meths, cols, strict=True)):
        integ = [
            1
            - np.mean([r["broken"] for r in runs if r["task"]["molecule"] == mol and r["label"] == m])
            / runs[0]["task"]["n_steps"]
            for mol in mols
        ]
        rec = [abl["summary"][mol].get(m, {}).get("recall_final", 0) for mol in mols]
        axes[0].bar(x + (i - 2) * 0.16, integ, 0.16, color=c, label=names[m])
        axes[1].bar(x + (i - 2) * 0.16, rec, 0.16, color=c)
    for ax, yl, t in (
        (axes[0], "fraction of relaxations", "(a) all bonds intact"),
        (axes[1], "recall", "(b) recall"),
    ):
        ax.set_xticks(x, [NICE.get(m, m).replace("alanine ", "alanine\n") for m in mols], fontsize=7.2)
        ax.set_ylim(0, 1.05)
        ax.set_ylabel(yl)
        ax.set_title(t)
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(
        h, lab, loc="lower center", ncol=5, frameon=False, fontsize=7.2, columnspacing=1.0, bbox_to_anchor=(0.5, -0.09)
    )
    fig.tight_layout()
    save(fig, "cartesian")


# ---------------------------------------------------------------- DFT validation (GPU4PySCF)
def fig_dft() -> None:
    p = RES / "dft" / "dft.json"
    if not p.exists():
        print("skip dft")
        return
    d = json.loads(p.read_text())
    p2 = RES / "dft" / "dft_d2.json"
    if p2.exists():
        d["d2"] = {**d.get("d2", {}), **json.loads(p2.read_text()).get("d2", {})}
    mlj = (
        json.loads((RES / "ml_judge" / "ml_judge.json").read_text())
        if (RES / "ml_judge" / "ml_judge.json").exists()
        else {}
    )
    ani = {(r["molecule"], r["quantity"]): r["ani2x"] for r in mlj.get("conformational", [])}
    mols = list(d.get("d2", {}))
    fig, axes = plt.subplots(
        1, 1 + len(mols), figsize=(7.4, 2.5), gridspec_kw={"width_ratios": [1.6] + [1] * len(mols)}
    )
    ax = np.atleast_1d(axes)[0]
    rows = d.get("d1", [])
    y = np.arange(len(rows))
    ax.errorbar(
        [r["experiment"] for r in rows],
        y,
        xerr=[r["err"] for r in rows],
        fmt="s",
        color="k",
        ms=4,
        capsize=2,
        label="experiment",
    )
    ax.scatter([r["mmff94"] for r in rows], y, color=C_PERLIN, s=16, zorder=3, label="MMFF94")
    ya = [i for i, r in enumerate(rows) if (r["molecule"], r["quantity"]) in ani]
    ax.scatter(
        [ani[(rows[i]["molecule"], rows[i]["quantity"])] for i in ya],
        ya,
        color=C_GCORR,
        marker="D",
        s=14,
        zorder=3,
        label="ANI-2x",
    )
    ax.scatter([r["dft"] for r in rows], y, color="#1b9e77", marker="^", s=22, zorder=4, label="DFT")
    ax.set_yticks(y, [f"{r['molecule']}\n{_quantity(r['quantity'])}" for r in rows], fontsize=6.4)
    ax.invert_yaxis()
    ax.axvline(0, color="0.85", lw=0.6)
    ax.set_xlabel(rf"$\Delta E$ ({KCAL})", fontsize=7)
    ax.set_title("(a) small molecules", fontsize=7.5)
    h, lab = ax.get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=4, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.07))
    for ax, mol, letter in zip(np.atleast_1d(axes)[1:], mols, "bcde", strict=False):
        v = d["d2"][mol]
        x = np.array(v["dE_dft"])
        ax.scatter(x, v["dE_mmff"], s=6, color=C_PERLIN, alpha=0.7, label="MMFF94")
        if v["dE_ani"] and not np.isnan(v["dE_ani"][0]):
            ax.scatter(x, v["dE_ani"], s=6, color=C_GCORR, alpha=0.7, marker="D", label="ANI-2x")
        lim = max(x.max(), max(v["dE_mmff"])) * 1.05
        ax.plot([0, lim], [0, lim], color="0.6", lw=0.6)
        rho_a = v.get("spearman_dft_ani")
        ax.set_title(
            f"({letter}) {NICE.get(mol, mol)}\n"
            + rf"$\rho$ = {v['spearman_dft_mmff']:.2f} (MMFF94)".replace("-", "\u2212")
            + (f"\n{rho_a:.2f} (ANI-2x)".replace("-0", "\u22120") if rho_a is not None else ""),
            fontsize=6.8,
        )
        ax.set_xlabel(f"$\\Delta E$ by DFT\n({KCAL})", fontsize=7)
        ax.tick_params(labelsize=6.4)
    np.atleast_1d(axes)[1].set_ylabel(f"$\\Delta E$ by the other model ({KCAL})", fontsize=7)
    fig.tight_layout()
    save(fig, "dft")


# ---------------------------------------------------------------- LJ38: exploratory run and the two planned repeats
def _wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def fig_lj38() -> None:
    ex = RES / "clusters" / "clusters.json"
    cf, rp = RES / "clusters_confirm" / "result.json", RES / "clusters_replication" / "result.json"
    if not (ex.exists() and cf.exists() and rp.exists()):
        print("skip lj38")
        return
    m = json.loads(ex.read_text())["clusters"]["38"]["methods"]
    counts = {k: (round(v["success"] * v["n_runs"]), v["n_runs"]) for k, v in m.items()}
    stages = [("exploratory run\n(30 seeds)", counts)]
    for lab, f in (("first repeat$^\\dagger$\n(100 new seeds)", cf), ("second repeat$^\\dagger$\n(300 new seeds)", rp)):
        r = json.loads(f.read_text())
        stages.append((lab, {k: (v, r["n"]) for k, v in r["successes"].items()}))
    methods = [
        ("perlin@2", "Perlin", C_PERLIN, "o"),
        ("gauss-field@2", "matched Gaussian", C_GCORR, "s"),
        ("gauss-iid", "independent Gaussian", "0.45", "v"),
        ("iid-perlinmarg", "independent, Perlin kick sizes", "0.2", "^"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1.6, 1]})
    ax = axes[0]
    for j, (key, lab, col, mk) in enumerate(methods):
        xs, ys, lo, hi = [], [], [], []
        for i, (_, d) in enumerate(stages):
            if key in d:
                k, n = d[key]
                a, b = _wilson(k, n)
                xs.append(i + (j - 1.5) * 0.13)
                ys.append(k / n)
                lo.append(k / n - a)
                hi.append(b - k / n)
        ax.errorbar(xs, ys, yerr=[lo, hi], fmt=mk, color=col, ms=4, capsize=2, lw=0.9, label=lab)
    ax.set_xticks(range(len(stages)), [s[0] for s in stages], fontsize=7)
    ax.set_ylabel("fraction of runs that find\nthe LJ$_{38}$ global minimum", fontsize=7.5)
    ax.set_ylim(0, 0.95)
    ax.legend(frameon=False, fontsize=6.8, ncol=2, loc="upper center", columnspacing=1.2, handletextpad=0.5)
    ax.set_title("(a) success rate")
    ax = axes[1]
    paired = json.loads((RES / "revision" / "lj38.json").read_text())  # Tango score intervals, paired by start
    rows = [paired[f"{ph}|perlin@2|gauss-field@2"] for ph in ("exploratory", "confirmation", "replication")]
    ns, ds = [q["n"] for q in rows], np.array([q["diff"] for q in rows])
    lo, hi = np.array([q["ci95"] for q in rows]).T
    ax.errorbar(ns, ds, yerr=[ds - lo, hi - ds], fmt="o-", color=C_PERLIN, ms=4, capsize=2, lw=0.9)
    ax.axhline(0, color="0.6", lw=0.6)
    ax.set_xscale("log")
    ax.set_xticks(ns, [str(n) for n in ns])
    ax.minorticks_off()
    ax.set_xlabel("runs per method", fontsize=7.5)
    ax.set_ylabel("Perlin $-$ matched Gaussian\n(success rate)", fontsize=7.5)
    ax.set_title("(b) difference")
    for a in axes:
        a.tick_params(labelsize=7)
    fig.tight_layout()
    save(fig, "lj38")


def fig_equivalence() -> None:
    """Equivalence run: Perlin minus matched Gaussian against the margins fixed beforehand."""
    p = RES / "equivalence" / "analysis.json"
    if not p.exists():
        print("skip equivalence")
        return
    q = json.loads(p.read_text())
    old = json.loads((RES / "revision" / "contrasts.json").read_text())
    pr, st = q["primary_recall"], q["secondary_rmst"]
    rows = [("earlier run, 20 seeds", old["ablation_recall"], False), ("all five molecules", pr, True)]
    mols = ("ala1", "decane", "tetraglyme", "ala3", "imatinib")
    rows += [(NICE[m], pr["per_molecule"][m], False) for m in mols]
    rows += [
        ("equal computing time", q["equal_time"], False),
        ("minima reachable from the start", q["reachable"], False),
        ("with minima beyond the grid", q["augmented_reference"]["contrast"], False),
        ("without imatinib", q["without_imatinib"], False),
        ("imatinib, ring set at the start", q["ring_prepared"], False),
    ]
    steps = [("earlier run, 20 seeds", old["ablation_rmst"], False), ("all five molecules", st, True)]
    steps += [(NICE[m], st["per_molecule"][m], False) for m in mols]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.2, 1], "wspace": 0.85})
    panels = [(axes[0], rows, 0.02, "{:+.3f}"), (axes[1], steps, 25.0, "{:+.0f}")]
    for ax, rr, margin, fmt in panels:
        ax.axvspan(-margin, margin, color="0.9", lw=0, zorder=0)
        ax.axvline(0, color="0.55", lw=0.7, zorder=1)
        for y, (_, r, main) in enumerate(rr):
            col = "k" if main else "0.35"
            ax.plot(r["ci95"], [y, y], color=col, lw=0.9, zorder=2)
            if "tost" in r:
                ax.plot(r["tost"]["ci90"], [y, y], color=col, lw=3.0, solid_capstyle="butt", zorder=3)
            ax.plot(r["mean"], y, "D" if main else "o", color=col, ms=5 if main else 3.6, zorder=4)
            val = fmt.format(r["mean"])
            val = "0" if float(val) == 0 else val.replace("-", "\u2212")
            ax.text(1.02, y, val, transform=ax.get_yaxis_transform(), va="center", fontsize=6.8)
        ax.set_yticks(range(len(rr)), [r[0] for r in rr], fontsize=7)
        ax.set_ylim(len(rr) - 0.4, -0.6)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Perlin $-$ matched Gaussian", fontsize=7.5)
    axes[0].set_title("(a) recall")
    axes[1].set_title("(b) relaxations to the global minimum")
    save(fig, "equivalence")


def fig_ringgraft(phase: str = "confirm", summary: Path | None = None) -> None:
    """Ring moves on new drug molecules: progress, X-ray structure, gains, kinds of minima, starts, energy models."""
    folder = RES / "ringgraft"
    summary = summary or folder / "confirm.json"
    if not (summary.exists() and (folder / f"{phase}.pkl").exists()):
        print("skip ringgraft")
        return
    q = json.loads(summary.read_text())
    arms = {  # colour, line style, name
        "graft": ("#1b9e77", "-", "grafts"),
        "mix": ("#d95f02", "-", "fresh geometries"),
        "plain": (C_GCORR, "-", "original search"),
        "etkdg": (C_ETKDG, "--", "ETKDG alone"),
    }
    first: dict = {}  # step of the first minimum within 1 A of experiment
    with open(folder / f"{phase}.pkl", "rb") as fh:
        while True:
            try:
                r = pickle.load(fh)
            except EOFError:
                break
            near = r["step"][r["rmsd"] <= 1.0]
            first.setdefault(r["key"][1], {}).setdefault(r["key"][0], []).append(near.min() if near.size else np.inf)
    fig = plt.figure(figsize=(7.4, 4.7))
    upper = fig.add_gridspec(
        1, 4, left=0.06, right=0.995, top=0.95, bottom=0.60, wspace=0.50, width_ratios=(1, 1, 1.15, 1.35)
    )
    lower = fig.add_gridspec(
        1, 4, left=0.06, right=0.995, top=0.42, bottom=0.10, wspace=0.50, width_ratios=(1, 1, 1.15, 1.2)
    )
    ax = fig.add_subplot(upper[0])
    x = np.arange(0, 301, 10)
    for a, (c, ls, name) in arms.items():
        ax.plot(x, 100 * np.array(q["arms"]["puckered"][a]["curve"]), color=c, ls=ls, lw=1.5, label=name)
    ax.set(xlabel="MMFF94 relaxations", ylabel="coverage (%)", xlim=(0, 300), ylim=(0, None))
    ax.set_title("(a) low-energy minima")
    ax = fig.add_subplot(upper[1])
    x = np.arange(301)
    for a, (c, ls, name) in arms.items():
        if a in first:
            y = 100 * np.mean([[np.mean(np.array(first[a][m]) <= s) for s in x] for m in q["puckered"]], axis=0)
            ax.step(x, y, where="post", color=c, ls=ls, lw=1.5, label=name)
    ax.set(xlabel="MMFF94 relaxations", ylabel="runs within 1 \u00c5 (%)", xlim=(0, 300), ylim=(0, 100))
    ax.set_title("(b) X-ray structure found")
    ax.legend(frameon=False, loc="lower right", fontsize=6.2, handlelength=1.5, borderpad=0.0)
    ax = fig.add_subplot(upper[2])
    ax.axhline(0, color="0.55", lw=0.7)
    left = 0
    for group, face in (("puckered", True), ("flat", False)):
        gain = q["all_contrasts"][f"graft|plain|{group}"]["coverage"]["per_molecule"].values()
        d = 100 * np.sort(list(gain))[::-1]
        xs = left + np.arange(len(d))
        c = arms["graft"][0]
        ax.vlines(xs, 0, d, color=c, lw=0.8, alpha=0.6)
        ax.plot(xs, d, "o", ms=3.8, mfc=c if face else "w", mec=c, mew=0.9)
        name = "puckered ring" if face else "without"
        ax.text(
            xs.mean(),
            1.0,
            f"{name}\nmean {np.mean(d):+.0f}".replace("-", "\u2212"),
            ha="center",
            va="top",
            fontsize=6.8,
            transform=ax.get_xaxis_transform(),
        )
        left += len(d) + 3
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.25 * (hi - lo))
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.set_xlabel("new drug molecules, sorted")
    ax.set_ylabel("gain in coverage (% points)")
    ax.set_title("(c) gain from grafts")
    ax = fig.add_subplot(upper[3])
    mech = json.loads((folder / "mechanism.json").read_text())["summary"]
    ticks, names = [], []
    for k, (c, n) in enumerate((("same", 1), ("ring", 1), ("same", 10), ("ring", 10))):
        m = mech[f"{c}|{n}"]
        left = 2.6 * k + (0.8 if n == 10 else 0.0)
        for i, a in enumerate(("plain", "graft")):
            ax.bar(left + i, 100 * m[a], 0.86, color=arms[a][0])
            ax.text(left + i, 100 * m[a] + 1.2, f"{100 * m[a]:.0f}", ha="center", va="bottom", fontsize=6.6)
        ticks.append(left + 0.5)
        names.append(f"{'same' if c == 'same' else 'other'}\n({100 * m['share']:.0f}%)")
    ax.set_xticks(ticks, names, fontsize=6.4)
    ax.tick_params(axis="x", length=0)
    for x, t in ((1.8, "one start"), (7.8, "lowest of ten")):
        ax.text(x, -0.175, t, ha="center", va="top", fontsize=6.8, transform=ax.get_xaxis_transform())
    ax.set(ylim=(0, 75), ylabel="coverage (%)")
    ax.set_xlabel("ring of the minimum", labelpad=15)
    ax.set_title("(d) which minima are found")
    st = json.loads((folder / "starts.json").read_text())["arms"]
    ax = fig.add_subplot(lower[0])
    for k, end in enumerate(("", "-10", "-10sr")):
        for i, a in enumerate(("plain", "graft")):
            v = 100 * st[a + end]["coverage"]
            pos = k * 2.7 + i
            ax.bar(pos, v, 0.82, color=arms[a][0])
            ax.text(pos, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=6.8)
    ax.set_xticks([0.5, 3.2, 5.9], ["one", "lowest\nof ten", "same,\nsmall-ring\nterms"], fontsize=6.4)
    ax.tick_params(axis="x", length=0)
    ax.set(ylim=(0, 75), ylabel="coverage (%)", xlabel="starting geometry")
    ax.set_title("(e) better starts")
    k = json.loads((folder / "kicks.json").read_text())["arms"]
    ax = fig.add_subplot(lower[1])
    for name, sizes, c, m, face in (
        ("plain", (30, 60, 90, 120), arms["plain"][0], "o", True),
        ("iid", (60, 120), "0.45", "s", False),
        ("graft", (60, 120), arms["graft"][0], "o", True),
    ):
        y = [100 * k[f"{name}-{v}"]["coverage"] for v in sizes]
        if name != "graft":  # grafts were run at two sizes only
            ax.plot(sizes, y, "-", color=c, lw=1.3)
        ax.plot(sizes, y, m, color=c, ms=4.6, mfc=c if face else "w", mec=c, mew=1.0)
    ax.plot(54, 100 * k["perlin-60"]["coverage"], "D", color=C_PERLIN, ms=4.2, mec="w", mew=0.5, zorder=4)
    top = 100 * k["graft-60"]["coverage"]
    ax.text(90, top + 4, "grafts", color=arms["graft"][0], ha="center", va="bottom", fontsize=6.8)
    ax.set(xlim=(20, 130), ylim=(0, 75), xticks=(30, 60, 90, 120), ylabel="coverage (%)", xlabel="kick size (deg)")
    ax.set_title("(f) other kicks")
    po = json.loads((folder / "pool.json").read_text())["arms"]
    ax = fig.add_subplot(lower[2])
    bars = (("plain-60", 0.0), ("pool-60", 1.0), ("plain-90", 2.8), ("graft-90", 3.8), ("pool-90", 4.8))
    for lab, x in bars:
        v = 100 * po[lab]["coverage_cpu"]
        c = arms["plain" if lab.startswith("plain") else "graft"][0]
        new = lab.startswith("graft")  # a new structure for every graft
        ax.bar(x, v, 0.86, color="w" if new else c, edgecolor=c, lw=1.1, hatch="////" if new else None)
        ax.text(x, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=6.6)
    ax.set_xticks([0.5, 3.8], [r"60$^\circ$ kicks", r"90$^\circ$ kicks"], fontsize=6.8)
    ax.tick_params(axis="x", length=0)
    kinds = (
        ("original", C_GCORR, None),
        ("grafts, new structures", "w", "////"),
        ("grafts, 20 shared", arms["graft"][0], None),
    )
    marks = [plt.Rectangle((0, 0), 1, 1, fc=c, ec=arms["graft"][0] if h else c, hatch=h) for _, c, h in kinds]
    ax.legend(
        marks,
        [n for n, _, _ in kinds],
        frameon=False,
        fontsize=5.8,
        loc="upper left",
        handlelength=1.1,
        borderpad=0.0,
        labelspacing=0.25,
    )
    ax.set(ylim=(0, 78), ylabel="coverage (%)")
    ax.set_title("(g) equal computing time")
    ax = fig.add_subplot(lower[3])
    ax.axhline(0, color="0.55", lw=0.7)
    g, left = json.loads((folder / "gpu.json").read_text()), 0
    for part, name in (("ani_judge", "ANI-2x"), ("dft", "DFT")):
        d = np.sort([v for t in g[part]["tests"] if t["a"] == "graft" for v in t["per_molecule"].values()])
        xs = left + np.arange(len(d))
        ax.vlines(xs, 0, d, color=arms["graft"][0], lw=0.8, alpha=0.6)
        ax.plot(xs, d, "o", ms=2.8, color=arms["graft"][0])
        label = f"{name}\nmedian\n" + f"{np.median(d):+.1f}".replace("-", "\u2212")
        ax.text(xs.mean(), 1.0, label, ha="center", va="top", fontsize=6.8, transform=ax.get_xaxis_transform())
        left += len(d) + 5
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.30 * (hi - lo))
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.set_xlabel("new drug molecules, sorted")
    ax.set_ylabel(f"grafts $-$ original ({KCAL})")
    ax.set_title("(h) other energy models")
    save(fig, "ringgraft")


# ---------------------------------------------------------------- experimental structures (data: run_experimental.py)
XRAY = {  # names of the stored structures -> names in the figures
    "ibuprofen": "(S)-ibuprofen, protein",
    "ibuprofen-crystal": "(S)-ibuprofen, crystal",
    "oseltamivir-carboxylate": "oseltamivir carboxylate",
}
METHOD_COLORS = {"etkdg": C_ETKDG, "reset": C_RESET, "gauss-iid": C_IID, "gauss-corr": C_GCORR, "perlin": C_PERLIN}


def _experimental() -> tuple[dict, dict] | None:
    folder = RES / "experimental"
    if not (folder / "overlays.pkl").exists():
        return None
    with open(folder / "overlays.pkl", "rb") as fh:
        return json.loads((folder / "experimental.json").read_text()), pickle.load(fh)


def _overlay(ax, rep: dict, overlays: dict, name: str, title: str) -> None:
    """Experimental structure (thick, pale) with the closest minimum of the Perlin search (elements in colour)."""
    from render3d import ATOM, principal_view, sticks

    mol = Chem.MolFromSmiles(rep["structures"][name]["smiles"])
    exp, near = overlays[name]["exp"], overlays[name]["perlin"][0]
    view, centre = principal_view(exp), exp.mean(0)
    pair = [(np.asarray(x) - centre) @ view.T for x in (exp, near)]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    pad = 0.55
    lo, hi = np.concatenate(pair).min(0) - pad, np.concatenate(pair).max(0) + pad
    box = (lo[0], hi[0], lo[1], hi[1])
    n = mol.GetNumAtoms()
    img, ext = sticks(pair[0], ["#d9dee3"] * n, bonds, radius=0.30, scale=70, box=box, fade=0.0)
    ax.imshow(img, extent=ext, interpolation="antialiased", zorder=1)
    colours = [ATOM.get(a.GetSymbol(), "#a0a0a0") for a in mol.GetAtoms()]
    colours = ["#4a5560" if c == ATOM["C"] else c for c in colours]
    img, ext = sticks(pair[1], colours, bonds, radius=0.12, scale=70, box=box, fade=0.0)
    ax.imshow(img, extent=ext, interpolation="antialiased", zorder=2)
    ax.set_title(title, fontsize=7)
    ax.axis("off")


def _method_axis(ax, positions, methods: list[str], size: float = 7) -> None:
    turned = {"rotation": 40, "ha": "right", "rotation_mode": "anchor"}
    ax.set_xticks(positions, [plain(m) for m in methods], fontsize=size, **turned)


def _closest(ax, rep: dict, methods: list[str], points: bool) -> None:
    data = [[r["min_rmsd"] for r in rep["rows"] if r["method"] == m] for m in methods]
    whis = {} if points else {"whis": (0, 100)}
    bp = ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=False, **whis)
    rng = np.random.default_rng(0)
    for i, (patch, d, m) in enumerate(zip(bp["boxes"], data, methods, strict=True)):
        patch.set_facecolor(METHOD_COLORS[m])
        patch.set_alpha(0.35)
        if points:
            x = i + 1 + rng.uniform(-0.18, 0.18, len(d))
            ax.scatter(x, d, s=3, color=METHOD_COLORS[m], alpha=0.5, lw=0)
    ax.axhline(1.0, color="0.5", lw=0.6, ls="--")
    _method_axis(ax, range(1, len(methods) + 1), methods)
    ax.set_ylabel("lowest RMSD of a run (\u00c5)")


def _success(ax, rep: dict, methods: list[str]) -> None:
    x, cols = np.arange(len(methods)), [METHOD_COLORS[m] for m in methods]
    for off, key, alpha, lab in (
        (-0.2, "success_1", 1, "\u2264 1 \u00c5"),
        (0.2, "success_05", 0.45, "\u2264 0.5 \u00c5"),
    ):
        ax.bar(x + off, [100 * rep["summary"][m][key] for m in methods], 0.4, color=cols, alpha=alpha, label=lab)
    _method_axis(ax, x, methods)
    ax.set_ylim(0, 125)
    ax.set_yticks(range(0, 101, 20))
    ax.set_ylabel("runs (%)")
    small = {"fontsize": 6.6, "handlelength": 0.9, "columnspacing": 0.7, "handletextpad": 0.4}
    ax.legend(frameon=False, loc="upper center", ncol=2, bbox_to_anchor=(0.57, 1.02), **small)


def _progress(ax, rep: dict, methods: list[str]) -> None:
    for m in methods:
        y = 100 * (1 - np.array(rep["summary"][m]["survival_1"]))
        ax.step(
            np.arange(len(y)), y, where="post", color=METHOD_COLORS[m], lw=1.6 if m == "perlin" else 1.0, label=plain(m)
        )
    ax.set_xlabel("MMFF94 relaxations")
    ax.set_ylabel("runs within 1 \u00c5 (%)")
    ax.set_ylim(0, 100)
    ax.legend(frameon=False, fontsize=6.4, loc="lower right", labelspacing=0.3, handlelength=1.5)


def fig_experimental() -> None:
    got = _experimental()
    if got is None:
        print("skip experimental")
        return
    rep, overlays = got
    methods = rep["config"]["methods"]

    # main text: three overlays above the comparison of the methods
    fig = plt.figure(figsize=(7.2, 4.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.9, 1], hspace=0.3, wspace=0.42)
    for k, name in enumerate(("imatinib", "methotrexate", "sildenafil")):
        ax, info = fig.add_subplot(gs[0, k]), rep["structures"][name]
        rmsd = f"Perlin {overlays[name]['perlin'][1]:.2f} \u00c5, ETKDG {overlays[name]['etkdg'][1]:.2f} \u00c5"
        _overlay(ax, rep, overlays, name, f"{name}, {info['source']} {info['id']}\n{rmsd}")
        if k == 0:
            ax.text(-0.08, 1.12, "a", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
    ax = fig.add_subplot(gs[1, 0])
    _closest(ax, rep, methods, points=False)
    ax.set_title("(b) closest minimum per run")
    ax = fig.add_subplot(gs[1, 1])
    _success(ax, rep, methods)
    ax.set_title("(c) X-ray structure found")
    ax = fig.add_subplot(gs[1, 2])
    _progress(ax, rep, methods)
    ax.set_title("(d) progress of the search")
    save(fig, "experimental_main")

    # SI: the same with single runs and molecules
    mols = list(rep["structures"])
    fig = plt.figure(figsize=(7.2, 3.0))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.15, 1.15, 0.75, 1.35], wspace=0.5)  # gs[2]: room for labels
    ax = fig.add_subplot(gs[0])
    _closest(ax, rep, methods, points=True)
    ax.set_title("(a) closest per run")
    ax = fig.add_subplot(gs[1])
    _success(ax, rep, methods)
    ax.set_title("(b) structure found")
    ax = fig.add_subplot(gs[3])
    mat = np.array([[rep["summary"][m]["per_molecule"][n]["median_min_rmsd"] for m in methods] for n in mols])
    im = ax.imshow(mat, cmap="viridis_r", vmin=0, vmax=max(2.0, float(np.nanmax(mat))), aspect="auto")
    _method_axis(ax, range(len(methods)), methods)
    ax.set_yticks(
        range(len(mols)), [f"{XRAY.get(n, n)} ({rep['structures'][n]['source']})" for n in mols], fontsize=6.5
    )
    for (i, j), v in np.ndenumerate(mat):
        ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.2, color="w" if v > 1.2 else "k")
    ax.set_title("(c) median by molecule (\u00c5)")
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    save(fig, "experimental_rmsd")

    names = ("imatinib", "oseltamivir-carboxylate", "methotrexate", "sildenafil", "fenofibrate", "tolbutamide")
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5.2))
    for ax, name in zip(axes.ravel(), names, strict=True):
        info = rep["structures"][name]
        q = f"{info['resolution_A']:.2f} \u00c5" if info.get("resolution_A") else f"$R$ = {info.get('r_factor', 0):.3f}"
        v = {m: overlays[name][m][1] for m in ("perlin", "gauss-corr", "etkdg")}
        rmsd = f"Perlin {v['perlin']:.2f}, matched Gaussian {v['gauss-corr']:.2f},\nETKDG {v['etkdg']:.2f} \u00c5"
        _overlay(ax, rep, overlays, name, f"{XRAY.get(name, name)}\n{info['source']} {info['id']} ({q})\n{rmsd}")
    fig.tight_layout(h_pad=2.0)
    save(fig, "experimental_overlays")

    fig, ax = plt.subplots(figsize=(3.6, 2.5))
    _progress(ax, rep, methods)
    ax.set_title("(d) progress of the search")
    save(fig, "experimental_survival")


# ---------------------------------------------------------------- Lennard-Jones clusters (data: run_clusters.py)
def fig_clusters() -> None:
    folder = RES / "clusters"
    if not (folder / "clusters.json").exists():
        print("skip clusters")
        return
    from render3d import principal_view, sticks
    from run_clusters import KNOWN_GM, _style, load_known

    def draw(ax, x: np.ndarray, title: str) -> None:
        """Atoms as spheres, coloured by the number of nearest neighbours."""
        x = (x - x.mean(0)) @ principal_view(x).T
        d = np.linalg.norm(x[:, None] - x[None], axis=-1)
        near = ((d < 1.35) & (d > 0)).sum(1)
        colour = {12: "#c0453a", 9: "#d9ab26", 8: "#3cab6d", 7: "#3f8fc9", 6: "#8453a6"}
        img, ext = sticks(
            x, [colour.get(int(k), "#8592a0") for k in near], [], atom_radius=[0.53] * len(x), scale=90, fade=0.12
        )
        ax.imshow(img, extent=ext, interpolation="antialiased")
        r = np.abs(x[:, :2]).max() + 1.05
        ax.set(xlim=(-r, r), ylim=(-r, r))
        ax.axis("off")
        ax.set_title(title, fontsize=7.5)

    def name(m: str) -> str:
        kind = {"perlin": "Perlin", "gauss-field": "matched Gaussian", "gauss-iid": "independent"}[m.split("@")[0]]
        return kind + (rf", $L$ = {m.split('@')[1]} $\sigma_{{\rm LJ}}$" if "@" in m else "")

    clusters = json.loads((folder / "clusters.json").read_text())["clusters"]
    fig, axes = plt.subplots(1, len(clusters), figsize=(7.2, 2.4), sharey=True)
    for ax, (n, cl) in zip(axes, clusters.items(), strict=True):
        for m, v in cl["methods"].items():
            ax.step(v["survival_t"], v["survival"], where="post", label=name(m), **_style(m))
        ax.set_title(f"LJ$_{{{n}}}$")
        ax.set_xlabel("relaxations")
        ax.set_ylim(-0.02, 1.02)
    axes[0].set_ylabel("fraction of runs without\nthe global minimum")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.17))
    fig.tight_layout()
    save(fig, "clusters_survival")

    runs = json.loads((folder / "runs.json").read_text())
    fig, axes = plt.subplots(2, 3, figsize=(6.4, 5.0))
    for row, n in zip(axes, (13, 38), strict=True):
        e_gm = KNOWN_GM[n]["energy"]
        draw(row[0], load_known(n), f"LJ$_{{{n}}}$: known global minimum\n$E$ = \u2212{abs(e_gm):.3f}")
        for ax, kind, label in zip(row[1:], ("perlin", "gauss-field"), ("Perlin", "matched Gaussian"), strict=True):
            cand = [r for r in runs if r["n"] == n and r["method"].startswith(kind)]
            best = min(cand, key=lambda r: r["best_e"])
            assert abs(best["best_e"] - e_gm) < 1e-4, "the title says that the global minimum was found"
            hits = sum(r["t_hit"] is not None for r in cand)
            title = f"lowest with {label}: the same,\nfound in {hits} of {len(cand)} runs"
            draw(ax, np.array(best["best_x"]), title)
    names = {12: "#c0453a", 9: "#d9ab26", 6: "#8453a6"}  # the colours of draw() that occur here
    dots = [plt.Line2D([], [], marker="o", ls="", ms=6, mfc=c, mec="k", mew=0.4) for c in names.values()]
    labels = [str(k) for k in names]
    fig.legend(
        dots,
        labels,
        title="number of neighbours of an atom",
        title_fontsize=7.5,
        loc="lower center",
        ncol=5,
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    save(fig, "clusters_structures")


# ---------------------------------------------------------------- ANI-2x against MMFF94 (data: run_ml_judge.py)
def fig_ani() -> None:
    p = RES / "ml_judge" / "ml_judge.json"
    if not p.exists():
        print("skip ani")
        return
    d = json.loads(p.read_text())
    rows, larger = d["conformational"], d["rerank"]
    fig, axes = plt.subplots(
        1, 1 + len(larger), figsize=(7.4, 2.5), gridspec_kw={"width_ratios": [1.5] + [1] * len(larger)}
    )
    ax, y = axes[0], np.arange(len(rows))
    exp, err = [r["experiment"] for r in rows], [r["err"] for r in rows]
    ax.errorbar(exp, y, xerr=err, fmt="s", color="k", ms=4, capsize=2, label="experiment")
    ax.scatter([r["mmff94"] for r in rows], y, color=C_PERLIN, s=18, zorder=3, label="MMFF94")
    ax.scatter([r["ani2x"] for r in rows], y, color=C_GCORR, marker="D", s=18, zorder=3, label="ANI-2x")
    ax.set_yticks(y, [f"{r['molecule']}\n{_quantity(r['quantity'])}" for r in rows], fontsize=6.4)
    ax.invert_yaxis()
    ax.axvline(0, color="0.8", lw=0.6)
    ax.set_xlabel(rf"$\Delta E$ ({KCAL})", fontsize=7)
    ax.set_title("(a) small molecules", fontsize=7.5)
    ax.legend(frameon=False, fontsize=7, loc="upper center", ncol=3, bbox_to_anchor=(0.3, -0.27), columnspacing=1.0)
    for ax, letter, (k, v) in zip(axes[1:], "bcde", larger.items(), strict=False):
        ax.scatter(v["dE_mmff"], v["dE_ani"], s=6, color=C_GCORR, alpha=0.7)
        lim = max(max(v["dE_mmff"]), max(v["dE_ani"])) * 1.05
        ax.plot([0, lim], [0, lim], color="0.6", lw=0.6)
        rho = f"$\\rho$ = {v['spearman_mmff_vs_ani']:.2f}".replace("-", "\u2212")
        ax.set_title(f"({letter}) {NICE[k]}\n{rho}", fontsize=7)
        ax.set_xlabel(f"$\\Delta E$ by MMFF94\n({KCAL})", fontsize=7)
        ax.tick_params(labelsize=6.4)
    axes[1].set_ylabel(f"$\\Delta E$ by ANI-2x ({KCAL})", fontsize=7)
    fig.tight_layout()
    save(fig, "ml_judge")


# ---------------------------------------------------------------- ring moves in detail, comparisons, gallery
RING = {"equatorial": "#6a51a3", "twisted": "#c98500", "axial": "#2a9d8f"}  # shapes of ibrutinib's piperidine ring
STATE = ["#5546a3", "#3a9bd6", "#c98500", "#c0427a"]  # chair with the amide either way, twisted, other chair
KEPT, PALE, VIEW = "#2471a3", "#ccd3da", 38.0


def _superpose(x: np.ndarray, y: np.ndarray, idx: list[int]) -> np.ndarray:
    """x moved onto y with the atoms idx."""
    a, b = x[idx].mean(0), y[idx].mean(0)
    u, _, vt = np.linalg.svd((x[idx] - a).T @ (y[idx] - b))
    d = np.diag([1, 1, np.sign(np.linalg.det(u @ vt))])
    return (x - a) @ (u @ d @ vt) + b


def _state(theta: np.ndarray, amide: np.ndarray) -> np.ndarray:
    """0, 1: chair with the substituent equatorial and the amide oxygen on either side; 2: twisted; 3: other chair."""
    return np.where(theta < 30, np.where(amide == 1, 0, 1), np.where(theta > 150, 3, 2))


def fig_ringmove() -> None:
    """What a graft does, which ring shapes and amide rotamers a search visits, and which minima it finds: ibrutinib."""
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap
    from render3d import ATOM, principal_view, sticks

    from perlin_mole.benchmark import _system
    from perlin_mole.chem import rotatable_torsions

    folder = RES / "ringgraft"
    if not (folder / "example.json").exists():
        print("skip ringmove")
        return
    d = json.loads((folder / "example.json").read_text())
    mol, ring, amide = Chem.MolFromSmiles(d["smiles"]), d["ring_atoms"], d["amide_atoms"]
    xyz = np.load(folder / "example_structures.npz")["xyz"][:, _system(d["smiles"]).heavy_idx].astype(float)
    core = list(mol.GetSubstructMatch(Chem.MolFromSmarts("n1nc(c)c2c(N)ncnc12")))
    xyz = [_superpose(x, xyz[3], core) for x in xyz]
    turn = np.deg2rad(VIEW)
    rot = np.array([[1, 0, 0], [0, np.cos(turn), -np.sin(turn)], [0, np.sin(turn), np.cos(turn)]])
    view = rot @ principal_view(xyz[3])
    xyz = [(x - xyz[3].mean(0)) @ view.T for x in xyz]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    torsions = [tuple(sorted(t[1:3])) for t in rotatable_torsions(mol)]
    in_ring = [b for b in bonds if b[0] in ring and b[1] in ring]
    pad = 0.55
    box = (
        min(x[:, 0].min() for x in xyz) - pad,
        max(x[:, 0].max() for x in xyz) + pad,
        min(x[:, 1].min() for x in xyz) - pad,
        max(x[:, 1].max() for x in xyz) + pad,
    )
    fig = plt.figure(figsize=(7.0, 6.9))

    def swatch(x: float, y: float, colour: str, label: str) -> None:
        fig.patches.append(plt.Rectangle((x, y), 0.020, 0.0095, transform=fig.transFigure, color=colour, lw=0))
        fig.text(x + 0.025, y + 0.0047, label, fontsize=6.8, va="center", color="0.25")

    # a: one graft
    top = fig.add_gridspec(1, 4, left=0.0, right=1.0, top=0.952, bottom=0.800, wspace=0.0)
    e0, e1 = d["shown"]["energies"]
    first, last = (
        STATE[int(_state(np.array(t), np.array(a)))]
        for t, a in zip(d["shown"]["theta"], d["shown"]["amide"], strict=True)
    )
    panels = [
        (0, first, KEPT, "current structure", "twisted ring"),
        (1, last, PALE, "new ETKDG structure", "chair, amide turned,\nother torsions"),
        (2, last, KEPT, "graft", "current torsions and a kick\non the new structure"),
        (3, last, KEPT, "after relaxation", f"accepted: {e1 - e0:+.1f} {KCAL}".replace("-", "−")),
    ]
    for k, shape, tors, title, sub in panels:
        ax = fig.add_subplot(top[k])
        colours = [ATOM[a.GetSymbol()] for a in mol.GetAtoms()]
        for i in ring:
            colours[i] = shape
        special = {b: shape for b in in_ring} | {b: tors for b in bonds if tuple(sorted(b)) in torsions}
        size = [0.24 if i in ring else 0.27 if i == amide[0] else 0.19 for i in range(len(colours))]
        img, ext = sticks(xyz[k], colours, bonds, special, radius=0.19, scale=115, box=box, fade=0.22, atom_radius=size)
        ax.imshow(img, extent=ext, interpolation="antialiased")
        ax.axis("off")
        ax.set_title(title, fontsize=8, fontweight="bold", pad=1)
        ax.text(
            0.5, -0.02, sub, transform=ax.transAxes, ha="center", va="top", fontsize=6.9, color="0.25", linespacing=1.15
        )
        if k:
            sign = {1: "+", 2: "→", 3: "→"}[k]
            ax.text(0.0, 0.62, sign, transform=ax.transAxes, ha="center", va="center", fontsize=15, color="0.35")
    fig.text(0.012, 0.972, "a", fontweight="bold", fontsize=10)
    fig.text(0.035, 0.972, "one ring move (graft) in a search on ibrutinib", fontsize=8.5)
    swatch(0.30, 0.737, KEPT, "torsions that are carried over")
    swatch(0.60, 0.737, ATOM["O"], "amide oxygen (large)")

    # b: state of the current structure along ten runs of each search
    cmap = ListedColormap(STATE)
    states = {
        a: np.array([_state(np.array(r["theta"]), np.array(r["amide"])) for r in v]) for a, v in d["runs"].items()
    }
    mid = fig.add_gridspec(2, 2, left=0.125, right=0.985, top=0.670, bottom=0.436, wspace=0.075, hspace=0.30)
    for i, (end, label) in enumerate((("", "one default\nstart"), ("-10", "lowest of\nten starts"))):
        begin = 9 if end else 0
        order = np.argsort(states["plain" + end][:, begin], kind="stable")
        for k, (lab, title) in enumerate((("plain", "original search"), ("graft", "with grafts"))):
            ax = fig.add_subplot(mid[i, k])
            s = states[lab + end]
            box_ = (0, 301, 10, 0)
            ax.imshow(s[order], aspect="auto", cmap=cmap, vmin=0, vmax=3, interpolation="nearest", extent=box_)
            ax.hlines(np.arange(1, 10), 0, 301, color="w", lw=1.1)
            changes = int((np.diff(s[:, begin:], axis=1) != 0).sum())
            ax.set_title(f"{title}: {changes} changes in 10 runs", fontsize=7.2, pad=2.5)
            ax.set(yticks=[], xticks=range(0, 301, 100))
            ax.tick_params(length=2)
            if i == 0:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("MMFF94 relaxations", labelpad=2, fontsize=7.5)
            if k == 0:
                ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=7.2, labelpad=5)
            for sp in ax.spines.values():
                sp.set_visible(False)
    fig.text(0.012, 0.703, "b", fontweight="bold", fontsize=10)
    fig.text(
        0.035, 0.703, "ring shape and amide of the current structure along each run (one bar per run)", fontsize=8.5
    )
    minima = d["minima"]
    group = np.array([int(_state(np.array(m["theta"]), np.array(m["amide"]))) for m in minima])
    count = np.bincount(group, minlength=4)
    swatch(0.045, 0.372, STATE[0], f"chair, amide one way ({count[0]} minima)")
    swatch(0.325, 0.372, STATE[1], f"chair, amide the other way ({count[1]})")
    swatch(0.60, 0.372, STATE[3], f"other chair ({count[3]})")
    swatch(0.785, 0.372, STATE[2], f"twisted ({count[2] or 'none'})")

    # c: every low-energy minimum is one column
    columns = np.concatenate([[i for i in range(len(minima)) if group[i] == g] for g in (0, 1, 3)]).astype(int)
    e = np.array([minima[i]["e"] for i in columns])
    ramp = LinearSegmentedColormap.from_list("found", ["#eef1f4", "#c9dcec", "#7fb0d6", "#2f78b5", "#0b3c6f"])
    rows = (
        ("plain", "original, one start"),
        ("graft", "grafts, one start"),
        ("plain-10", "original, lowest of ten"),
        ("graft-10", "grafts, lowest of ten"),
    )
    low = fig.add_gridspec(2, 1, left=0.205, right=0.86, top=0.292, bottom=0.050, hspace=0.07, height_ratios=(0.30, 1))
    edge = np.arange(len(e) + 1)
    borders = np.cumsum([count[0], count[1]])
    ax = fig.add_subplot(low[0])
    ax.stairs(e, edge, fill=True, color="0.75")
    for a, b, g in zip([0, *borders], [*borders, len(e)], (0, 1, 3), strict=True):
        ax.plot([a + 0.8, b - 0.8], [-0.22, -0.22], color=STATE[g], lw=2.6, solid_capstyle="butt", clip_on=False)
    ax.set(xlim=(0, len(e)), ylim=(0, 3), yticks=[0, 3], xticks=[])
    ax.set_ylabel(f"energy\n({KCAL})", fontsize=6.3, rotation=0, ha="right", va="center", labelpad=10)
    ax.spines["bottom"].set_visible(False)
    ax = fig.add_subplot(low[1])
    found = np.array([[minima[i]["runs"][k] for i in columns] for k, _ in rows])
    im = ax.imshow(
        found, aspect="auto", cmap=ramp, vmin=0, vmax=10, interpolation="nearest", extent=(0, len(e), len(rows), 0)
    )
    ax.hlines([1, 3], 0, len(e), color="w", lw=1.6)
    ax.hlines([2], 0, len(e), color="w", lw=5)
    ax.vlines(borders, 0, len(rows), color="w", lw=2.4)
    ax.set_yticks(np.arange(len(rows)) + 0.5, [n for _, n in rows])
    middle = (np.array([0, *borders]) + np.array([*borders, len(e)])) / 2
    ax.set_xticks(middle, ["chair, amide one way", "chair, amide the other way", "other\nchair"], fontsize=7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for i, v in enumerate(found.mean(1) * 10):
        ax.text(len(e) * 1.012, i + 0.5, f"{v:.0f}%", va="center", fontsize=8, fontweight="bold")
    ax.text(len(e) * 1.012, -0.22, "coverage", va="center", fontsize=6.5, color="0.35")
    cax = fig.add_axes((0.945, 0.050, 0.012, 0.150))
    fig.colorbar(im, cax=cax, ticks=[0, 5, 10]).outline.set_visible(False)
    cax.set_title("runs\nof 10", fontsize=6.3, pad=4)
    cax.tick_params(length=0, labelsize=6.5)
    fig.text(0.012, 0.318, "c", fontweight="bold", fontsize=10)
    fig.text(
        0.035,
        0.318,
        f"which of the {len(e)} low-energy minima are found (one column each, sorted by energy)",
        fontsize=8.5,
    )
    save(fig, "ringmove")


def fig_comparisons() -> None:
    """Every comparison of the standard Perlin kick with its matched Gaussian (the rows of the comparison table)."""
    path = RES / "revision" / "comparisons.json"
    if not path.exists():
        print("skip comparisons")
        return
    rows = json.loads(path.read_text())

    def clean(t: str) -> str:
        t = (
            re.sub(r"\$\^\{\\(dagger|ddagger)\}\$", "", t)
            .replace("--", "–")
            .replace("\\,\\AA", " Å")
            .replace("\\AA", "Å")
        )
        return t.replace("\\,", " ")

    share = [r for r in rows if r["measure"] in ("recall", "coverage", "success")]
    other = [r for r in rows if r not in share]
    fig = plt.figure(figsize=(7.0, 6.75))
    ax = fig.add_axes((0.44, 0.180, 0.36, 0.775))
    ax.axvspan(-0.02, 0.02, color="0.90", lw=0, zorder=0)
    ax.axvline(0, color="0.45", lw=0.8, zorder=1)
    y, ticks, last, block = 0.0, [], None, None

    def style(r: dict) -> tuple[str, str, float]:
        if r["planned"]:
            return "k", "D", 3.3
        if r["p"] < 0.05:
            return (C_PERLIN if (r["mean"] > 0) == (r in share) else C_GCORR), "o", 4.6
        return "0.50", "o", 3.8

    def point(axis, r: dict, y: float) -> None:
        c, m, size = style(r)
        axis.plot(r["ci95"], [y, y], color=c, lw=1.5 if r["planned"] else 1.1, solid_capstyle="round", zorder=2)
        axis.plot(r["mean"], y, m, color=c, ms=size, mec="w", mew=0.5, zorder=3)

    for r in share:
        if r["planned"] != block:
            y += 0.0 if block is None else 0.6
            ax.text(
                -1.20,
                y,
                "planned in advance" if r["planned"] else "exploratory",
                transform=ax.get_yaxis_transform(),
                fontsize=7.5,
                fontweight="bold",
                va="center",
            )
            y += 1.05
            block = r["planned"]
        elif r["test"] != last:
            y += 0.28
        point(ax, r, y)
        name, setting = clean(r["test"]), clean(r["setting"])
        if r["test"] != last:
            ax.text(-1.20, y, name, transform=ax.get_yaxis_transform(), va="center", fontsize=6.9)
        ax.text(-0.515, y, setting, transform=ax.get_yaxis_transform(), va="center", fontsize=6.5, color="0.35")
        ax.text(
            1.05,
            y,
            f"{r['mean']:+.3f}".replace("-", "−"),
            transform=ax.get_yaxis_transform(),
            va="center",
            fontsize=6.7,
        )
        ax.text(
            1.24,
            y,
            "<0.001" if r["p"] < 0.001 else f"{r['p']:.3f}" if r["p"] < 0.1 else f"{r['p']:.2f}",
            transform=ax.get_yaxis_transform(),
            va="center",
            fontsize=6.7,
            color="0.35",
        )
        ax.text(1.42, y, f"{r['n']}", transform=ax.get_yaxis_transform(), va="center", fontsize=6.7, color="0.35")
        ticks.append(y)
        last = r["test"]
        y += 1.0
    for x, lab in ((1.05, "difference"), (1.25, "$P$"), (1.42, "pairs")):
        ax.text(
            x,
            -0.95,
            lab,
            transform=ax.get_yaxis_transform(),
            va="center",
            fontsize=6.5,
            color="0.35",
            style="italic" if "P" in lab else None,
        )
    ax.set(ylim=(y - 0.3, -1.4), xlim=(-0.17, 0.45), yticks=[])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("difference in recall, coverage or success rate, Perlin − matched Gaussian", fontsize=7.5)
    ax.text(-0.012, -0.95, "Gaussian better", ha="right", va="center", fontsize=6.8, color=C_GCORR)
    ax.text(0.012, -0.95, "Perlin better", ha="left", va="center", fontsize=6.8, color=C_PERLIN)
    fig.text(0.012, 0.965, "a", fontweight="bold", fontsize=10)

    # the other measures have their own units; all axes are drawn so that Perlin is better on the right
    names = {
        "relaxations to GM": "relaxations to the\nglobal minimum",
        "lowest RMSD (\\AA)": "lowest RMSD to the\nX-ray structure (Å)",
        "log mobility ratio": "log ratio of the\nmobility (no relaxation)",
    }
    fig.text(0.012, 0.115, "b", fontweight="bold", fontsize=10)
    fig.text(0.035, 0.115, "other measures", fontsize=8.5)
    left = 0.20
    for key, lab in names.items():
        sub = [r for r in other if r["measure"] == key]
        ax = fig.add_axes((left, 0.060, 0.19, 0.049))
        ax.axvline(0, color="0.45", lw=0.8, zorder=1)
        for i, r in enumerate(sub):
            point(ax, r, i)
        hi = 1.15 * max(abs(v) for r in sub for v in r["ci95"])
        ax.set(ylim=(len(sub) - 0.5, -0.5), xlim=(hi, -hi) if key != "log mobility ratio" else (-hi, hi), yticks=[])
        ax.spines["left"].set_visible(False)
        ax.set_xlabel(lab, fontsize=6.8, labelpad=2)
        ax.tick_params(axis="x", labelsize=6.3, length=2)
        left += 0.27
    save(fig, "comparisons")


def draw2d(ax, smiles: str, ring_colour: str | None = None, lw: float = 0.9, fs: float = 5.0) -> None:
    """Structural formula in vector graphics; rings with at least three sp3 atoms can be tinted."""
    from matplotlib.patches import Polygon
    from rdkit.Chem import rdDepictor

    mol = Chem.MolFromSmiles(smiles)
    sp3 = Chem.HybridizationType.SP3
    puckered = [
        r
        for r in mol.GetRingInfo().AtomRings()
        if len(r) > 3 and sum(mol.GetAtomWithIdx(i).GetHybridization() == sp3 for i in r) >= 3
    ]  # a three-membered ring cannot pucker
    rdDepictor.SetPreferCoordGen(True)
    mol = rdMolDraw2D.PrepareMolForDrawing(mol, kekulize=True, addChiralHs=False, wedgeBonds=True)
    x = mol.GetConformer().GetPositions()[:, :2]
    if np.ptp(x[:, 1]) > np.ptp(x[:, 0]):
        x = x @ np.array([[0, 1], [-1, 0]])
    centres = [x[list(r)].mean(0) for r in mol.GetRingInfo().AtomRings()]
    if ring_colour:
        for r in puckered:
            ax.add_patch(
                Polygon(x[list(r)], closed=True, facecolor=ring_colour, edgecolor="none", alpha=0.28, zorder=0)
            )
    label = {}
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C" or a.GetFormalCharge():
            h = a.GetTotalNumHs()
            text = a.GetSymbol() + ("H" + (f"$_{h}$" if h > 1 else "") if h else "")
            if h and a.GetDegree() == 1 and x[a.GetIdx(), 0] < x[a.GetNeighbors()[0].GetIdx(), 0] - 0.3:
                text = ("H" + (f"$_{h}$" if h > 1 else "")) + a.GetSymbol()
            label[a.GetIdx()] = text
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p, q = x[i], x[j]
        d = (q - p) / np.linalg.norm(q - p)
        n = np.array([-d[1], d[0]])
        p, q = (p + 0.36 * d if i in label else p), (q - 0.36 * d if j in label else q)
        kind, way = b.GetBondType(), b.GetBondDir()
        if way == Chem.BondDir.BEGINWEDGE:
            ax.add_patch(Polygon([p, q + 0.13 * n, q - 0.13 * n], closed=True, color="0.15", lw=0, zorder=2))
            continue
        if way == Chem.BondDir.BEGINDASH:
            for t in np.linspace(0.12, 1, 6):
                c = p + t * (q - p)
                ax.plot(*np.array([c - 0.13 * t * n, c + 0.13 * t * n]).T, color="0.15", lw=0.7 * lw, zorder=2)
            continue
        if kind == Chem.BondType.DOUBLE and not b.IsInRing():
            for s in (-0.09, 0.09):
                ax.plot(*np.array([p + s * n, q + s * n]).T, color="0.15", lw=lw, solid_capstyle="round", zorder=2)
            continue
        ax.plot(*np.array([p, q]).T, color="0.15", lw=lw, solid_capstyle="round", zorder=2)
        if kind == Chem.BondType.DOUBLE:  # second line on the side of the ring centre
            c = min(centres, key=lambda c: np.linalg.norm(c - (p + q) / 2))
            s = 0.20 * np.sign((c - p) @ n)
            ax.plot(
                *np.array([p + 0.16 * d + s * n, q - 0.16 * d + s * n]).T,
                color="0.15",
                lw=lw,
                solid_capstyle="round",
                zorder=2,
            )
        elif kind == Chem.BondType.TRIPLE:
            for s in (-0.17, 0.17):
                ax.plot(*np.array([p + s * n, q + s * n]).T, color="0.15", lw=0.8 * lw, zorder=2)
    for i, t in label.items():
        c = {"N": "#2f5fc4", "O": "#c8322e", "S": "#a87b00"}.get(mol.GetAtomWithIdx(i).GetSymbol(), "#27775b")
        ax.text(*x[i], t, color=c, fontsize=fs, ha="center", va="center", zorder=3)
    ax.set_aspect("equal")
    ax.set_xlim(x[:, 0].min() - 0.9, x[:, 0].max() + 0.9)
    ax.set_ylim(x[:, 1].min() - 0.7, x[:, 1].max() + 0.7)
    ax.axis("off")


def fig_drugs() -> None:
    """All new drug molecules: structure, name and progress of the searches with and without grafts."""
    path = RES / "ringgraft" / "curves.json"
    if not path.exists():
        print("skip drugs")
        return
    data = json.loads(path.read_text())
    folder = ROOT / "data" / "heldout"
    info, names = (json.loads((folder / f).read_text()) for f in ("manifest.json", "names.json"))
    curves, step = data["curves"], data["step"]
    blue, green = "#2471a3", "#1b9e77"
    for kind, name, cols in ((True, "drugs_ring", 4), (False, "drugs_flat", 4)):
        mols = [m for m in info if info[m]["puckered"] == kind]
        mols.sort(key=lambda m: curves[m]["plain"][-1] - curves[m]["graft"][-1])
        n = -(-len(mols) // cols)
        fig = plt.figure(figsize=(7.0, 0.93 * n + 0.25))
        outer = fig.add_gridspec(
            n, cols, left=0.005, right=0.985, top=1 - 0.24 / (0.93 * n + 0.25), bottom=0.012, wspace=0.06, hspace=0.10
        )
        for k, m in enumerate(mols):
            cell = outer[k // cols, k % cols].subgridspec(
                2, 2, height_ratios=(0.18, 1), width_ratios=(1.9, 1), wspace=0.04, hspace=0.0
            )
            head = fig.add_subplot(cell[0, :])
            head.axis("off")
            title = names[m].replace(", bound form", "*")
            head.text(0.02, 0.4, title, fontsize=6.6, fontweight="bold", va="center", transform=head.transAxes)
            draw2d(fig.add_subplot(cell[1, 0]), info[m]["smiles"], RING["equatorial"] if kind else None, lw=0.7, fs=5.0)
            ax = fig.add_subplot(cell[1, 1])
            t = np.arange(len(curves[m]["plain"])) * step
            p, g = (100 * np.array(curves[m][a]) for a in ("plain", "graft"))
            ax.fill_between(t, p, g, color=green if g[-1] >= p[-1] else blue, alpha=0.16, lw=0)
            ax.plot(t, p, color=blue, lw=1.2)
            ax.plot(t, g, color=green, lw=1.2)
            up, down = (g, p) if g[-1] >= p[-1] else (p, g)
            gap = max(0.0, 17 - (up[-1] - down[-1])) / 2
            for v, c, shift in (
                (up[-1], green if up is g else blue, gap),
                (down[-1], blue if up is g else green, -gap),
            ):
                ax.text(312, min(v, 93) + shift, f"{v:.0f}", color=c, fontsize=5.8, va="center", fontweight="bold")
            ax.set(xlim=(0, 300), ylim=(0, 100), xticks=[], yticks=[])
            ax.spines[["left", "bottom"]].set_color("0.7")
            pos = ax.get_position()
            ax.set_position([pos.x0, pos.y0 + 0.16 * pos.height, 0.72 * pos.width, 0.70 * pos.height])
        y = 1 - 0.09 / (0.93 * n + 0.25)
        fig.text(0.01, y, "Coverage (%) against the number of relaxations (0–300):", fontsize=7.2, va="center")
        fig.text(0.47, y, "original search", fontsize=7.2, va="center", color=blue, fontweight="bold")
        fig.text(0.605, y, "with grafts", fontsize=7.2, va="center", color=green, fontweight="bold")
        if kind:
            fig.text(
                0.715,
                y,
                "tinted: puckered rings",
                fontsize=7.2,
                va="center",
                color=RING["equatorial"],
                fontweight="bold",
            )
        save(fig, name)


def fig_dft_main() -> None:
    """(a) Conformer energies of small molecules by three energy models against experiment; (b) def2-TZVP single-point
    energy of the lowest minimum of each energy model relative to the lowest evaluated candidate."""
    p, p3 = RES / "dft" / "dft.json", RES / "dft" / "dft_d3.json"
    if not (p.exists() and p3.exists()):
        print("skip dft_main")
        return
    rows = json.loads(p.read_text()).get("d1", [])
    d3 = json.loads(p3.read_text())["d3"]
    mlj = (
        json.loads((RES / "ml_judge" / "ml_judge.json").read_text())
        if (RES / "ml_judge" / "ml_judge.json").exists()
        else {}
    )
    ani = {(r["molecule"], r["quantity"]): r["ani2x"] for r in mlj.get("conformational", [])}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1, 1.12]})
    ax = axes[0]
    y = np.arange(len(rows))
    ax.errorbar(
        [r["experiment"] for r in rows],
        y,
        xerr=[r["err"] for r in rows],
        fmt="s",
        color="k",
        ms=4,
        capsize=2,
        label="experiment",
    )
    ax.scatter([r["mmff94"] for r in rows], y, color=C_PERLIN, s=16, zorder=3, label="MMFF94")
    ya = [i for i, r in enumerate(rows) if (r["molecule"], r["quantity"]) in ani]
    ax.scatter(
        [ani[(rows[i]["molecule"], rows[i]["quantity"])] for i in ya],
        ya,
        color=C_GCORR,
        marker="D",
        s=14,
        zorder=3,
        label="ANI-2x",
    )
    ax.scatter([r["dft"] for r in rows], y, color="#1b9e77", marker="^", s=22, zorder=4, label="DFT")
    ax.set_yticks(y, [f"{r['molecule']}\n{_quantity(r['quantity'])}" for r in rows], fontsize=6.8)
    ax.invert_yaxis()
    ax.axvline(0, color="0.85", lw=0.6)
    ax.set_xlabel(rf"$\Delta E$ between conformers ({KCAL})")
    ax.set_title("(a) small molecules")
    top = {"frameon": False, "fontsize": 7, "loc": "upper center", "columnspacing": 1.0, "handletextpad": 0.4}
    ax.legend(**top, ncol=4, bbox_to_anchor=(0.35, -0.2))
    ax = axes[1]
    mols = [m for m in ("decane", "tetraglyme", "ala3", "imatinib") if m in d3]
    models = [
        ("mmff_gm_dE_tzvp", "MMFF94", C_PERLIN),
        ("ani_gm_dE_tzvp", "ANI-2x", C_GCORR),
        ("svp_gm_dE_tzvp", "DFT/def2-SVP", "#1b9e77"),
    ]
    w = 0.26
    for j, (key, lab, col) in enumerate(models):
        vals = [d3[m][key] if d3[m][key] is not None else np.nan for m in mols]
        xs = np.arange(len(mols)) + (j - 1) * w
        ax.bar(xs, vals, w, color=col, label=lab)
        for x, v in zip(xs, vals, strict=True):
            if v == 0:
                ax.text(x, 0.02, "✓", ha="center", va="bottom", fontsize=7, color=col)
    short = {"decane": "n-decane", "tetraglyme": "tetraglyme", "ala3": "Ac-(Ala)$_3$-\nNHMe", "imatinib": "imatinib"}
    ax.set_xticks(range(len(mols)), [short.get(m, m) for m in mols], fontsize=7)
    ax.set_ylabel(f"energy above the lowest candidate\n(DFT/def2-TZVP, {KCAL})", fontsize=7.5)
    ax.set_title("(b) lowest minimum of each energy model")
    ax.legend(**top, ncol=3, bbox_to_anchor=(0.45, -0.2))
    fig.tight_layout()
    save(fig, "dft_main")


def fig_concept() -> None:
    """Figure 1, panels a-b.

    a: Perlin noise as a landscape over two torsion angles, with the downhill moves, and the joint distribution of
       the two slopes (Proposition 1).
    b: Perlin noise read along tetraglyme: one kick drawn from Perlin (L = 4 bonds), its matched Gaussian and
       independent kicks, each rotatable bond coloured by its torsion change.
    """
    from matplotlib.colors import LightSource, TwoSlopeNorm, to_hex
    from render3d import principal_view, sticks

    from perlin_mole.chem import TorsionSystem
    from perlin_mole.noise.perlin import FractalNoise
    from perlin_mole.proposals import build_proposal

    fig = plt.figure(figsize=(7.2, 3.15))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.75], wspace=0.08)

    # ---- a: field over two torsion angles + drift arrows
    gsa = gs[0].subgridspec(1, 1)
    ax = fig.add_subplot(gsa[0])
    period = 4
    f = FractalNoise(2, octaves=1, period=period, seed=3)
    g = np.linspace(0, 360, 181)
    P, Q = np.meshgrid(g, g, indexing="xy")
    pts = np.stack([P, Q], -1) * period / 360.0
    v = f(pts)
    # shaded relief: the noise as a landscape with light from the upper left
    top = np.abs(v).max()
    flat = plt.get_cmap("RdBu_r")(0.5 + 0.46 * v / top)[..., :3]
    relief = LightSource(azdeg=315, altdeg=48).shade_rgb(flat, v, blend_mode="soft", vert_exag=38, fraction=1.0)
    ax.imshow(relief, origin="lower", extent=(0, 360, 0, 360), interpolation="bicubic")
    ax.contour(
        P, Q, v, levels=np.linspace(-0.8 * top, 0.8 * top, 9), colors="k", linewidths=0.35, alpha=0.35, linestyles="-"
    )
    c = np.linspace(15, 345, 12)
    CP, CQ = np.meshgrid(c, c, indexing="xy")
    _, grad = f(np.stack([CP, CQ], -1) * period / 360.0, grad=True)
    ax.quiver(CP, CQ, -grad[..., 0], -grad[..., 1], color="k", scale=28, width=0.006, headwidth=4)
    ax.set_xlim(0, 360)
    ax.set_ylim(0, 360)
    ax.set_xticks([0, 180, 360])
    ax.set_yticks([0, 180, 360])
    ax.set_xlabel(r"torsion $\phi_1$ (deg)")
    ax.set_ylabel(r"torsion $\phi_2$ (deg)")
    ax.set_title("(a) downhill moves on a Perlin landscape", fontsize=7.5)
    # Proposition 1 is a statement about the ensemble of fields: pool gradients over 2000 independent fields
    rng = np.random.default_rng(0)
    gr = np.concatenate(
        [
            FractalNoise(2, octaves=1, period=period, seed=100 + k)(rng.uniform(0, period, (20, 2)), grad=True)[1]
            for k in range(2000)
        ]
    )
    r = float(np.corrcoef(gr[:, 0], gr[:, 1])[0, 1])
    ins = ax.inset_axes([0.67, 0.03, 0.30, 0.30])
    ins.scatter(gr[::8, 0], gr[::8, 1], s=0.3, color="0.15", alpha=0.35, lw=0)  # r uses all points
    top = np.abs(gr[:, 1]).max()
    ins.set_ylim(-1.1 * top, 2.3 * top)  # room for the label
    ins.set_xticks([])
    ins.set_yticks([])
    ins.set_facecolor("white")
    ins.text(
        0.04,
        0.96,
        f"two slopes:\n$r$ = {r:+.2f}",
        transform=ins.transAxes,
        fontsize=6.2,
        va="top",
        ha="left",
    )

    # ---- b: tetraglyme coloured by three kicks
    smi = "COCCOCCOCCOCCOC"
    sysm = TorsionSystem.from_smiles(smi)
    heavy = Chem.Mol(sysm.heavy_mol())
    # the extended chain: every torsion at 180 degrees, seen slightly from above
    start = sysm.embed_random(1)
    start = sysm.minimize(sysm.apply_delta(start, np.pi - sysm.torsion_values(start)))[0][sysm.heavy_idx]
    tilt = np.deg2rad(24.0)
    turn = np.array([[1, 0, 0], [0, np.cos(tilt), -np.sin(tilt)], [0, np.sin(tilt), np.cos(tilt)]])
    xyz = (start - start.mean(0)) @ (turn @ principal_view(start)).T
    coords = sysm.dof_coordinates()
    draws = {}
    for meth in ("perlin", "gauss-corr", "gauss-iid"):
        prop = build_proposal(meth, coords, 60.0, 4.0, seed=1)
        draws[meth] = prop.sample(np.random.default_rng(11))
    central = {frozenset((j, k)): t for t, (_, j, k, _) in enumerate(sysm.torsions)}
    norm = TwoSlopeNorm(vcenter=0.0, vmin=-150, vmax=150)
    cmap = plt.get_cmap("RdBu_r")
    gsb = gs[1].subgridspec(3, 1, hspace=0.05)
    labels = {
        "perlin": "Perlin kick ($L=4$ bonds)",
        "gauss-corr": "matched Gaussian kick",
        "gauss-iid": "independent Gaussian kick",
    }
    for row, meth in enumerate(("perlin", "gauss-corr", "gauss-iid")):
        ax = fig.add_subplot(gsb[row])
        bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in heavy.GetBonds()]
        turned = {b: to_hex(cmap(norm(draws[meth][central[frozenset(b)]]))) for b in bonds if frozenset(b) in central}
        oxygen = [a.GetSymbol() == "O" for a in heavy.GetAtoms()]
        img, ext = sticks(
            xyz,
            ["#e8443a" if o else "#aab3bc" for o in oxygen],
            bonds,
            turned,
            radius=0.27,
            atom_radius=[0.42 if o else 0.27 for o in oxygen],
            scale=70,
            fade=0.0,
        )
        ax.imshow(img, extent=ext, interpolation="antialiased")
        ax.axis("off")
        ax.text(0.0, 1.0, labels[meth], transform=ax.transAxes, fontsize=7, va="bottom", ha="left")
        if row == 0:
            ax.set_title("(b) Perlin noise read along a molecule (tetraglyme): one kick", fontsize=7.5, pad=20)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cax = fig.add_axes([0.93, 0.2, 0.012, 0.6])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("change of the torsion (deg)", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    save(fig, "fig1_panels")


def fig_toc() -> None:
    """JCIM table-of-contents graphic (graphical abstract): 3.25 x 1.75 in, sans-serif text >= 6 pt, RGB TIF 300 dpi.

    Left: one Perlin kick and one matched Gaussian kick on tetraglyme, and the equivalence test planned in advance
    (90% interval inside the margin). Right: a new ring shape and the share of low-energy minima found without and
    with ring moves, both searches started from the lowest of ten geometries.
    """
    from matplotlib.collections import LineCollection
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.patches import FancyBboxPatch
    from rdkit.Chem import AllChem as AC

    from perlin_mole.proposals import build_proposal

    W, H = 3.25, 1.75
    FS, FH = 6.3, 7.6  # ACS: sans-serif, >= 6 pt
    C_RED, C_BLUE, C_GREEN, C_INK = "#b03a2e", "#1f5f99", "#157a59", "#222222"
    rc = {
        "savefig.bbox": "standard",
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
        "axes.linewidth": 0.5,
    }
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(W, H))

        def axin(x, y, w, h):
            ax = fig.add_axes([x / W, y / H, w / W, h / H], zorder=2)
            ax.patch.set_alpha(0)
            ax.set_axis_off()
            return ax

        def text(x, y, t, **kw):
            style = {"fontsize": FS, "color": C_INK, "ha": "center", "va": "center"} | kw
            return fig.text(x / W, y / H, t, zorder=3, **style)

        def box(x, y, w, h, color):
            shape = "round,pad=0,rounding_size=0.015"
            fig.patches.append(
                FancyBboxPatch(
                    (x / W, y / H),
                    w / W,
                    h / H,
                    boxstyle=shape,
                    transform=fig.transFigure,
                    fc=color,
                    ec="none",
                    zorder=-2,
                )
            )

        # ------------------------------------------------------------------ left: the noise does not matter
        box(0.025, 0.24, 1.70, 1.485, "#f4efe9")
        text(0.875, 1.62, "Perlin \u2248 matched Gaussian", fontsize=FH, fontweight="bold")
        s = TorsionSystem.from_smiles("COCCOCCOCCOCCOC")
        heavy = Chem.Mol(s.heavy_mol())
        AC.Compute2DCoords(heavy)
        xy = heavy.GetConformer().GetPositions()[:, :2]
        xy = xy - xy.mean(0)
        if np.ptp(xy[:, 1]) > np.ptp(xy[:, 0]):
            xy = xy[:, ::-1]
        central = {frozenset((j, k)): i for i, (_, j, k, _) in enumerate(s.torsions)}
        norm, cmap = TwoSlopeNorm(vcenter=0.0, vmin=-150, vmax=150), plt.get_cmap("RdBu_r")
        rows = (("perlin", "Perlin move", C_RED, 1.24), ("gauss-corr", "matched Gaussian move", C_BLUE, 0.88))
        for meth, lab, col, y0 in rows:
            d = build_proposal(meth, s.dof_coordinates(), 60.0, 4.0, seed=1).sample(np.random.default_rng(11))
            ax = axin(0.12, y0, 1.51, 0.16)
            thin, thick, cols = [], [], []
            for b in heavy.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                k = central.get(frozenset((i, j)))
                (thin if k is None else thick).append([xy[i], xy[j]])
                if k is not None:
                    cols.append(cmap(norm(d[k])))
            ax.add_collection(LineCollection(thin, colors="0.45", linewidths=1.0))
            ax.add_collection(LineCollection(thick, colors="0.45", linewidths=3.9, capstyle="round"))  # outline
            ax.add_collection(LineCollection(thick, colors=cols, linewidths=3.0, capstyle="round"))
            ox = [a.GetIdx() for a in heavy.GetAtoms() if a.GetSymbol() == "O"]
            ax.scatter(xy[ox, 0], xy[ox, 1], s=9, color="#c0392b", zorder=3, edgecolors="w", linewidths=0.3)
            ax.set_xlim(xy[:, 0].min() - 0.4, xy[:, 0].max() + 0.4)
            ax.set_ylim(xy[:, 1].min() - 0.4, xy[:, 1].max() + 0.4)
            ax.set_aspect("equal")
            text(0.12, y0 + 0.21, lab, color=col, fontweight="bold", ha="left")
        eq = json.loads((RES / "equivalence" / "analysis.json").read_text())["primary_recall"]
        margin, (lo, hi) = eq["tost"]["margin"], eq["tost"]["ci90"]
        assert eq["tost"]["equivalent"] and -margin < lo < hi < margin  # the panel title says so
        ax = axin(0.30, 0.565, 1.15, 0.16)
        ax.axvspan(-margin, margin, color="#d5e3cc", lw=0)
        ax.axvline(0, color="0.5", lw=0.6)
        ax.plot([lo, hi], [0.5, 0.5], color="k", lw=2.0, solid_capstyle="butt")
        ax.scatter(eq["mean"], 0.5, marker="D", s=13, color="k", linewidths=0, zorder=3)
        ax.set_xlim(-1.45 * margin, 1.45 * margin)
        ax.set_ylim(0, 1)
        for v in (-margin, margin):
            t = f"{v:+g}".replace("-", "\u2212")
            text(0.875 + 1.15 * v / (2.9 * margin) + np.sign(v) * 0.03, 0.645, t, ha="left" if v > 0 else "right")
        diff = f"{eq['mean']:.3f}".replace("-", "\u2212")
        text(0.875, 0.485, f"difference {diff}", fontweight="bold")
        text(0.875, 0.345, "in the fraction of minima found")

        # ------------------------------------------------------------------ right: ring moves do
        box(1.765, 0.24, 1.46, 1.485, "#e9f2ee")
        text(2.495, 1.62, "Ring moves help", fontsize=FH, fontweight="bold")

        from render3d import sticks

        def ring(ax, atoms: np.ndarray, colour: str) -> None:
            """A ring of the example molecule (Figure 6) with its mean plane seen slightly from above."""
            x = atoms - atoms.mean(0)
            _, _, vt = np.linalg.svd(x)
            tilt = np.deg2rad(22.0)
            x = (
                x
                @ np.array(
                    [vt[0], np.sin(tilt) * vt[1] + np.cos(tilt) * vt[2], np.cos(tilt) * vt[1] - np.sin(tilt) * vt[2]]
                ).T
            )
            x[:, 2] *= np.sign(np.linalg.det(vt))
            img, ext = sticks(
                x,
                [colour] * 6,
                [(k, (k + 1) % 6) for k in range(6)],
                radius=0.20,
                atom_radius=[0.27] * 6,
                scale=110,
                fade=0.25,
            )
            ax.imshow(img, extent=ext, interpolation="antialiased")

        ex = json.loads((RES / "ringgraft" / "example.json").read_text())
        from perlin_mole.benchmark import _system

        atoms = np.load(RES / "ringgraft" / "example_structures.npz")["xyz"][:, _system(ex["smiles"]).heavy_idx][
            :, ex["ring_atoms"]
        ]
        ring(axin(1.84, 1.17, 0.52, 0.36), atoms[0].astype(float), RING["twisted"])
        ring(axin(2.63, 1.17, 0.52, 0.36), atoms[3].astype(float), RING["equatorial"])
        ax = axin(2.38, 1.28, 0.23, 0.14)
        arrow = {"arrowstyle": "-|>,head_width=0.18,head_length=0.32", "lw": 1.3, "color": C_GREEN}
        ax.annotate("", xy=(1, 0.5), xytext=(0, 0.5), arrowprops=arrow | {"shrinkA": 0, "shrinkB": 0})
        text(2.495, 1.13, "new ring shape", color=C_GREEN, fontweight="bold")
        arms = json.loads((RES / "ringgraft" / "pool.json").read_text())["arms"]
        ax = axin(1.80, 0.46, 1.40, 0.56)
        for y, key, lab, col in ((1, "plain-90", "without", C_BLUE), (0, "pool-90", "with", C_GREEN)):
            v = 100 * arms[key]["coverage_cpu"]
            ax.barh(y, v, 0.74, color=col)
            ax.text(-2, y, lab, ha="right", va="center", fontsize=FS, color=C_INK)
            ax.text(v + 2, y, f"{v:.0f}%", ha="left", va="center", fontsize=FH, fontweight="bold", color=col)
        ax.set_xlim(-27, 76)
        ax.set_ylim(-0.5, 1.5)
        text(2.495, 0.345, "minima found, equal time")

        # ------------------------------------------------------------------ message
        box(0.025, 0.03, 3.2, 0.18, C_INK)
        words = "What the moves can reach matters more than the noise"
        text(W / 2, 0.118, words, color="w", fontweight="bold", fontsize=7)

        fig.savefig(FIG / "toc_graphic.pdf", bbox_inches=None)
        fig.savefig(FIG / "toc_graphic.png", dpi=300, bbox_inches=None)
        fig.savefig(FIG / "graphical_abstract.png", dpi=600, bbox_inches=None)
        fig.savefig(FIG / "toc_graphic.tif", dpi=300, bbox_inches=None, pil_kwargs={"compression": "tiff_lzw"})
        plt.close(fig)
    # flat RGB on white for the journal (matplotlib writes RGBA; ACS graphics should not carry transparency)
    from PIL import Image

    with Image.open(FIG / "toc_graphic.tif") as im:
        flat = Image.new("RGB", im.size, "white")
        flat.paste(im, mask=im.convert("RGBA").getchannel("A"))
    flat.save(FIG / "toc_graphic.tif", dpi=(300, 300), compression="tiff_lzw")
    print("wrote toc_graphic")


if __name__ == "__main__":
    which = sys.argv[1:]
    jobs = {
        "molecules": fig_molecules,
        "field": fig_field,
        "landscape": fig_landscape,
        "coverage": fig_coverage,
        "sigma": fig_sigma,
        "alanine": fig_alanine,
        "energy_hist": fig_energy_hist,
        "global_minima": fig_global_minima,
        "gallery": lambda: [fig_gallery(m) for m in ("ala3", "tetraglyme", "imatinib")],
        "ablation_forest": fig_ablation_forest,
        "known_survival": fig_known_survival,
        "isomers": fig_isomers,
        "hunt": fig_hunt,
        "bias2d": fig_bias2d,
        "cartesian": fig_cartesian,
        "dft": fig_dft,
        "lj38": fig_lj38,
        "concept": fig_concept,
        "toc": fig_toc,
        "dft_main": fig_dft_main,
        "equivalence": fig_equivalence,
        "ringgraft": fig_ringgraft,
        "ringmove": fig_ringmove,
        "comparisons": fig_comparisons,
        "drugs": fig_drugs,
        "experimental": fig_experimental,
        "clusters": fig_clusters,
        "ani": fig_ani,
    }
    for k, f in jobs.items():
        if not which or k in which:
            f()
