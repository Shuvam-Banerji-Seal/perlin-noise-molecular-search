"""Small ray caster for stick models: smooth shading, soft contact shadows and outlines, with NumPy only."""

from __future__ import annotations

import numpy as np
from matplotlib.colors import to_rgb

INK = np.array([0.13, 0.16, 0.20])
ATOM = {
    "C": "#8d99a6",
    "N": "#3b6fd4",
    "O": "#d64541",
    "S": "#d9a514",
    "F": "#3aa17e",
    "Cl": "#3aa17e",
    "Br": "#8e4b2f",
    "P": "#e08a2b",
    "H": "#dfe5ea",
}


def _blur(a: np.ndarray, r: int) -> np.ndarray:
    """Box blur, applied twice in each direction."""
    for _ in range(2):
        for ax in (0, 1):
            c = np.cumsum(
                np.concatenate(
                    [
                        np.zeros_like(a.take([0], ax)),
                        np.pad(a, [(r, r) if k == ax else (0, 0) for k in (0, 1)], mode="edge"),
                    ],
                    ax,
                ),
                ax,
            )
            n = a.shape[ax]
            a = (c.take(range(2 * r + 1, 2 * r + 1 + n), ax) - c.take(range(n), ax)) / (2 * r + 1)
    return a


def sticks(
    xyz: np.ndarray,
    colours: list[str],
    bonds: list[tuple[int, int]],
    bond_colours: dict[tuple[int, int], str] | None = None,
    radius: float = 0.17,
    atom_radius: list[float] | None = None,
    scale: float = 90.0,
    box: tuple[float, float, float, float] | None = None,
    ss: int = 2,
    fade: float = 0.35,
) -> tuple[np.ndarray, tuple[float, float, float, float]]:
    """RGBA image of a molecule seen along -z, and its extent in the units of ``xyz``. ``scale``: pixels per unit."""
    xyz = np.asarray(xyz, dtype=float)
    atom_radius = atom_radius or [radius] * len(xyz)
    pad = max(atom_radius) + 0.25
    x0, x1, y0, y1 = box or (xyz[:, 0].min() - pad, xyz[:, 0].max() + pad, xyz[:, 1].min() - pad, xyz[:, 1].max() + pad)
    s = scale * ss
    w, h = int(round((x1 - x0) * s)), int(round((y1 - y0) * s))
    depth = np.full((h, w), -np.inf)
    normal, colour = np.zeros((h, w, 3)), np.ones((h, w, 3))
    px, py = x0 + (np.arange(w) + 0.5) / s, y1 - (np.arange(h) + 0.5) / s

    def window(lo: np.ndarray, hi: np.ndarray):
        i0, i1 = np.searchsorted(px, lo[0]), np.searchsorted(px, hi[0])
        j0, j1 = h - np.searchsorted(py[::-1], hi[1]), h - np.searchsorted(py[::-1], lo[1])
        return slice(max(j0, 0), min(j1, h)), slice(max(i0, 0), min(i1, w))

    def put(win, z, n, rgb, ok):
        ok &= z > depth[win]
        depth[win][ok] = z[ok]
        normal[win][ok] = n[ok]
        colour[win][ok] = rgb[ok] if rgb.ndim == 3 else rgb

    for c, r, col in zip(xyz, atom_radius, colours, strict=True):
        win = window(c - r, c + r)
        gx, gy = np.meshgrid(px[win[1]], py[win[0]])
        dx, dy = gx - c[0], gy - c[1]
        q = r * r - dx * dx - dy * dy
        z = np.sqrt(np.maximum(q, 0))
        put(win, c[2] + z, np.stack([dx, dy, z], -1) / r, np.array(to_rgb(col)), q > 0)
    for i, j in bonds:
        a, b = xyz[i], xyz[j]
        length = np.linalg.norm(b - a)
        d = (b - a) / length
        win = window(np.minimum(a, b) - radius, np.maximum(a, b) + radius)
        gx, gy = np.meshgrid(px[win[1]], py[win[0]])
        m = np.stack([gx - a[0], gy - a[1], np.full_like(gx, -a[2])], -1)
        md = m @ d
        qa, qb = max(1 - d[2] ** 2, 1e-9), m[..., 2] - md * d[2]
        qc = (m * m).sum(-1) - md * md - radius * radius
        disc = qb * qb - qa * qc
        t = (-qb + np.sqrt(np.maximum(disc, 0))) / qa
        along = md + t * d[2]
        hit = m + t[..., None] * np.array([0.0, 0.0, 1.0])
        n = (hit - along[..., None] * d) / radius
        special = (bond_colours or {}).get((i, j)) or (bond_colours or {}).get((j, i))
        ends = [np.array(to_rgb(special or colours[k])) for k in (i, j)]
        rgb = np.where((along < length / 2)[..., None], ends[0], ends[1])
        put(win, t, n, rgb, (disc > 0) & (along >= 0) & (along <= length))

    solid = np.isfinite(depth)
    z = np.where(solid, depth, xyz[:, 2].min() - 1.0)
    light, back = np.array([-0.45, 0.62, 0.64]), np.array([0.7, -0.2, 0.5])
    light, back = light / np.linalg.norm(light), back / np.linalg.norm(back)
    lam = np.clip(normal @ light, 0, 1)
    spec = np.clip(normal @ ((light + np.array([0, 0, 1])) / np.linalg.norm(light + np.array([0, 0, 1]))), 0, 1) ** 60
    shade = 0.50 + 0.55 * lam + 0.12 * np.clip(normal @ back, 0, 1)
    # contact shadows: a pixel is darker where its surroundings lie in front of it
    for r, k in ((int(0.12 * s), 0.55), (int(0.35 * s), 0.30)):
        front = _blur(np.where(solid, z, z.min()), max(r, 1)) - z
        shade -= k * np.clip(front, 0, 0.8)
    rgb = np.clip(colour * np.clip(shade, 0.25, 1.15)[..., None] + 0.35 * spec[..., None], 0, 1)
    # outline: silhouettes and steps in depth
    edge = np.zeros_like(z)
    wpx = max(int(round(0.022 * s)), 1)
    for ax in (0, 1):
        for sh in (-wpx, wpx):
            edge = np.maximum(edge, np.roll(z, sh, ax) - z)
    line = np.clip((edge - 0.22) / 0.25, 0, 1)[..., None] * 0.55
    rgb = rgb * (1 - line) + INK * line
    if fade:  # far parts are paler
        lo, hi = xyz[:, 2].min(), xyz[:, 2].max()
        far = np.clip((hi - z) / max(hi - lo, 1e-6), 0, 1)[..., None] * fade
        rgb = rgb * (1 - far) + far
    out = np.dstack([rgb, solid.astype(float)])
    out[..., :3] *= out[..., 3:]
    out = out[: h // ss * ss, : w // ss * ss].reshape(h // ss, ss, w // ss, ss, 4).mean((1, 3))
    out[..., :3] = np.where(out[..., 3:] > 0, out[..., :3] / np.maximum(out[..., 3:], 1e-9), 1)
    return out, (x0, x1, y0, y1)


def principal_view(xyz: np.ndarray) -> np.ndarray:
    """Rotation (rows: new axes) that puts the longest direction on x and the shortest on z."""
    _, _, vt = np.linalg.svd(xyz - xyz.mean(0), full_matrices=False)
    if np.linalg.det(vt) < 0:
        vt[2] *= -1
    return vt
