import math
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openmc
from build_tokamak import build_model, R0, a, kappa, S, E_D

GAP, W_T = 5.0, 1.0                       # must match build_tokamak.py
C1, B1 = a + GAP, a * kappa + GAP         # tungsten inner face: half-width, half-height (cm)
C2, B2 = C1 + W_T, B1 + W_T               # tungsten outer face
N_W = (19.3 / 183.84) * 6.022e23          # tungsten atoms per cm^3
YEAR = 3.156e7


def tungsten_fraction(r_edges, z_edges, n=8):
    # fraction of each ring-shaped mesh bin that is inside the tungsten layer
    frac = np.zeros((len(r_edges) - 1, len(z_edges) - 1))
    for i in range(len(r_edges) - 1):
        rs = np.linspace(r_edges[i], r_edges[i + 1], n + 2)[1:-1]
        for j in range(len(z_edges) - 1):
            zs = np.linspace(z_edges[j], z_edges[j + 1], n + 2)[1:-1]
            R, Z = np.meshgrid(rs, zs)
            inside_outer = ((R - R0) / C2) ** 2 + (Z / B2) ** 2 < 1
            inside_inner = ((R - R0) / C1) ** 2 + (Z / B1) ** 2 < 1
            frac[i, j] = np.mean(inside_outer & ~inside_inner)
    return frac


def main():
    model, cells, mats, w_volume = build_model(particles=200000, batches=10)

    r_edges = np.arange(118.0, 253.0, 1.0)    # 1 cm rings
    z_edges = np.arange(-112.0, 113.0, 2.0)   # 2 cm tall
    mesh = openmc.CylindricalMesh(r_grid=r_edges, z_grid=z_edges, phi_grid=[0.0, 2 * math.pi])
    t = openmc.Tally(name="w damage map")
    t.filters = [openmc.MeshFilter(mesh), openmc.CellFilter(cells["tungsten armor"])]
    t.scores = ["damage-energy"]
    model.tallies = openmc.Tallies([t])

    sp_path = model.run()
    with openmc.StatePoint(sp_path) as sp:
        dmg = sp.get_tally(name="w damage map").mean.flatten().reshape((len(r_edges) - 1, len(z_edges) - 1), order="F")   # shape (r, z), eV per neutron

    frac = tungsten_fraction(r_edges, z_edges)
    ring_vol = np.pi * (r_edges[1:] ** 2 - r_edges[:-1] ** 2)[:, None] * np.diff(z_edges)[None, :]
    w_vol = frac * ring_vol                                    # cm^3 of tungsten in each bin
    displacements = 0.8 * dmg / (2 * E_D) * S                  # displacements per second in each bin

    # map: dpa per year, only where a bin is mostly tungsten
    with np.errstate(divide="ignore", invalid="ignore"):
        dpa_map = np.where(frac > 0.3, displacements / (N_W * w_vol) * YEAR, np.nan)

    # profile around the wall: 0 = outer midplane, 90 = top, 180 = inner midplane, 270 = bottom
    rc = 0.5 * (r_edges[1:] + r_edges[:-1])
    zc = 0.5 * (z_edges[1:] + z_edges[:-1])
    RC, ZC = np.meshgrid(rc, zc, indexing="ij")
    angle = np.degrees(np.arctan2(ZC / B1, (RC - R0) / C1)) % 360
    bins = np.arange(0, 361, 10)
    centers, profile = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = (angle >= lo) & (angle < hi) & (frac > 0)
        centers.append(0.5 * (lo + hi))
        profile.append(displacements[sel].sum() / (N_W * w_vol[sel].sum()) * YEAR)

    avg = displacements.sum() / (N_W * w_vol.sum()) * YEAR
    print(f"\nAverage tungsten damage: {avg:.2f} dpa per full-power year (v2 gave 3.31)")
    print(f"Highest: {max(profile):.2f} dpa/yr at {centers[int(np.argmax(profile))]:.0f} deg")
    print(f"Lowest:  {min(profile):.2f} dpa/yr at {centers[int(np.argmin(profile))]:.0f} deg")
    print(f"Highest / lowest = {max(profile) / min(profile):.2f}")

    with open("damage_profile.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["angle_deg", "w_dpa_per_year"])
        w.writerows(zip(centers, profile))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios": [1, 1.3]})
    im = ax1.pcolormesh(r_edges, z_edges, dpa_map.T, shading="flat", cmap="inferno")
    ax1.set_aspect("equal")
    ax1.set_xlabel("Distance from the donut's center axis (cm)")
    ax1.set_ylabel("Height (cm)")
    ax1.set_title("Tungsten armor damage (cross-section)")
    fig.colorbar(im, ax=ax1, label="dpa per full-power year")

    ax2.plot(centers, profile, marker="o")
    ax2.axhline(avg, ls="--", color="gray", label=f"wall average ({avg:.2f})")
    ax2.set_xticks([0, 90, 180, 270, 360])
    ax2.set_xticklabels(["outer\nmidplane", "top", "inner\nmidplane", "bottom", "outer\nmidplane"])
    ax2.set_ylabel("dpa per full-power year")
    ax2.set_title("Damage around the wall")
    ax2.legend()
    fig.tight_layout()
    fig.savefig("damage_map.png", dpi=200, bbox_inches="tight")
    print("saved damage_map.png and damage_profile.csv")


if __name__ == "__main__":
    main()
