import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openmc
from build_tokamak import build_model, dpa_per_second, S

YEAR = 3.156e7
N_W = (19.3 / 183.84) * 6.022e23           # tungsten atoms per cm^3


def main():
    model, cells, mats, w_volume = build_model(particles=50000, batches=10)
    w = cells["tungsten armor"]

    groups = np.logspace(-5, np.log10(14.2e6), 101)     # 100 energy groups, 0.00001 eV to 14.2 MeV
    spec = openmc.Tally(name="spectrum")
    spec.filters = [openmc.CellFilter(w), openmc.EnergyFilter(groups)]
    spec.scores = ["flux"]
    tot = openmc.Tally(name="totals")
    tot.filters = [openmc.CellFilter(w)]
    tot.scores = ["damage-energy", "He4-production", "H1-production"]
    model.tallies = openmc.Tallies([spec, tot])

    sp_path = model.run(output=False)
    with openmc.StatePoint(sp_path) as sp:
        flux = sp.get_tally(name="spectrum").mean.flatten()           # per starting neutron, per group
        damage, he, h = sp.get_tally(name="totals").mean.flatten()    # per starting neutron

    atoms = N_W * w_volume
    dpa_s = dpa_per_second(damage, w_volume)
    he_appm_yr = he * S * YEAR / atoms * 1e6
    h_appm_yr = h * S * YEAR / atoms * 1e6
    flux_total = flux.sum() * S / w_volume                    # neutrons per cm^2 per second
    fast = flux[groups[:-1] >= 0.1e6].sum() / flux.sum()      # share above 0.1 MeV

    rows = [
        ("fusion_power", 140e6, "W"),
        ("w_dpa_rate", dpa_s, "dpa/s"),
        ("w_dpa_per_year", dpa_s * YEAR, "dpa per full-power year"),
        ("w_he_per_year", he_appm_yr, "appm per full-power year"),
        ("w_h_per_year", h_appm_yr, "appm per full-power year"),
        ("w_he_per_dpa", he_appm_yr / (dpa_s * YEAR), "appm/dpa"),
        ("w_neutron_flux", flux_total, "n/cm^2/s"),
        ("w_fast_fraction", fast, "share of flux above 0.1 MeV"),
    ]
    with open("reactor_conditions.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["quantity", "value", "unit"])
        wr.writerows(rows)
    with open("neutron_spectrum_w.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["e_low_eV", "e_high_eV", "flux_per_source_neutron"])
        wr.writerows(zip(groups[:-1], groups[1:], flux))

    print("\nConditions in the tungsten armor (SPARC-size, 140 MW, run like a power plant):")
    for name, val, unit in rows:
        print(f"  {name:16s} {val:10.3g}  {unit}")

    per_lethargy = flux / np.log(groups[1:] / groups[:-1])
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.step(groups[:-1], per_lethargy, where="post")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Neutron energy (eV)")
    ax.set_ylabel("Flux per unit lethargy (per source neutron)")
    ax.set_title("Neutron spectrum in the tungsten armor")
    fig.tight_layout()
    fig.savefig("neutron_spectrum_w.png", dpi=200, bbox_inches="tight")
    print("saved reactor_conditions.csv, neutron_spectrum_w.csv, neutron_spectrum_w.png")


if __name__ == "__main__":
    main()
