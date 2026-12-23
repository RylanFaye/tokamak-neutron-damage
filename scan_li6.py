import csv
import matplotlib
matplotlib.use("Agg")                          # save plots to a file, no pop-up window
import matplotlib.pyplot as plt
import openmc
from build_tokamak import build_model, dpa_per_second


def run_case(li6):
    model, cells, mats, w_volume = build_model(li6=li6)
    dmg = openmc.Tally(name="w damage")
    dmg.filters = [openmc.CellFilter(cells["tungsten armor"])]
    dmg.scores = ["damage-energy"]
    tbr = openmc.Tally(name="tbr")
    tbr.filters = [openmc.CellFilter(cells["FLiBe blanket"])]
    tbr.scores = ["H3-production"]
    model.tallies = openmc.Tallies([dmg, tbr])
    sp_path = model.run(output=False)          # run quietly
    with openmc.StatePoint(sp_path) as sp:
        damage = sp.get_tally(name="w damage").mean.flatten()[0]
        t = sp.get_tally(name="tbr")
        tbr_mean, tbr_err = t.mean.flatten()[0], t.std_dev.flatten()[0]
    return tbr_mean, tbr_err, dpa_per_second(damage, w_volume) * 3.156e7


def main():
    cases = [7.59, 20, 40, 60, 90]             # % lithium-6 (7.59 = natural)
    rows = []
    for e in cases:
        li6 = None if e == 7.59 else e
        tbr, err, dpa = run_case(li6)
        print(f"Li-6 {e:5.1f}%   TBR {tbr:.3f} +/- {err:.3f}   tungsten dpa/yr {dpa:.2f}")
        rows.append((e, tbr, err, dpa))

    with open("li6_scan.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["li6_percent", "tbr", "tbr_err", "w_dpa_per_year"])
        writer.writerows(rows)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar([r[0] for r in rows], [r[1] for r in rows], yerr=[r[2] for r in rows],
                marker="o", capsize=3, label="this model")
    ax.axhline(1.0, ls="--", color="gray", label="break-even (1.0)")
    ax.axhline(1.1, ls=":", color="red", label="minimum for a plant (1.1)")
    ax.set_xlabel("Lithium-6 in the FLiBe blanket (%)")
    ax.set_ylabel("Tritium breeding ratio")
    ax.set_title("Tritium breeding vs lithium-6 enrichment")
    ax.legend()
    fig.tight_layout()
    fig.savefig("li6_scan.png", dpi=200)
    print("saved li6_scan.png and li6_scan.csv")


if __name__ == "__main__":
    main()
