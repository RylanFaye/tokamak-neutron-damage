import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openmc
from build_tokamak import build_model, dpa_per_second

LI6 = 60.0                                   # enriched, so lithium-6 isn't the limit
CASES = [("none", None), ("beryllium", "beryllium"), ("lead", "lead"), ("lithium-lead", "lithium-lead")]
LAYERS = ["tungsten armor", "steel vessel", "multiplier", "FLiBe blanket", "shield", "magnet"]


def run_case(mult):
    model, cells, mats, w_volume = build_model(li6=LI6, multiplier=mult)
    solid = [cells[n] for n in LAYERS if n in cells]
    per_layer = openmc.Tally(name="per layer")
    per_layer.filters = [openmc.CellFilter(solid)]
    per_layer.scores = ["absorption", "H3-production"]   # where neutrons end up, and tritium made
    dmg = openmc.Tally(name="w damage")
    dmg.filters = [openmc.CellFilter(cells["tungsten armor"])]
    dmg.scores = ["damage-energy"]
    model.tallies = openmc.Tallies([per_layer, dmg])
    sp_path = model.run(output=False)
    with openmc.StatePoint(sp_path) as sp:
        t = sp.get_tally(name="per layer")
        vals = t.mean.reshape(-1, 2)      # one row per layer: [absorption, tritium]
        absorbed, tritium = vals[:, 0], vals[:, 1]
        damage = sp.get_tally(name="w damage").mean.flatten()[0]
    absorbed_by_layer = {c.name: v for c, v in zip(solid, absorbed)}
    return absorbed_by_layer, tritium.sum(), dpa_per_second(damage, w_volume) * 3.156e7


def main():
    rows = []
    for label, mult in CASES:
        absorbed, tbr, dpa = run_case(mult)
        total = sum(absorbed.values())
        print(f"\n{label:13s}  TBR {tbr:.3f}   tungsten dpa/yr {dpa:.2f}   neutrons per fusion ~{total:.2f}")
        for name in LAYERS:
            if name in absorbed:
                print(f"    absorbed in {name:15s} {absorbed[name]:.3f}  ({100 * absorbed[name] / total:4.1f} %)")
        rows.append([label, tbr, dpa, total] + [absorbed.get(n, 0.0) for n in LAYERS])

    with open("multiplier_study.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "tbr", "w_dpa_per_year", "neutrons_per_fusion"] + [f"absorbed_{n}" for n in LAYERS])
        w.writerows(rows)

    # stacked bars: where each case's neutrons end up
    fig, ax = plt.subplots(figsize=(9, 3.8))
    labels = [r[0] for r in rows]
    left = [0.0] * len(rows)
    for j, name in enumerate(LAYERS):
        vals = [r[4 + j] for r in rows]
        ax.barh(labels, vals, left=left, label=name)
        left = [l + v for l, v in zip(left, vals)]
    for i, r in enumerate(rows):
        ax.text(left[i] + 0.02, i, f"TBR {r[1]:.2f}", va="center")
    ax.set_xlabel("Neutrons absorbed per fusion")
    ax.set_title("Where the neutrons end up (60% lithium-6)")
    ax.set_xlim(0, max(left) * 1.25)
    ax.legend(fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig("multiplier_study.png", dpi=200)
    print("\nsaved multiplier_study.png and multiplier_study.csv")


if __name__ == "__main__":
    main()
