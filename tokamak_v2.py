import openmc
from build_tokamak import build_model, dpa_per_second

model, cells, mats, w_volume = build_model()

energy_bins = openmc.EnergyFilter([0.0, 1e6, 10e6, 14.2e6])
dmg = openmc.Tally(name="w damage")
dmg.filters = [openmc.CellFilter(cells["tungsten armor"]), energy_bins]
dmg.scores = ["damage-energy"]
tbr = openmc.Tally(name="tbr")
tbr.filters = [openmc.CellFilter(cells["FLiBe blanket"])]
tbr.scores = ["H3-production"]                 # tritium atoms made per source neutron
model.tallies = openmc.Tallies([dmg, tbr])

sp_path = model.run()
with openmc.StatePoint(sp_path) as sp:
    damage = sp.get_tally(name="w damage").get_values(scores=["damage-energy"]).flatten()
    breeding = sp.get_tally(name="tbr").mean.flatten()[0]

rate = dpa_per_second(damage.sum(), w_volume)
print(f"\nTungsten damage rate: {rate:.2e} dpa/s = {rate * 3.156e7:.2f} dpa per full-power year")
print("  (v1 with no blanket: 2.86 dpa per year)")
for label, d in zip(["below 1 MeV", "1-10 MeV", "near 14 MeV"], damage):
    print(f"  damage share {label:12s}: {100 * d / damage.sum():5.1f} %")
print(f"Tritium breeding ratio: {breeding:.2f}")
