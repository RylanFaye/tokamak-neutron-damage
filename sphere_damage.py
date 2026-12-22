import math
import openmc

# Same tungsten ball and 14.1 MeV source as before
w = openmc.Material(name="tungsten")
w.add_element("W", 1.0)
w.set_density("g/cm3", 19.3)

radius = 10.0  # cm
sphere = openmc.Sphere(r=radius, boundary_type="vacuum")
cell = openmc.Cell(fill=w, region=-sphere)
geometry = openmc.Geometry([cell])

source = openmc.IndependentSource()
source.space = openmc.stats.Point((0, 0, 0))
source.angle = openmc.stats.Isotropic()
source.energy = openmc.stats.Discrete([14.1e6], [1.0])

settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.source = source
settings.particles = 10000
settings.batches = 10

# New tally: damage energy and number of collisions,
# sorted by the energy of the neutron doing the hitting
energy_bins = openmc.EnergyFilter([0.0, 1e6, 10e6, 14.2e6])
damage = openmc.Tally(name="damage")
damage.filters = [openmc.CellFilter(cell), energy_bins]
damage.scores = ["damage-energy", "total"]

model = openmc.Model(geometry, openmc.Materials([w]), settings,
                     openmc.Tallies([damage]))
sp_path = model.run()

with openmc.StatePoint(sp_path) as sp:
    t = sp.get_tally(name="damage")
    dmg = t.get_values(scores=["damage-energy"]).flatten()  # eV per starting neutron
    hits = t.get_values(scores=["total"]).flatten()         # collisions per starting neutron

print("\nPer neutron that started in the middle:")
labels = ["below 1 MeV", "1-10 MeV", "near 14 MeV"]
for label, d, h in zip(labels, dmg, hits):
    print(f"  {label:12s} collisions {h:6.3f}   damage {d:9.0f} eV   per collision {d / h:8.0f} eV")

# NRT formula, same idea as SRIM: displacements = 0.8 x damage energy / (2 x threshold)
E_d = 90.0  # eV, displacement threshold energy for tungsten
displacements = 0.8 * dmg.sum() / (2 * E_d)
atoms = (19.3 / 183.84) * 6.022e23 * (4 / 3) * math.pi * radius**3
print(f"\n  NRT displacements per starting neutron: {displacements:.1f}")
print(f"  dpa per starting neutron (whole ball):  {displacements / atoms:.2e}")
