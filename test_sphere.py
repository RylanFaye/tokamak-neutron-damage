import openmc

# Material: pure tungsten
w = openmc.Material(name="tungsten")
w.add_element("W", 1.0)
w.set_density("g/cm3", 19.3)

# Geometry: a 10 cm radius ball; neutrons that leave it are gone
sphere = openmc.Sphere(r=10.0, boundary_type="vacuum")
cell = openmc.Cell(fill=w, region=-sphere)
geometry = openmc.Geometry([cell])

# Source: 14.1 MeV D-T fusion neutrons from the center, all directions
source = openmc.IndependentSource()
source.space = openmc.stats.Point((0, 0, 0))
source.angle = openmc.stats.Isotropic()
source.energy = openmc.stats.Discrete([14.1e6], [1.0])

settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.source = source
settings.particles = 10000
settings.batches = 10

# Tally 1: neutrons leaking out of the ball, sorted by energy
energy_bins = openmc.EnergyFilter([0.0, 1e6, 10e6, 14.2e6])
leak = openmc.Tally(name="leakage")
leak.filters = [openmc.SurfaceFilter(sphere), energy_bins]
leak.scores = ["current"]

# Tally 2: neutrons absorbed inside the tungsten
absorb = openmc.Tally(name="absorption")
absorb.filters = [openmc.CellFilter(cell)]
absorb.scores = ["absorption", "(n,2n)", "(n,3n)"]

model = openmc.Model(geometry, openmc.Materials([w]), settings,
                     openmc.Tallies([leak, absorb]))
sp_path = model.run()

with openmc.StatePoint(sp_path) as sp:
    leaked = sp.get_tally(name="leakage").mean.flatten()
    rates = sp.get_tally(name="absorption").mean.flatten()

print("\nPer neutron that started in the middle:")
print(f"  escaped total:      {leaked.sum():.3f}")
print(f"  absorbed:           {rates[0]:.3f}")
print(f"  (n,2n) reactions:   {rates[1]:.3f}")
print(f"  (n,3n) reactions:   {rates[2]:.3f}")
