import math                                   # math tools (pi, etc.)
import openmc                                 # the neutron transport code

# ---- SPARC-size shape (all lengths in cm) ----
R0 = 185.0                                    # major radius: center of the donut hole to the middle of the plasma
a = 57.0                                      # minor radius: half the plasma's width
kappa = 1.75                                  # elongation: plasma is 1.75x taller than it is wide
gap, w_thick, steel_thick = 5.0, 1.0, 5.0     # vacuum gap, tungsten armor, steel vessel thicknesses

def oval_torus(extra):                        # makes a donut with an oval cross-section...
    return openmc.ZTorus(a=R0, b=a * kappa + extra, c=a + extra)  # ...grown outward by "extra" cm (b = half-height, c = half-width)

t_plasma = oval_torus(0)                      # outer edge of the plasma
t_w_in = oval_torus(gap)                      # inner face of the tungsten (5 cm out from plasma)
t_w_out = oval_torus(gap + w_thick)           # outer face of the tungsten (6 cm out)
t_steel_out = oval_torus(gap + w_thick + steel_thick)  # outer face of the steel (11 cm out)
boundary = openmc.Sphere(r=600, boundary_type="vacuum")  # big sphere around everything; neutrons that hit it are deleted

# ---- Materials ----
tungsten = openmc.Material(name="tungsten")   # make a material called tungsten
tungsten.add_element("W", 1.0)                # 100% natural tungsten (all its isotopes)
tungsten.set_density("g/cm3", 19.3)           # tungsten's density

steel = openmc.Material(name="steel")         # make a material called steel
for el, frac in [("Fe", 0.68), ("Cr", 0.17), ("Ni", 0.12), ("Mo", 0.03)]:  # a simple stainless-steel recipe
    steel.add_element(el, frac, percent_type="wo")  # add each element by weight fraction ("wo" = weight)
steel.set_density("g/cm3", 8.0)               # steel's density

# ---- Cells: each layer is the space between two donuts ----
plasma = openmc.Cell(name="plasma", region=-t_plasma)  # inside the plasma donut (empty space; neutrons start here)
vac_gap = openmc.Cell(name="gap", region=+t_plasma & -t_w_in)  # outside plasma but inside tungsten = vacuum gap
w_cell = openmc.Cell(name="tungsten armor", fill=tungsten, region=+t_w_in & -t_w_out)  # the 1 cm tungsten layer
steel_cell = openmc.Cell(name="steel vessel", fill=steel, region=+t_w_out & -t_steel_out)  # the 5 cm steel layer
outside = openmc.Cell(name="outside", region=+t_steel_out & -boundary)  # empty space outside the vessel
geometry = openmc.Geometry([plasma, vac_gap, w_cell, steel_cell, outside])  # put all the layers together

# ---- Source: where neutrons start and how ----
source = openmc.IndependentSource()           # a neutron source
source.space = openmc.stats.CylindricalIndependent(  # pick start positions in cylinder coordinates:
    r=openmc.stats.Normal(R0, 20.0),          #   distance from donut center: bell curve around 185 cm, spread 20 cm
    phi=openmc.stats.Uniform(0, 2 * math.pi), #   angle around the donut: anywhere, evenly
    z=openmc.stats.Normal(0.0, 35.0),         #   height: bell curve around the midplane, spread 35 cm
)
source.angle = openmc.stats.Isotropic()       # neutrons fly off in random directions
source.energy = openmc.stats.Discrete([14.1e6], [1.0])  # every neutron starts at 14.1 MeV (D-T fusion)
source.constraints = {"domains": [plasma]}    # throw out any start point that lands outside the plasma

settings = openmc.Settings()                  # run settings
settings.run_mode = "fixed source"            # we supply the neutrons (not a fission chain reaction)
settings.source = source                      # use the source above
settings.particles = 20000                    # neutrons per batch
settings.batches = 10                         # number of batches (10 x 20,000 = 200,000 neutrons total)

# ---- Tallies: what to measure ----
energy_bins = openmc.EnergyFilter([0.0, 1e6, 10e6, 14.2e6])  # sort results by neutron energy: <1 MeV, 1-10 MeV, ~14 MeV
dmg = openmc.Tally(name="w damage")           # a tally named "w damage"
dmg.filters = [openmc.CellFilter(w_cell), energy_bins]  # only count inside the tungsten, split by neutron energy
dmg.scores = ["damage-energy", "flux"]        # measure damage energy (for dpa) and neutron flux

model = openmc.Model(geometry, openmc.Materials([tungsten, steel]), settings,  # bundle geometry, materials, settings...
                     openmc.Tallies([dmg]))   # ...and tallies into one model
sp_path = model.run()                         # run OpenMC; returns the path to the results file

with openmc.StatePoint(sp_path) as sp:        # open the results file
    t = sp.get_tally(name="w damage")         # grab our tally
    damage = t.get_values(scores=["damage-energy"]).flatten()  # damage energy (eV) per starting neutron, one per energy bin

# ---- Turn per-neutron numbers into real rates ----
P_fusion = 140e6                              # SPARC's design fusion power, in watts
E_fusion = 17.6e6 * 1.602e-19                 # energy of one D-T fusion: 17.6 MeV converted to joules
S = P_fusion / E_fusion                       # fusions (= neutrons) per second

b1, c1 = a * kappa + gap, a + gap             # half-height and half-width of tungsten's inner face
b2, c2 = b1 + w_thick, c1 + w_thick           # half-height and half-width of tungsten's outer face
V_w = 2 * math.pi**2 * R0 * (b2 * c2 - b1 * c1)  # tungsten volume = outer donut minus inner donut (oval donut volume = 2 pi^2 R0 b c)
atoms = (19.3 / 183.84) * 6.022e23 * V_w      # tungsten atoms = (density / molar mass) x Avogadro x volume

E_d = 90.0                                    # displacement threshold for tungsten (eV), same as SRIM
dpa_per_s = 0.8 * damage.sum() / (2 * E_d) * S / atoms  # NRT displacements per neutron x neutrons/s / atoms = dpa per second
seconds_per_year = 3.156e7                    # seconds in a year

print(f"\nNeutrons per second at {P_fusion/1e6:.0f} MW: {S:.2e}")  # print the neutron rate
print(f"Tungsten armor volume: {V_w/1e6:.3f} m^3")  # print the tungsten volume in cubic meters
for label, d in zip(["below 1 MeV", "1-10 MeV", "near 14 MeV"], damage):  # for each energy group...
    print(f"  damage share {label:12s}: {100 * d / damage.sum():5.1f} %")  # ...print its share of the damage
print(f"\nAverage tungsten damage rate: {dpa_per_s:.2e} dpa per second")  # dpa per second
print(f"Per full-power year:          {dpa_per_s * seconds_per_year:.2f} dpa")  # dpa per year if it ran nonstop
print(f"Your ion-beam KMC rate (1e-3 dpa/s) is {1e-3 / dpa_per_s:,.0f}x faster")  # compare to your KMC dose rate
