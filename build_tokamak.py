import math
import openmc

R0, a, kappa = 185.0, 57.0, 1.75            # SPARC-size: major radius, half-width, elongation (cm)
LAYERS = [                                  # (name, thickness in cm, material) from the plasma outward
    ("gap", 5.0, None),
    ("tungsten armor", 1.0, "tungsten"),
    ("steel vessel", 5.0, "steel"),
    ("FLiBe blanket", 50.0, "flibe"),
    ("shield", 30.0, "shield"),
    ("magnet", 20.0, "steel"),
]
P_FUSION = 140e6                            # watts
S = P_FUSION / (17.6e6 * 1.602e-19)         # neutrons per second
E_D = 90.0                                  # tungsten displacement threshold (eV)

def make_materials(li6=None):
    w = openmc.Material(name="tungsten")
    w.add_element("W", 1.0)
    w.set_density("g/cm3", 19.3)
    steel = openmc.Material(name="steel")
    for el, frac in [("Fe", 0.68), ("Cr", 0.17), ("Ni", 0.12), ("Mo", 0.03)]:
        steel.add_element(el, frac, percent_type="wo")
    steel.set_density("g/cm3", 8.0)
    flibe = openmc.Material(name="flibe")   # molten salt Li2BeF4: breeds tritium from lithium
    if li6 is None:
        flibe.add_elements_from_formula("Li2BeF4")
    else:
        flibe.add_elements_from_formula("Li2BeF4", enrichment=li6, enrichment_target="Li6", enrichment_type="ao")
    flibe.set_density("g/cm3", 1.94)
    water = openmc.Material(name="water")
    water.add_elements_from_formula("H2O")
    water.set_density("g/cm3", 1.0)
    shield = openmc.Material.mix_materials([steel, water], [0.6, 0.4], "vo")  # 60% steel, 40% water by volume
    shield.name = "shield"
    return {"tungsten": w, "steel": steel, "flibe": flibe, "shield": shield}

def shell_volume(e1, e2):
    # volume between two oval donuts grown out by e1 and e2 cm
    return 2 * math.pi**2 * R0 * ((a * kappa + e2) * (a + e2) - (a * kappa + e1) * (a + e1))

def build_model(particles=20000, batches=10, li6=None):
    mats = make_materials(li6)
    surfaces = [openmc.ZTorus(a=R0, b=a * kappa, c=a)]   # plasma edge
    extra, edges = 0.0, [0.0]
    for name, t, key in LAYERS:
        extra += t
        edges.append(extra)
        surfaces.append(openmc.ZTorus(a=R0, b=a * kappa + extra, c=a + extra))
    boundary = openmc.Sphere(r=800, boundary_type="vacuum")

    cells = {"plasma": openmc.Cell(name="plasma", region=-surfaces[0])}
    for i, (name, t, key) in enumerate(LAYERS):
        fill = mats[key] if key else None
        cells[name] = openmc.Cell(name=name, fill=fill, region=+surfaces[i] & -surfaces[i + 1])
    outside = openmc.Cell(name="outside", region=+surfaces[-1] & -boundary)
    geometry = openmc.Geometry(list(cells.values()) + [outside])

    source = openmc.IndependentSource()
    source.space = openmc.stats.CylindricalIndependent(
        r=openmc.stats.Normal(R0, 20.0),
        phi=openmc.stats.Uniform(0, 2 * math.pi),
        z=openmc.stats.Normal(0.0, 35.0),
    )
    source.angle = openmc.stats.Isotropic()
    source.energy = openmc.stats.Discrete([14.1e6], [1.0])
    source.constraints = {"domains": [cells["plasma"]]}

    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.source = source
    settings.particles = particles
    settings.batches = batches

    w_volume = shell_volume(edges[1], edges[2])           # tungsten is layer 2 (after the gap)
    model = openmc.Model(geometry, openmc.Materials(list(mats.values())), settings)
    return model, cells, mats, w_volume

def dpa_per_second(damage_ev_per_neutron, w_volume):
    atoms = (19.3 / 183.84) * 6.022e23 * w_volume
    return 0.8 * damage_ev_per_neutron / (2 * E_D) * S / atoms
