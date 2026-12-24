import math
import openmc

R0, a, kappa = 185.0, 57.0, 1.75            # SPARC-size: major radius, half-width, elongation (cm)
BASE_LAYERS = [                             # (name, thickness in cm, material) from the plasma outward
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


def add_lithium(mat, frac, li6):
    # natural lithium if li6 is None, otherwise enriched to li6 % lithium-6
    if li6 is None:
        mat.add_element("Li", frac)
    else:
        mat.add_element("Li", frac, enrichment=li6, enrichment_target="Li6", enrichment_type="ao")


def make_materials(li6=None):
    w = openmc.Material(name="tungsten")
    w.add_element("W", 1.0)
    w.set_density("g/cm3", 19.3)

    steel = openmc.Material(name="steel")
    for el, frac in [("Fe", 0.68), ("Cr", 0.17), ("Ni", 0.12), ("Mo", 0.03)]:
        steel.add_element(el, frac, percent_type="wo")
    steel.set_density("g/cm3", 8.0)

    flibe = openmc.Material(name="flibe")   # molten salt Li2BeF4
    add_lithium(flibe, 2.0, li6)
    flibe.add_element("Be", 1.0)
    flibe.add_element("F", 4.0)
    flibe.set_density("g/cm3", 1.94)

    water = openmc.Material(name="water")
    water.add_elements_from_formula("H2O")
    water.set_density("g/cm3", 1.0)
    shield = openmc.Material.mix_materials([steel, water], [0.6, 0.4], "vo")
    shield.name = "shield"

    # neutron multipliers
    be = openmc.Material(name="beryllium")
    be.add_element("Be", 1.0)
    be.set_density("g/cm3", 1.85)

    pb = openmc.Material(name="lead")
    pb.add_element("Pb", 1.0)
    pb.set_density("g/cm3", 11.34)

    lipb = openmc.Material(name="lithium-lead")   # Pb-17Li: 83% lead, 17% lithium (by atoms)
    lipb.add_element("Pb", 0.83)
    add_lithium(lipb, 0.17, li6)
    lipb.set_density("g/cm3", 9.4)

    return {"tungsten": w, "steel": steel, "flibe": flibe, "shield": shield,
            "beryllium": be, "lead": pb, "lithium-lead": lipb}


def shell_volume(e1, e2):
    return 2 * math.pi**2 * R0 * ((a * kappa + e2) * (a + e2) - (a * kappa + e1) * (a + e1))


def build_model(particles=20000, batches=10, li6=None, multiplier=None, mult_thick=5.0):
    mats = make_materials(li6)
    layers = list(BASE_LAYERS)
    if multiplier is not None:                       # put the multiplier right behind the steel vessel
        layers.insert(3, ("multiplier", mult_thick, multiplier))

    surfaces = [openmc.ZTorus(a=R0, b=a * kappa, c=a)]
    extra, edges = 0.0, [0.0]
    for name, t, key in layers:
        extra += t
        edges.append(extra)
        surfaces.append(openmc.ZTorus(a=R0, b=a * kappa + extra, c=a + extra))
    boundary = openmc.Sphere(r=800, boundary_type="vacuum")

    cells = {"plasma": openmc.Cell(name="plasma", region=-surfaces[0])}
    for i, (name, t, key) in enumerate(layers):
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

    iw = [n for n, t, k in layers].index("tungsten armor")
    w_volume = shell_volume(edges[iw], edges[iw + 1])
    used = [mats[k] for k in dict.fromkeys(k for _, _, k in layers if k)]
    model = openmc.Model(geometry, openmc.Materials(used), settings)
    return model, cells, mats, w_volume


def dpa_per_second(damage_ev_per_neutron, w_volume):
    atoms = (19.3 / 183.84) * 6.022e23 * w_volume
    return 0.8 * damage_ev_per_neutron / (2 * E_D) * S / atoms
