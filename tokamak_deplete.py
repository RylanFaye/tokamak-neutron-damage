import os
import openmc
import openmc.deplete
from build_tokamak import build_model, S


def main():
    model, cells, mats, w_volume = build_model(particles=10000, batches=10)
    w = mats["tungsten"]
    w.depletable = True                        # only the tungsten changes over time
    w.volume = w_volume

    chain = os.path.expanduser("~/nuclear_data/chain_endfb81_fast.xml")
    op = openmc.deplete.CoupledOperator(model, chain_file=chain,
                                        normalization_mode="source-rate",
                                        reduce_chain_level=5)   # only track what W can become in 5 steps
    steps = [30.0] * 12                        # 12 steps of 30 days = about one full-power year
    integrator = openmc.deplete.PredictorIntegrator(op, steps, source_rates=[S] * len(steps),
                                                    timestep_units="d")
    integrator.integrate()

    res = openmc.deplete.Results("depletion_results.h5")
    W_atoms = (19.3 / 183.84) * 6.022e23 * w_volume
    groups = {
        "Re": ["Re185", "Re186", "Re187"],
        "Os": ["Os186", "Os187", "Os188", "Os189", "Os190", "Os192"],
        "Ta": ["Ta181", "Ta182"],
    }
    totals = {}
    t = None
    for el, nucs in groups.items():
        tot = None
        for nuc in nucs:
            try:
                t, n = res.get_atoms(w, nuc)
            except Exception:
                continue
            tot = n if tot is None else tot + n
        totals[el] = tot

    print("\nTransmutation products in the tungsten armor (appm = atoms per million)")
    print("  days      Re        Os        Ta")
    for i, sec in enumerate(t):
        row = "  ".join(f"{1e6 * totals[el][i] / W_atoms:8.1f}" if totals[el] is not None else "     n/a"
                        for el in groups)
        print(f"  {sec / 86400:5.0f}  {row}")


if __name__ == "__main__":
    main()
