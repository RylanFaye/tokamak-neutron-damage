# Neutron damage, transmutation and tritium breeding in a SPARC-size tokamak wall

OpenMC simulations of what 14.1 MeV fusion neutrons do to the tungsten armor of a
SPARC-size tokamak run like a power plant: how fast the wall is damaged, where the
damage is worst, what the tungsten turns into, how much tritium the blanket can breed,
and what the wall's conditions mean for my earlier
[tungsten radiation damage study](https://github.com/RylanFaye/tungsten-radiation-damage).

![Damage map](damage_map.png)

## Main results

- **Wall damage:** the 1 cm tungsten armor gets **4.7 dpa per full-power year** on average,
  from 4.0 dpa/yr at the top and bottom to 5.2 dpa/yr at the midplane (a 1.31x spread).
  An earlier version said 3.3; see [why the number changed](#why-the-damage-number-changed).
- **Transmutation:** after one full-power year the tungsten holds about **3,300 appm rhenium,
  1,100 appm tantalum and 86 appm osmium**.
- **Gas production:** about 2.2 appm helium per year (**about 0.5 appm He per dpa**, roughly 26x less
  than steel's ~12) and 9 appm hydrogen per year.
- **Tritium breeding:** a 50 cm FLiBe blanket breeds 1.04 tritium per fusion with natural
  lithium, passes the 1.1 plant minimum near 20% lithium-6, and plateaus at about 1.15.
  A 5 cm lithium-lead multiplier raises it to **1.24**.
- **Link to the tungsten study:** the reactor damage rate here (1.49e-7 dpa/s) is about
  6,700x slower than the ion-beam rate (1e-3 dpa/s) used in that study's kinetic Monte Carlo.

## Why the damage number changed

The first version used ENDF/B-VIII.0 data for everything and gave 3.3 dpa/yr. For fast neutrons,
that library gives tungsten about half the damage it gives tantalum, the element right next to it
(430 vs 882 barns at 14.1 MeV), which didn't make sense. The cause is its tungsten (n,2n) recoil
data, which [Chen et al. (2021)](https://doi.org/10.1016/j.fusengdes.2021.112594) call questionable:
they found other libraries give 44% to 66% more damage for tungsten in ITER.

I now use the TENDL-2019 files for tungsten only (`better_tungsten.py`) and ENDF/B-VIII.0 for
everything else:

| | ENDF/B-VIII.0 tungsten | TENDL-2019 tungsten |
|---|---|---|
| Average damage (dpa/yr) | 3.3 | **4.7** |
| Lowest to highest around the wall (dpa/yr) | 2.9 to 3.6 | 4.0 to 5.2 |
| Helium (appm/yr) | 3.0 | 2.2 |
| Tritium breeding, natural lithium | 1.04 | 1.05 |

Steps 1 to 4 and 6 below were run with the original ENDF/B-VIII.0 tungsten, so their dpa numbers
are too low. The breeding results barely depend on it.

## The model

| Layer (plasma outward) | Thickness | Material |
|---|---|---|
| Plasma | 1.85 m major radius, 0.57 m half-width, 1.75 elongation | neutron source |
| Gap | 5 cm | vacuum |
| First-wall armor | 1 cm | tungsten |
| Vessel | 5 cm | stainless steel (Fe/Cr/Ni/Mo) |
| (optional) multiplier | 5 cm | Be, Pb or Pb-17Li |
| Blanket | 50 cm | FLiBe (Li2BeF4) |
| Shield | 30 cm | 60% steel, 40% water |
| Magnet stand-in | 20 cm | steel |

- **Source:** 140 MW of D-T fusion = 4.97e19 neutrons/s, all at 14.1 MeV, spread through the
  plasma as a ring peaked at the midplane.
- **Data:** OpenMC 0.16 with ENDF/B-VIII.0 cross sections, with TENDL-2019 for tungsten;
  ENDF/B-VIII.1 fast depletion chain.
- **dpa:** OpenMC's damage-energy tally converted with the NRT formula (E_d = 90 eV for W).

## Step by step

### 1. Test: 14 MeV neutrons in a 10 cm tungsten ball (`test_sphere.py`, `sphere_damage.py`)
One neutron in gave **1.725 neutrons out**, almost entirely from (n,2n) reactions (0.714 per
starting neutron). Neutrons near 14 MeV made only 1.8 collisions each but did 45% of the
damage (about 18 keV of damage energy per collision vs 2 keV below 1 MeV).

### 2. Tokamak without and with a blanket (`tokamak_v1.py`, `tokamak_v2.py`, `build_tokamak.py`)
With the original tungsten data, tungsten + steel only gave 2.86 dpa/yr. Adding the blanket, shield and magnet raised it to
3.31 dpa/yr, because neutrons that slowed down in the blanket scattered back into the armor
(the share of damage from neutrons below 1 MeV rose from 26% to 34%).

### 3. Lithium-6 enrichment (`scan_li6.py`)
![Li-6 scan](li6_scan.png)

Breeding rises fast up to ~20% lithium-6 and then flattens: once nearly every slow neutron is
caught, the blanket is limited by the number of neutrons, not by lithium.

### 4. Neutron multipliers (`multiplier_study.py`)
![Multiplier study](multiplier_study.png)

| Multiplier (5 cm, 60% Li-6) | Breeding ratio |
|---|---|
| none | 1.15 |
| beryllium | 1.14 |
| lead | 1.22 |
| lithium-lead | 1.24 |

Beryllium made the most extra neutrons but bred the least tritium. As a light nucleus it slows
neutrons quickly, and many of those slow neutrons scattered back into the tungsten and steel,
where they were captured instead of reaching the lithium. Lead multiplies without slowing
neutrons much; lithium-lead also breeds in the same layer.

### 5. Damage around the wall (`damage_map.py`)
Damage peaks at the midplane (outer 5.2, inner 5.2 dpa/yr) and is lowest at the top and bottom
(4.0 dpa/yr), which are farthest from where most neutrons are born. The inner wall is a smaller
ring (about half the area per slice) but sees less of the plasma, and the two effects nearly cancel.

### 6. One year of transmutation (`tokamak_deplete.py`, `transmutation_1yr.txt`)
Rhenium comes from neutron capture (W-186 -> W-187 -> Re-187, and W-184 -> W-185 -> Re-185),
which favors slow neutrons. Tantalum comes from (n,2n) (W-182 -> W-181, which decays by
electron capture to Ta-181), which needs fast neutrons. Osmium is a second step (Re -> Os),
so it starts slow and curves upward.

### 7. Reactor conditions for the tungsten study (`reactor_conditions.py`)
![Spectrum](neutron_spectrum_w.png)

`reactor_conditions.csv` holds the armor's damage rate, helium and hydrogen production and
neutron flux; `neutron_spectrum_w.csv` holds the 100-group neutron spectrum. The spectrum shows
the 14 MeV source spike, a broad hump near 500 keV, and a deep dip near 19 eV from the
tungsten-186 capture resonance that makes rhenium.

## Caveats

- No holes for ports, heating antennas or the divertor, so breeding is optimistic.
- The same layer thicknesses on the inner and outer walls; a real inboard side is far thinner.
- Simplified source: one energy (14.1 MeV) and a simple ring shape, not a full plasma profile.
- SPARC itself runs short pulses; "per full-power year" means a SPARC-size machine run nonstop.
- dpa uses the NRT formula, a standard but simple estimate.
- The dpa and helium numbers depend on which nuclear data file is used for tungsten (see above).
- Helium here is only what neutrons make inside the metal. Helium ions from the plasma hitting
  the surface are not included and would dominate in the top nanometers.
- Simplified materials (no copper heat sink or cooling channels).

## Next steps

- Turn the neutron spectrum into a knock-on (PKA) energy spectrum to choose realistic cascade
  energies for molecular dynamics.
- Feed `reactor_conditions.csv` into the tungsten study at reactor damage rates (tungsten v2.0).
- A realistic thin inboard wall and ports.

## How to run

```bash
conda create -n openmc-env -c conda-forge python=3.12 openmc
conda activate openmc-env
export OPENMC_CROSS_SECTIONS=/path/to/endfb-viii.0-hdf5/cross_sections.xml
python better_tungsten.py     # downloads the TENDL-2019 tungsten files (only needed once)
export OPENMC_CROSS_SECTIONS=$PWD/cross_sections_better_w.xml
python tokamak_v2.py          # each script runs on its own
```
`tokamak_deplete.py` also needs an OpenMC depletion chain file (edit the `chain =` line).

## License

MIT (see `LICENSE`).
