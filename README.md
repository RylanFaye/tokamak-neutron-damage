# Neutron damage, transmutation and tritium breeding in a SPARC-size tokamak wall

OpenMC simulations of what 14.1 MeV fusion neutrons do to the tungsten armor of a
SPARC-size tokamak run like a power plant: how fast the wall is damaged, where the
damage is worst, what the tungsten turns into, how much tritium the blanket can breed,
and what the wall's conditions mean for my earlier
[tungsten radiation damage study](https://github.com/RylanFaye/tungsten-radiation-damage).

![Damage map](damage_map.png)

## Main results

- **Wall damage:** the 1 cm tungsten armor gets **3.3 dpa per full-power year** on average,
  from 2.9 dpa/yr at the top and bottom to 3.6 dpa/yr at the outer midplane (a 1.27x spread).
- **Transmutation:** after one full-power year the tungsten holds about **3,300 appm rhenium,
  1,100 appm tantalum and 86 appm osmium**.
- **Gas production:** about 3 appm helium per year (**0.9 appm He per dpa**, roughly 13x less
  than steel's ~12) and 9 appm hydrogen per year.
- **Tritium breeding:** a 50 cm FLiBe blanket breeds 1.04 tritium per fusion with natural
  lithium, passes the 1.1 plant minimum near 20% lithium-6, and plateaus at about 1.15.
  A 5 cm lithium-lead multiplier raises it to **1.24**.
- **Link to the tungsten study:** the reactor damage rate here (1.05e-7 dpa/s) is about
  9,500x slower than the ion-beam rate (1e-3 dpa/s) used in that study's kinetic Monte Carlo.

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
- **Data:** OpenMC 0.16 with ENDF/B-VIII.0 cross sections; ENDF/B-VIII.1 fast depletion chain.
- **dpa:** OpenMC's damage-energy tally converted with the NRT formula (E_d = 90 eV for W).

## Step by step

### 1. Test: 14 MeV neutrons in a 10 cm tungsten ball (`test_sphere.py`, `sphere_damage.py`)
One neutron in gave **1.725 neutrons out**, almost entirely from (n,2n) reactions (0.714 per
starting neutron). Neutrons near 14 MeV made only 1.8 collisions each but did 45% of the
damage (about 18 keV of damage energy per collision vs 2 keV below 1 MeV).

### 2. Tokamak without and with a blanket (`tokamak_v1.py`, `tokamak_v2.py`, `build_tokamak.py`)
Tungsten + steel only: 2.86 dpa/yr. Adding the blanket, shield and magnet raised it to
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
Damage peaks at the midplane (outer 3.6, inner 3.6 dpa/yr) and is lowest at the top and bottom
(2.9 dpa/yr), which are farthest from where most neutrons are born. The inner wall is a smaller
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
python tokamak_v2.py          # each script runs on its own
```
`tokamak_deplete.py` also needs an OpenMC depletion chain file (edit the `chain =` line).

## License

MIT (see `LICENSE`).
