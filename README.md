# Surakkha · সুরক্ষা

**Where does Kolkata flood, how deep, for how long, and which buildings can help still reach?** *Surakkha*
(সুরক্ষা) is Bengali for protection. It is an open flood model of Kolkata, building by building, made from free
satellite data and checked against independent measurements at every step.

Status: **phase 1 in progress.** The ground model and the water engine work and are checked. The real storm of
22–23 September 2025 has been rebuilt and tested against the places reported flooded: the model finds central
Kolkata's flooding but misses the south-east, where a canal overflowed; canal capacity and the tide are being added.
Nothing here is a forecast or an official warning.

![Simulated deepest water for 150 mm of rain in 6 hours over Kolkata](results/storm_25mmh_6h_drain6_max_depth.png)

## Why

On 22–23 September 2025 the heaviest rain in Kolkata since 1988 fell overnight, and at least 12 people died, most of
them electrocuted in flooded streets. The city has an official flood warning system; there is no open model that
shows water street by street, that anyone can run and check, and that joins flooding to fire access, ground sinking
and every building, as Surakkha does with [Mohanagar](https://github.com/Shakhtar-Sankur/Mohanagar) and
[Abanamon](https://github.com/Shakhtar-Sankur/Abanamon).

## How

1. **The ground** (`surakkha/ground.py`). The free Copernicus GLO-30 elevation model measures rooftops and trees, not
   the ground; over a city that changes by only a few metres, that error decides where water goes. Every building
   outline from Mohanagar is drawn onto it, only open pixels are kept, and the gaps under buildings are filled. What
   is left is corrected with NASA ICESat-2 laser ground heights from half of the satellite passes and **tested on
   the other half**, which the correction never sees:

   | Against ICESat-2 (test passes only) | Open ground | Built-up |
   |---|---|---|
   | Copernicus GLO-30 as published | +0.29 m, spread 0.95 m | **+3.95 m**, spread 2.40 m |
   | **Surakkha ground** | **−0.05 m**, spread 0.59 m | **−0.08 m**, spread 1.13 m |

   (Median difference and robust spread, NMAD, over 2,295 and 1,926 laser points from 27 passes.) Kolkata's ground
   lies between 0.5 and 7 m above sea level, so this is enough to find the city's low basins, not yet to give the
   exact depth in a single lane.
2. **The grids** (`surakkha/prep.py`), 20 m cells: ground height; each cell's open share from Mohanagar's building
   outlines; parks and gardens, where rain soaks in; canals, drains and the Hooghly, where water leaves the city;
   ponds and lakes (OpenStreetMap).
3. **The water** (`surakkha/engine.py`): shallow water in the local-inertial form used by the LISFLOOD-FP urban flood
   model (Bates et al. 2010), with buildings as porosity: water is stored and flows only in the open part of each
   cell (Sanders et al. 2008). Outflows are limited so no cell gives more water than it holds. Its self-test: still
   water over rough ground stays still to 2×10⁻¹⁴ m, and every litre of rain on a closed basin is accounted for to
   1×10⁻¹⁶.
4. **A storm** (`surakkha/run.py`): rain at a given rate for a given time, then 12 hours of draining; the deepest
   water and the hours above 10 cm for every cell, every building and every ward.

## First storm: 150 mm in 6 hours

The scale of September 2025, with the city's drains assumed to take 6 mm an hour everywhere (KMC's own drainage
and pumping figures would replace this). Run time: 6.5 minutes on 4 CPU cores.

| | |
|---|---|
| Land under more than 10 / 30 / 50 cm of water at some point | **89 / 49 / 28 km²** |
| Buildings with more than 30 cm of water at the door | **41,252** of 334,541 |
| Buildings wet (above 10 cm) for more than 6 hours | **57,905** |
| Rain accounted for (standing + drained + soaked) | all of it, to 6×10⁻¹⁶ |

The wards with the largest share of buildings over 30 cm: 49 (Bowbazar, Sealdah), 17 (Darjipara), 52 (Taltala,
Janbazar), 43 (Burrabazar), 23 (Posta, Jorasanko), 60 (Park Circus), 129 (Behala), 39 and 44 (College Street),
91 (Kasba, Dhakuria). Several are places named again and again in reports of waterlogging; that is encouraging,
but it is not yet a check. Per building: `results/storm_25mmh_6h_drain6_buildings.csv.gz`; per ward:
`results/storm_25mmh_6h_drain6_wards.json`.

## Checks against real floods

**Radar (inconclusive).** Sentinel-1 caught three floods over the whole city (17 August 2019, Cyclone Sitrang on
24 October 2022, Cyclone Dana on 25 October 2024); each was compared with dry days on the same orbit
(`surakkha/sar.py`). Newly dark (wet) open land was 0.46%, 0.18% and 0.14% of what could be judged, against
0.24–0.37% between two dry days, and radar water was only 0.99–1.27 times as common where the model floods as
elsewhere (two dry days: 0.75–1.10). At 20 m and an evening pass, radar does not see Kolkata's flooding, which is in
streets between walls and often drains within hours. This check neither supports nor rejects the model
(`results/sar_check.json`).

**The storm of 22–23 September 2025.** Rebuilt from KMC's own rain gauges as reported that day (Garia Kamdahari
332 mm, Jodhpur Park 285, Kalighat 280, Topsia 275, Ballygunge 264, Thanthania 195; IMD Alipore 251) spread over the
city, with IMD's timing (98 mm between 3 and 4 am), and run for 39 hours (`surakkha/storm2025.py`). The test was
fixed before the result was seen (`surakkha/check2025.py`): for each place reported flooded, the share of land the
model flooded over 30 cm, ranked against places of the same kind. 50 is what chance gives, 100 the most flooded:

| Reported flooded | Rank | Reported flooded | Rank |
|---|---|---|---|
| Maddox Square (pandal) | **91** | Jadavpur | 65 |
| College Street (book market) | **85** | Garia | 53 |
| Rash Behari Avenue (closed) | **85** | EM Bypass (closed) | 49 |
| Chittaranjan Avenue (closed) | **67** | Bijoygarh | 48 |
| | | Bansdroni | 41 |
| | | Netaji Nagar | 31 |

Mean rank 61.6 against 50; 6 of 10 above chance, too few places to be convincing. Central Kolkata is found; the
south-east is not, and the model drains Garia, Bansdroni, Bijoygarh and Jadavpur within hours where they stayed
waterlogged for three days. The reports say Tolly's Nullah (Adi Ganga) overflowed that night, and the model treats
every canal as a drain without limit. That is the next fix, checked again by the same test, unchanged.

## What it will not claim

It does not know the underground drains, the pumping stations or how well they work on a given night; their effect
is one assumed rate until KMC's figures are known. Many small ponds are missing from the open map and show as
"flooded" low spots. A 20 m cell is larger than a lane. Every result is a scenario for planning and preparation,
not a forecast, a warning, or a statement about any single building.

## Next

* Canals with a capacity and their own water level, so they can fill and overflow, and outfalls to the Hooghly
  limited by the tide; then the September 2025 test again, unchanged.
* NASA GPM IMERG half-hourly rain for real storms, alongside KMC's gauges.
* Flooded lanes joined to Fire Reach: which buildings a fire engine can still reach in a flood.
* A Flood module in the Mohanagar viewer.

## Run

```
pip install -r requirements.txt
python surakkha/fetch.py                     # GLO-30 tile and ICESat-2 passes into data/ (no login)
python surakkha/ground.py ../mohanagar       # needs a Mohanagar checkout with model/
python surakkha/prep.py ../mohanagar
python surakkha/engine.py                    # self-test
python surakkha/run.py ../mohanagar 25 6 6   # rain mm/h, hours, drains mm/h
python surakkha/storm2025.py                 # the September 2025 storm
python surakkha/check2025.py ../mohanagar    # the test against places reported flooded
python surakkha/sar.py RTC_FOLDER && python surakkha/sar.py check   # the radar check (HyP3 RTC images)
```

## Data

Copernicus GLO-30 DEM © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS
by the European Union and ESA. NASA ICESat-2 ATL08 (via OpenAltimetry). Buildings, wards: Mohanagar (map data ©
OpenStreetMap contributors, ODbL; Google Open Buildings, CC BY 4.0; Microsoft Building Footprints, CDLA Permissive
2.0; ward boundaries DataMeet, CC BY-SA). Contains modified Copernicus Sentinel data. Code: MIT.
