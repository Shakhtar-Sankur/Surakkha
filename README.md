# Surakkha · সুরক্ষা

**Where does Kolkata flood, how deep, for how long, and which buildings can help still reach?** *Surakkha*
(সুরক্ষা) is Bengali for protection. It is an open flood model of Kolkata, building by building, made from free
satellite data and checked against independent measurements at every step.

Status: **phase 1 in progress.** The ground model and the water engine work and are checked. The real storm of
22–23 September 2025 has been rebuilt three times and tested each time against the places reported flooded, by a
test fixed in advance: the model finds central Kolkata's flooding but not the south-east's, where water stood for
three days. Nothing here is a forecast or an official warning.

![Simulated deepest water for 150 mm of rain in 6 hours over Kolkata](results/storm_25mmh_6h_drain6_max_depth.png)

## Why

On 22–23 September 2025 the heaviest rain in Kolkata since 1988 fell overnight, and at least 12 people died, most of
them electrocuted in flooded streets. The city has an official flood warning system; there is no open model that
shows water street by street, that anyone can run and check, and that joins flooding to fire access, ground sinking
and every building, as Surakkha does with [Mohanagar](https://github.com/Shakhtar-Sankur/Mohanagar) and
[Abanamon](https://github.com/Shakhtar-Sankur/Abanamon).

## How

The model covers a 26 × 27 km box around KMC (88.25–88.50°E, 22.40–22.65°N, `surakkha/window.py`), so that the
city's edge is not the model's edge.

1. **The ground** (`surakkha/ground.py`). The free Copernicus GLO-30 elevation model measures rooftops and trees, not
   the ground; over a city that changes by only a few metres, that error decides where water goes. Every building
   outline is drawn onto it (625,921: Mohanagar's inside its area, Google Open Buildings and Microsoft footprints
   beyond it, `surakkha/outlines.py`), only open pixels are kept, and the gaps under buildings are filled. What
   is left is corrected with NASA ICESat-2 laser ground heights from half of the satellite passes and **tested on
   the other half**, which the correction never sees:

   | Against ICESat-2 (test passes only) | Open ground | Built-up |
   |---|---|---|
   | Copernicus GLO-30 as published | +0.42 m, spread 0.99 m | **+3.68 m**, spread 2.25 m |
   | **Surakkha ground** | **−0.09 m**, spread 0.56 m | **−0.05 m**, spread 0.89 m |

   (Median difference and robust spread, NMAD, over 4,209 and 2,024 laser points from the 32 test passes; 31 other
   passes were used for the correction.) Kolkata's ground
   lies between 0.5 and 7 m above sea level, so this is enough to find the city's low basins, not yet to give the
   exact depth in a single lane.
2. **The grids** (`surakkha/prep.py`), 20 m cells: ground height; each cell's open share from Mohanagar's building
   outlines; parks and gardens, where rain soaks in; canals, drains and the Hooghly; ponds and lakes (OpenStreetMap,
   fetched for the whole box by `surakkha/fetch.py`).
3. **The water** (`surakkha/engine.py`): shallow water in the local-inertial form used by the LISFLOOD-FP urban flood
   model (Bates et al. 2010), with buildings as porosity: water is stored and flows only in the open part of each
   cell (Sanders et al. 2008). Outflows are limited so no cell gives more water than it holds. The Hooghly is a
   tidal water level with one-way gates: city water enters it only while it stands higher than the river. At the
   model's edge, water leaves only as fast as it can flow down the ground. Its self-test: still water over rough
   ground stays still to 2×10⁻¹⁴ m, and rain on a closed basin, on a basin beside a gated river at high tide, and on
   open ground draining over the edge is accounted for to 10⁻¹⁴ or better.
4. **A storm** (`surakkha/run.py`): rain at a given rate for a given time, then 12 hours of draining; the deepest
   water and the hours above 10 cm for every cell, every building and every ward.

## First storm: 150 mm in 6 hours

The scale of September 2025, with the city's drains assumed to take 6 mm an hour everywhere (KMC's own drainage
and pumping figures would replace this), run on the first map and again on the enlarged map with canals and the tidal
river. Run time on the enlarged map: 22 minutes on 4 CPU cores.

| | First map | Enlarged map |
|---|---|---|
| Buildings with more than 30 cm of water at the door | **41,252** of 334,541 | **40,923** of 339,873 |
| Buildings with more than 50 cm | 24,630 | 22,675 |
| Buildings wet (above 10 cm) for more than 6 hours | 57,905 | 58,619 |
| Land under more than 10 / 30 / 50 cm (the enlarged map covers more land) | 89 / 49 / 28 km² | 147 / 76 / 41 km² |
| Rain accounted for (standing + drained + soaked) | all of it, to 6×10⁻¹⁶ | all of it, to 4×10⁻¹⁵ |

The buildings affected barely change between the two maps. On the enlarged map the wards with the largest share of
buildings over 30 cm are 17 (Darjipara, 47%), 50, 23 (Posta, Jorasanko), 30, 129 (Behala), 44 (College Street),
119, 40, 99 and 62; on the first map they were 49, 17, 52, 43, 23, 60, 129, 39, 44 and 91. Several are places named
again and again in reports of waterlogging; that is encouraging, but it is not a check (the September 2025 test
below is). Per building: `results/storm_25mmh_6h_drain6_v3_buildings.csv.gz`; per ward:
`results/storm_25mmh_6h_drain6_v3_wards.json` (first map: the same names without `_v3`).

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
fixed before the first result was seen and has not been changed since (`surakkha/check2025.py`): for each place
reported flooded, the share of land the model flooded over 30 cm, ranked against places of the same kind. 50 is what
chance gives, 100 the most flooded. Three versions of the model, each run on the same storm:

* **v1**: the first map; every canal and the river take all the water that reaches them.
* **v2**: canals cut 2.5 m below their banks, which fill and spill like any other cell; water leaves the city only
  into the Hooghly, through one-way gates, while it stands higher than the tide (±2 m around the mapped 1.7 m).
* **v3**: v2 on the enlarged map, so that Garia and the south-east are no longer at the model's edge.

| Reported flooded | v1 | v2 | v3 |
|---|---|---|---|
| Rash Behari Avenue (closed) | 85 | 81 | **90** |
| College Street (book market) | 85 | 79 | **90** |
| Garia | 53 | 57 | **75** |
| EM Bypass (closed) | 49 | 55 | **68** |
| Maddox Square (pandal) | 91 | 87 | 67 |
| Chittaranjan Avenue (closed) | 67 | 58 | 66 |
| Jadavpur | 65 | 70 | 60 |
| Netaji Nagar | 31 | 46 | 44 |
| Bijoygarh | 48 | 41 | 28 |
| Bansdroni | 41 | 30 | 23 |
| **Mean rank** (50 = chance) | **61.6** | **60.4** | **61.0** |
| Above chance | 6 of 10 | 7 of 10 | 7 of 10 |

Central Kolkata is found by every version; the south-east is not. All three drain Garia, Bansdroni, Bijoygarh and
Jadavpur within hours, where they stayed waterlogged for three days. Ten places are too few to be convincing either
way. Giving the canals depth, the river a tide and the map more room did not change the overall score, so the
remaining suspect is the one assumed drain rate of 6 mm an hour everywhere; it will be replaced by KMC's own
figures, not tuned to this test. Every v3 litre of rain is accounted for to 8×10⁻¹⁶
(`results/check_storm2025_v1.json`, `_tide2.json` for v2, `_v3.json`).

**Satellite rain (NASA GPM IMERG).** For the same 24 hours, IMERG's half-hourly rain over the city adds up to
24–52 mm, against 195–332 mm at KMC's gauges: 6 to 10 times too little, though it puts the heaviest rain at
2:30–3:30 am, as IMD did. For a short, intense storm over a city, it cannot replace the gauges.

## What it will not claim

It does not know the underground drains, the pumping stations or how well they work on a given night; their effect
is one assumed rate until KMC's figures are known. Many small ponds are missing from the open map and show as
"flooded" low spots. A 20 m cell is larger than a lane. Every result is a scenario for planning and preparation,
not a forecast, a warning, or a statement about any single building.

## Next

* KMC's drainage and pumping capacity in place of one assumed rate; then the September 2025 test again, unchanged.
* A second storm, with its reported places listed before the model is run.
* Flooded lanes joined to Fire Reach: which buildings a fire engine can still reach in a flood.

## Run

```
pip install -r requirements.txt
python surakkha/fetch.py                     # GLO-30, ICESat-2 passes, OpenStreetMap water and parks (no login)
python surakkha/outlines.py ../mohanagar     # building outlines; needs a Mohanagar checkout with model/
python surakkha/ground.py
python surakkha/prep.py
python surakkha/engine.py                    # self-test
python surakkha/run.py ../mohanagar 25 6 6   # rain mm/h, hours, drains mm/h
python surakkha/storm2025.py 2.0 storm2025_v3              # the September 2025 storm (tide ±m; 0 = v1)
python surakkha/check2025.py ../mohanagar storm2025_v3     # the test against places reported flooded
python surakkha/export.py storm2025_v3                     # the flood map for the Mohanagar viewer (results/*_flood.tif)
python surakkha/sar.py RTC_FOLDER && python surakkha/sar.py check   # the radar check (HyP3 RTC images)
```

## Data

Copernicus GLO-30 DEM © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS
by the European Union and ESA. NASA ICESat-2 ATL08 (via OpenAltimetry). Buildings, wards: Mohanagar (map data ©
OpenStreetMap contributors, ODbL; Google Open Buildings, CC BY 4.0; Microsoft Building Footprints, CDLA Permissive
2.0; ward boundaries DataMeet, CC BY-SA). Beyond Mohanagar's area: Google Open Buildings (CC BY 4.0) and Microsoft
Building Footprints (CDLA Permissive 2.0); water and parks © OpenStreetMap contributors, ODbL. NASA GPM IMERG (GES DISC), for the
rain comparison only. Contains modified Copernicus Sentinel data. Code: MIT.
