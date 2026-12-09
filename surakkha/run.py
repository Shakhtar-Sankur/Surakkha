# One storm over Kolkata: depth everywhere, at every building and in every ward.
# Usage: python surakkha/run.py ../mohanagar [rain_mm_per_h hours drain_mm_per_h name]
#   default: 25 mm/h for 6 h (150 mm, the scale of 22-23 September 2025), then 12 h with no rain;
#   the city's drains take 6 mm/h everywhere (an assumption until KMC's own figure is known).
import csv, gzip, json, os, sys, time
import numpy as np
import pyproj
os.environ.setdefault('PROJ_DATA', pyproj.datadir.get_data_dir())
import rasterio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import Flood

SOAK_MM_H = 10.0          # rain soaking into fully green land
N_URBAN, N_GREEN = 0.035, 0.05


def main(moha='../mohanagar', rain='25', hours='6', drain='6', name=None, out='results'):
    rain, hours, drain = float(rain), float(hours), float(drain)
    name = name or f'storm_{rain:g}mmh_{hours:g}h_drain{drain:g}'
    d = np.load('data/grid20.npz')
    z, phi, green, chan, water = d['z'], d['phi'], d['green'], d['chan'].astype(bool), d['water'].astype(bool)
    T = rasterio.Affine(*d['transform'])
    chan = chan.copy(); chan[0, :] = chan[-1, :] = chan[:, 0] = chan[:, -1] = True   # water leaves at the window's edge
    f = Flood(z, phi, np.where(green > 0.5, N_GREEN, N_URBAN), green * SOAK_MM_H / 1000 / 3600, chan, drain_mm_h=drain)
    t0 = time.time()
    f.step(rain, hours * 3600)
    h_end_rain = f.h.copy()
    f.step(0.0, (hours + 12) * 3600)
    land = ~chan & ~water
    hm = np.where(land, f.hmax, np.nan)
    area = lambda x: float(np.nansum(hm > x) * 400 / 1e6)
    os.makedirs(out, exist_ok=True)
    prof = dict(driver='GTiff', width=hm.shape[1], height=hm.shape[0], count=1, dtype='float32', crs='EPSG:32645',
                transform=T, compress='deflate', nodata=np.nan)
    with rasterio.open(f'{out}/{name}_max_depth.tif', 'w', **prof) as dst:
        dst.write(hm.astype('float32'), 1)

    # every building: the deepest water in its cell, and hours above 10 cm
    inv = ~T; rows = []
    for b in json.load(open(f'{moha}/model/buildings.json')):
        x, y = np.asarray(b['xy'][0]).mean(axis=0)
        c, r = inv * (x, y); r, c = int(r), int(c)
        if 0 <= r < hm.shape[0] and 0 <= c < hm.shape[1] and b['ward'] > 0:
            rows.append((b['id'], b['ward'], f.hmax[r, c], f.wet_s[r, c] / 3600))
    with gzip.open(f'{out}/{name}_buildings.csv.gz', 'wt', newline='') as fh:
        w = csv.writer(fh); w.writerow(['id', 'ward', 'max_depth_m', 'hours_above_10cm'])
        w.writerows((i, k, f'{a:.2f}', f'{b:.1f}') for i, k, a, b in rows)
    dep = np.array([r[2] for r in rows]); wards = np.array([r[1] for r in rows]); hrs = np.array([r[3] for r in rows])
    per = {}
    for k in np.unique(wards):
        m = wards == k
        per[int(k)] = dict(buildings=int(m.sum()), share_over_30cm=round(float((dep[m] > 0.3).mean()), 3),
                           median_depth_m=round(float(np.median(dep[m])), 2), median_hours_wet=round(float(np.median(hrs[m])), 1))
    s = dict(storm=dict(rain_mm_h=rain, hours=hours, total_mm=rain * hours, drain_mm_h=drain, soak_green_mm_h=SOAK_MM_H),
             run_seconds=round(time.time() - t0, 1),
             land_km2_over=dict(cm10=area(0.10), cm30=area(0.30), cm50=area(0.50)),
             buildings=dict(total=len(rows), water_over_30cm=int((dep > 0.3).sum()), water_over_50cm=int((dep > 0.5).sum()),
                            wet_over_6h=int((hrs > 6).sum())),
             water_balance=dict(rained_m3=round(f.rained), drained_or_soaked_m3=round(float(f.lost.sum())),
                                standing_m3=round(f.volume()),
                                unaccounted=float((f.volume() + f.lost.sum() - f.rained) / f.rained)),
             wards_worst=sorted(({'ward': k, **v} for k, v in per.items() if v['buildings'] >= 200),
                                key=lambda r: -r['share_over_30cm'])[:10])
    json.dump(s, open(f'{out}/{name}.json', 'w'), indent=1)
    json.dump(per, open(f'{out}/{name}_wards.json', 'w'))
    print(json.dumps({k: v for k, v in s.items() if k != 'wards_worst'}, indent=1))
    for r in s['wards_worst']:
        print(r)


if __name__ == '__main__':
    main(*sys.argv[1:])
