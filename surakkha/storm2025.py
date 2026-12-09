# The storm of 22-23 September 2025, rebuilt from what was measured, and run through the engine.
#
# Totals: KMC's own rain gauges as reported on 23 September 2025 (Garia Kamdahari 332 mm, Jodhpur Park 285, Kalighat
# 280, Topsia 275, Ballygunge 264, Thanthania 195) and IMD Alipore (251 mm), spread over the city by inverse-distance
# weighting. The gauge positions are the localities' approximate centres, not the exact gauge sites.
# Timing: IMD as reported: rain from about midnight, 98 mm between 3 and 4 am, about 180 mm between 2:30 and 5:30 am,
# mostly over by 8:30 am (Kolkata time). Every place gets the same hour-by-hour shape, scaled to its own total.
# Then 30 hours with no rain. Drains: the same assumed 6 mm/h as the design storm.
# Usage: python surakkha/storm2025.py
import json, os, sys, time
import numpy as np
import pyproj
import rasterio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import Flood
from run import N_GREEN, N_URBAN, SOAK_MM_H

GAUGES = {   # name: (lon, lat, mm)
    'Garia Kamdahari': (88.3880, 22.4680, 332), 'Jodhpur Park': (88.3650, 22.5070, 285),
    'Kalighat': (88.3440, 22.5230, 280), 'Topsia': (88.3920, 22.5410, 275), 'Ballygunge': (88.3653, 22.5313, 264),
    'Alipore (IMD)': (88.3318, 22.5368, 251), 'Thanthania': (88.3640, 22.5790, 195)}
# mm in each hour from midnight (Kolkata time), as a shape: sums to 252, scaled to each place's total
HOURLY = np.array([20, 25, 35, 98, 50, 12, 6, 4, 2], float)


def rain_field(shape, T, power=2.0):
    to_m = pyproj.Transformer.from_crs(4326, 32645, always_xy=True)
    gx, gy, gv = zip(*[(*to_m.transform(lo, la), mm) for lo, la, mm in GAUGES.values()])
    gx, gy, gv = map(np.array, (gx, gy, gv))
    H, W = shape
    X = T.c + (np.arange(W) + 0.5) * T.a; Y = T.f + (np.arange(H) + 0.5) * T.e
    X, Y = np.meshgrid(X, Y)
    d = np.sqrt((X[..., None] - gx) ** 2 + (Y[..., None] - gy) ** 2)
    w = 1.0 / np.maximum(d, 200.0) ** power
    return (w * gv).sum(-1) / w.sum(-1)


def main(out='results'):
    d = np.load('data/grid20.npz')
    z, phi, green, chan = d['z'], d['phi'], d['green'], d['chan'].astype(bool)
    T = rasterio.Affine(*d['transform'])
    chan = chan.copy(); chan[0, :] = chan[-1, :] = chan[:, 0] = chan[:, -1] = True
    total = rain_field(z.shape, T)
    f = Flood(z, phi, np.where(green > 0.5, N_GREEN, N_URBAN), green * SOAK_MM_H / 1000 / 3600, chan, drain_mm_h=6.0)
    t0 = time.time()
    for k, mm in enumerate(HOURLY):
        f.step(total * mm / HOURLY.sum(), (k + 1) * 3600.0)          # this hour's rain, mm/h, everywhere
    f.step(0.0, (len(HOURLY) + 30) * 3600.0)
    os.makedirs('data', exist_ok=True)
    np.savez_compressed('data/storm2025.npz', hmax=f.hmax.astype('float32'), wet_h=(f.wet_s / 3600).astype('float32'),
                        rain_mm=total.astype('float32'))
    s = dict(rain_mm_city=[round(float(v), 1) for v in np.percentile(total, [5, 50, 95])], run_seconds=round(time.time() - t0, 1),
             unaccounted=float((f.volume() + f.lost.sum() - f.rained) / f.rained))
    json.dump(s, open(f'{out}/storm2025_run.json', 'w'), indent=1)
    print(s)


if __name__ == '__main__':
    main()
