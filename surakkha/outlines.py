# Building outlines for the whole model area (UTM metres), saved once to data/outlines.npy:
#   inside Mohanagar's box: Mohanagar's own outlines (OpenStreetMap, then machine-traced where the open map has none);
#   outside it (the strip south and east): machine-traced outlines from Google Open Buildings v3 (confidence of at
#   least 0.75) and Microsoft Building Footprints, from the copies Mohanagar keeps in cache/ext.
# Outlines are used only to find bare ground and each cell's open share, so overlaps between the two sets do no harm.
# Usage: python surakkha/outlines.py ../mohanagar
import csv, gzip, json, os, sys
import numpy as np
import pyproj
import shapely
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from window import W, S, E, N, UTM, MOHANAGAR_BOX

GOOGLE_MIN = 0.75


def main(moha='../mohanagar', out='data'):
    to_m = pyproj.Transformer.from_crs(4326, UTM, always_xy=True)
    bw, bs, be, bn = MOHANAGAR_BOX
    inside = lambda lo, la: bw <= lo <= be and bs <= la <= bn
    want = lambda lo, la: W - 0.01 <= lo <= E + 0.01 and S - 0.01 <= la <= N + 0.01
    polys = [np.asarray(b['xy'][0]) for b in json.load(open(f'{moha}/model/buildings.json'))]
    n_m = len(polys); n_g = n_ms = 0
    for r in csv.reader(gzip.open(f'{moha}/cache/ext/google.csv.gz', 'rt')):
        try:
            la, lo, conf = float(r[0]), float(r[1]), float(r[3])
        except ValueError:
            continue
        if conf < GOOGLE_MIN or inside(lo, la) or not want(lo, la):
            continue
        g = shapely.from_wkt(r[4])
        for p in getattr(g, 'geoms', [g]):
            x, y = to_m.transform(*np.asarray(p.exterior.coords).T); polys.append(np.c_[x, y]); n_g += 1
    for line in gzip.open(f'{moha}/cache/ext/ms.geojsonl.gz', 'rt'):
        c = json.loads(line)['geometry']['coordinates'][0]
        lo, la = np.mean(c, axis=0)
        if inside(lo, la) or not want(lo, la):
            continue
        x, y = to_m.transform(*np.asarray(c).T); polys.append(np.c_[x, y]); n_ms += 1
    os.makedirs(out, exist_ok=True)
    np.save(f'{out}/outlines.npy', np.array(polys, dtype=object), allow_pickle=True)
    print(f'{len(polys):,} outlines: Mohanagar {n_m:,}, Google {n_g:,}, Microsoft {n_ms:,} (outside Mohanagar box)')


if __name__ == '__main__':
    main(*sys.argv[1:])
