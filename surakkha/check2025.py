# A check fixed before the result was seen: does the model flood the places that were reported flooded on 23
# September 2025 more than places in general?
#
# Reported (Wikipedia "September 2025 Kolkata cloudburst"; Mongabay India, 25 September 2025):
#   areas waterlogged for three days: Garia, Bansdroni, Bijoygarh, Jadavpur;  area: Netaji Nagar
#   roads closed by water: Eastern Metropolitan Bypass, Chittaranjan Avenue (Central Avenue), Rash Behari Avenue
#   places: College Street (book market drenched), Maddox Square (pandal waterlogged)
# Places named only vaguely, or whose position could not be fixed (two other pandals, a Metro stretch), are left out.
#
# Measure: the share of open land in the zone where the model's deepest water exceeded 30 cm. Each zone is ranked
# against zones of its own kind: an area (its wards, from Mohanagar's ward search) against all wards; a road against
# all named roads over 1 km long inside the 144 wards; a place (300 m around it) against 5,000 random 300 m circles on
# KMC land. A rank of 50 is what a coin would give; 100 is the most flooded of all. For the three-day areas, the
# median hours with water above 10 cm are ranked the same way among wards.
# Usage: python surakkha/check2025.py ../mohanagar [run name, default storm2025_tide2]
import json, os, sys
import numpy as np
import pyproj
os.environ.setdefault('PROJ_DATA', pyproj.datadir.get_data_dir())
import rasterio
import shapely
import shapely.ops
import shapely.geometry
from rasterio import features

AREAS = {'Garia': [99, 100, 101, 110], 'Bansdroni': [98, 112], 'Bijoygarh': [95, 96, 98],
         'Jadavpur': [93, 95, 96, 98, 99, 102], 'Netaji Nagar': [98, 108]}
THREE_DAYS = ['Garia', 'Bansdroni', 'Bijoygarh', 'Jadavpur']
ROADS = {'Eastern Metropolitan Bypass': ['Eastern Metropolitan Bypass', 'EM Bypass'],
         'Chittaranjan Avenue': ['Chittaranjan Avenue'], 'Rash Behari Avenue': ['Rash Behari Avenue', 'Rashbehari Avenue']}
POINTS = {'College Street': (88.36263, 22.57494), 'Maddox Square': (88.35465, 22.52628)}
DEEP = 0.30


def rank(x, pool):
    pool = np.asarray([p for p in pool if np.isfinite(p)])
    return round(float(100 * ((pool < x).mean() + 0.5 * (pool == x).mean())), 1)


def main(moha='../mohanagar', run='storm2025_tide2', out='results'):
    g = np.load('data/grid20.npz'); s = np.load(f'data/{run}.npz')
    T = rasterio.Affine(*g['transform']); H, W = g['z'].shape
    land = ~g['chan'].astype(bool) & ~g['water'].astype(bool)              # canals and the river are not land
    deep = (s['hmax'] > DEEP) & land; wet = s['wet_h']
    to_m = pyproj.Transformer.from_crs(4326, 32645, always_xy=True)
    share = lambda m: float(deep[m & land].sum() / max((m & land).sum(), 1))

    # wards
    wid = np.zeros((H, W), 'int16'); shapes = []
    for f in json.load(open(f'{moha}/docs/data/wards144.geojson'))['features']:
        geom = shapely.ops.transform(lambda x, y, z=None: to_m.transform(x, y), shapely.geometry.shape(f['geometry']))
        shapes.append((geom, int(f['properties']['ward'])))
    wid = features.rasterize(shapes, out_shape=(H, W), transform=T, fill=0, dtype='int16')
    wards = [k for k in np.unique(wid) if k > 0]
    ward_share = {k: share(wid == k) for k in wards}
    ward_wet = {k: float(np.median(wet[(wid == k) & land])) for k in wards}
    kmc = (wid > 0) & land

    res = {'areas': {}, 'roads': {}, 'places': {}}
    for name, ws in AREAS.items():
        m = np.isin(wid, ws)
        res['areas'][name] = {'wards': ws, 'share_over_30cm': round(share(m), 3),
                              'rank_among_wards': rank(share(m), ward_share.values())}
        if name in THREE_DAYS:
            hw = float(np.median(wet[m & land]))
            res['areas'][name].update(median_hours_wet=round(hw, 1), wet_rank_among_wards=rank(hw, ward_wet.values()))

    topo = json.load(open(f'{moha}/cache/osm/roads_topo.json'))['elements']
    node = {e['id']: (e['lon'], e['lat']) for e in topo if e['type'] == 'node'}
    by_name = {}
    for e in topo:
        n = e.get('tags', {}).get('name')
        if e['type'] == 'way' and n and 'highway' in e['tags']:
            ll = [node[i] for i in e['nodes'] if i in node]
            if len(ll) > 1:
                by_name.setdefault(n, []).append(shapely.LineString([to_m.transform(*p) for p in ll]))
    road_share = {}
    for n, ls in by_name.items():
        geom = shapely.MultiLineString(ls)
        if geom.length < 1000:
            continue
        m = features.rasterize([(geom.buffer(30), 1)], out_shape=(H, W), transform=T, fill=0, dtype='uint8').astype(bool) & (wid > 0)
        if m.sum() >= 20:
            road_share[n] = share(m)
    for name, names in ROADS.items():
        ls = [l for n in names for l in by_name.get(n, [])]
        m = features.rasterize([(shapely.MultiLineString(ls).buffer(30), 1)], out_shape=(H, W), transform=T, fill=0,
                               dtype='uint8').astype(bool) & (wid > 0)
        res['roads'][name] = {'share_over_30cm': round(share(m), 3),
                              'rank_among_roads': rank(share(m), road_share.values()), 'roads_compared': len(road_share)}

    yy, xx = np.mgrid[0:H, 0:W]
    def disk(x, y):
        c, r = ~T * (x, y)
        return (xx - c) ** 2 + (yy - r) ** 2 <= (300 / 20) ** 2
    rng = np.random.default_rng(23); ri, rj = np.nonzero(kmc); pick = rng.choice(len(ri), 5000, replace=False)
    cx = T.c + (rj[pick] + 0.5) * T.a; cy = T.f + (ri[pick] + 0.5) * T.e
    # the circle share for random centres, with a fast box sum on the deep and land grids
    from scipy.ndimage import convolve
    k = np.fromfunction(lambda a, b: ((a - 15) ** 2 + (b - 15) ** 2 <= 225).astype(float), (31, 31))
    dsum = convolve(deep.astype(float), k, mode='constant'); lsum = convolve(land.astype(float), k, mode='constant')
    circle = np.where(lsum > 0, dsum / np.maximum(lsum, 1), np.nan)
    pool = circle[ri[pick], rj[pick]]
    for name, (lo, la) in POINTS.items():
        x, y = to_m.transform(lo, la); c, r = ~T * (x, y)
        v = float(circle[int(r), int(c)])
        res['places'][name] = {'share_over_30cm': round(v, 3), 'rank_among_random_circles': rank(v, pool)}

    ranks = [v[k] for grp in res.values() for v in grp.values() for k in v if k.startswith('rank')]
    res['summary'] = {'zones': len(ranks), 'mean_rank': round(float(np.mean(ranks)), 1),
                      'zones_above_50': int(sum(r > 50 for r in ranks)), 'what_chance_gives': 50}
    json.dump(res, open(f'{out}/check_{run}.json', 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:])
