# The grids the flood engine runs on, 20 m cells over the model area (window.py, UTM 45N):
#   z      ground height (m above mean sea level), the mean of results/ground_10m.tif
#   phi    open share of each cell (1 - building cover from data/outlines.npy): water is stored only there
#   green  share of each cell in parks, gardens, woods, grass and fields (OpenStreetMap): rain soaks in there
#   canal  cells on a mapped canal, drain, ditch or stream
#   river  cells of the Hooghly (its water areas and 60 m around its centre line): the city's outlet
#   chan   canal or river (the first version of the engine let both take all water)
#   water  cells inside mapped ponds, lakes, wetlands and fisheries
# Usage: python surakkha/prep.py          (needs results/ground_10m.tif, data/outlines.npy, data/osm_*.json)
import json, os, sys
import numpy as np
import pyproj
os.environ.setdefault('PROJ_DATA', pyproj.datadir.get_data_dir())
import rasterio
import shapely
from rasterio import features
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from window import UTM, LEFT, TOP, RIGHT, BOTTOM

CELL, FINE = 20.0, 4.0                                          # buildings are drawn at 4 m, then averaged to 20 m


def osm(path, to_m):
    """(shape, tags) for every way with geometry, and for the outer rings of multipolygon relations."""
    out = []
    for e in json.load(open(path)).get('elements', []):
        t = e.get('tags', {})
        rings = [e['geometry']] if e['type'] == 'way' and 'geometry' in e else \
            [m['geometry'] for m in e.get('members', []) if m.get('role') == 'outer' and 'geometry' in m]
        for g in rings:
            xy = [to_m.transform(p['lon'], p['lat']) for p in g if p]
            if len(xy) < 2:
                continue
            closed = len(xy) > 3 and xy[0] == xy[-1]
            shp = shapely.Polygon(xy) if closed and 'waterway' not in t else shapely.LineString(xy)
            if shp.is_valid:
                out.append((shp, t))
    return out


def main(data='data', res='results'):
    to_m = pyproj.Transformer.from_crs(4326, UTM, always_xy=True)
    W, H = int((RIGHT - LEFT) / CELL), int((TOP - BOTTOM) / CELL)
    T = rasterio.Affine(CELL, 0, LEFT, 0, -CELL, TOP)
    with rasterio.open(f'{res}/ground_10m.tif') as s:
        z10 = s.read(1).astype(float)
    z = z10[: H * 2, : W * 2].reshape(H, 2, W, 2).mean(axis=(1, 3))

    k = int(CELL / FINE); TF = rasterio.Affine(FINE, 0, LEFT, 0, -FINE, TOP)
    polys = (shapely.Polygon(r) for r in np.load(f'{data}/outlines.npy', allow_pickle=True) if len(r) >= 4)
    fine = features.rasterize(((g, 1) for g in polys), out_shape=(H * k, W * k), transform=TF, fill=0, dtype='uint8')
    phi = 1.0 - fine.reshape(H, k, W, k).mean(axis=(1, 3))

    green = [g for g, t in osm(f'{data}/osm_green.json', to_m) if g.geom_type == 'Polygon']
    gf = features.rasterize(((g, 1) for g in green), out_shape=(H * k, W * k), transform=TF, fill=0, dtype='uint8')
    gfrac = gf.reshape(H, k, W, k).mean(axis=(1, 3))

    ws = osm(f'{data}/osm_water.json', to_m)
    is_river = lambda t: t.get('water') == 'river' or t.get('waterway') in ('river', 'riverbank')
    lines = [(g, t) for g, t in ws if g.geom_type == 'LineString' and 'waterway' in t]
    areas = [(g, t) for g, t in ws if g.geom_type == 'Polygon']
    river = features.rasterize([(g, 1) for g, t in areas if is_river(t)] +
                               [(g.buffer(60), 1) for g, t in lines if t.get('waterway') == 'river'],
                               out_shape=(H, W), transform=T, fill=0, dtype='uint8')
    canal = features.rasterize([(g.buffer(6), 1) for g, t in lines if t.get('waterway') in ('canal', 'drain', 'ditch', 'stream')],
                               out_shape=(H, W), transform=T, fill=0, dtype='uint8')
    canal[river.astype(bool)] = 0
    water = features.rasterize([(g, 1) for g, t in areas if not is_river(t) and t.get('water') != 'canal'],
                               out_shape=(H, W), transform=T, fill=0, dtype='uint8')
    water[(river | canal).astype(bool)] = 0
    chan = (canal | river).astype('uint8')

    os.makedirs(data, exist_ok=True)
    np.savez_compressed(f'{data}/grid20.npz', z=z.astype('float32'), phi=phi.astype('float32'), green=gfrac.astype('float32'),
                        chan=chan, canal=canal, river=river, water=water, transform=np.array(list(T)[:6]), epsg=UTM)
    print(f'grid {H} x {W} cells of {CELL:.0f} m; building cover mean {1 - phi.mean():.2f}; green {gfrac.mean():.3f}; '
          f'canal/drain cells {int(canal.sum()):,}; Hooghly cells {int(river.sum()):,}; water cells {int(water.sum()):,}; '
          f'ground {np.percentile(z, 5):.2f}-{np.percentile(z, 95):.2f} m')


if __name__ == '__main__':
    main(*sys.argv[1:])
