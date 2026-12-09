# The grids the flood engine runs on, 20 m cells over the Kolkata window (UTM 45N):
#   z      ground height (m above mean sea level), the mean of results/ground_10m.tif
#   phi    open share of each cell (1 - building cover from Mohanagar's outlines): water is stored only there
#   green  share of each cell in parks, gardens, woods and scrub (OpenStreetMap): rain soaks in there
#   chan   cells on a mapped canal, river or drain, or inside the Hooghly (OpenStreetMap): water leaves the city there
#   water  cells inside mapped ponds and lakes
# Usage: python surakkha/prep.py ../mohanagar
import json, os, sys
import numpy as np
import pyproj
os.environ.setdefault('PROJ_DATA', pyproj.datadir.get_data_dir())
import rasterio
import shapely
from rasterio import features

UTM = 32645
LEFT, TOP, RIGHT, BOTTOM = 628400.0, 2505520.0, 649240.0, 2483160.0
CELL, FINE = 20.0, 4.0                                          # buildings are drawn at 4 m, then averaged to 20 m


def osm_shapes(path, to_m, want):
    out = []
    for e in json.load(open(path)).get('elements', []):
        t = e.get('tags', {})
        if not want(t) or 'geometry' not in e:
            continue
        xy = [to_m.transform(p['lon'], p['lat']) for p in e['geometry'] if p]
        if len(xy) < 2:
            continue
        closed = len(xy) > 3 and xy[0] == xy[-1]
        out.append((shapely.Polygon(xy) if closed else shapely.LineString(xy), t))
    return out


def main(moha='../mohanagar', res='results', out='data'):
    to_m = pyproj.Transformer.from_crs(4326, UTM, always_xy=True)
    W, H = int((RIGHT - LEFT) / CELL), int((TOP - BOTTOM) / CELL)
    T = rasterio.Affine(CELL, 0, LEFT, 0, -CELL, TOP)
    with rasterio.open(f'{res}/ground_10m.tif') as s:
        z10 = s.read(1).astype(float)
    z = z10[: H * 2, : W * 2].reshape(H, 2, W, 2).mean(axis=(1, 3))

    k = int(CELL / FINE); TF = rasterio.Affine(FINE, 0, LEFT, 0, -FINE, TOP)
    blds = [shapely.Polygon(b['xy'][0]) for b in json.load(open(f'{moha}/model/buildings.json'))]
    fine = features.rasterize(((g, 1) for g in blds if g.is_valid or True), out_shape=(H * k, W * k), transform=TF,
                              fill=0, dtype='uint8')
    phi = 1.0 - fine.reshape(H, k, W, k).mean(axis=(1, 3))

    osm = f'{moha}/cache/osm'
    green = [g for g, t in osm_shapes(f'{osm}/green.json', to_m, lambda t: True) if g.geom_type == 'Polygon' and g.is_valid]
    gf = features.rasterize(((g, 1) for g in green), out_shape=(H * k, W * k), transform=TF, fill=0, dtype='uint8')
    gfrac = gf.reshape(H, k, W, k).mean(axis=(1, 3))

    ws = osm_shapes(f'{osm}/water.json', to_m, lambda t: True)
    ponds = [g for g, t in ws if g.geom_type == 'Polygon' and g.is_valid and 'waterway' not in t and t.get('water') not in ('river', 'canal')]
    rivers = [g for g, t in ws if g.geom_type == 'Polygon' and g.is_valid and t.get('water') in ('river', 'canal')]
    # canals, rivers and drains are kept with the road network (ways that list their nodes)
    topo = json.load(open(f'{osm}/roads_topo.json'))['elements']
    node = {e['id']: (e['lon'], e['lat']) for e in topo if e['type'] == 'node'}
    lines = []
    for e in topo:
        if e['type'] == 'way' and e.get('tags', {}).get('waterway') in ('canal', 'river', 'drain', 'ditch', 'stream'):
            ll = [node[n] for n in e['nodes'] if n in node]
            if len(ll) > 1:
                lines.append(shapely.LineString([to_m.transform(*p) for p in ll]))
    chan = features.rasterize([(g.buffer(6), 1) for g in lines] + [(g, 1) for g in rivers], out_shape=(H, W), transform=T,
                              fill=0, dtype='uint8')
    water = features.rasterize(((g, 1) for g in ponds), out_shape=(H, W), transform=T, fill=0, dtype='uint8')

    os.makedirs(out, exist_ok=True)
    np.savez_compressed(f'{out}/grid20.npz', z=z.astype('float32'), phi=phi.astype('float32'), green=gfrac.astype('float32'),
                        chan=chan, water=water, transform=np.array(list(T)[:6]), epsg=UTM)
    print(f'grid {H} x {W} cells of {CELL:.0f} m; building cover mean {1 - phi.mean():.2f}; '
          f'green {gfrac.mean():.3f}; canal/drain cells {int(chan.sum()):,}; water cells {int(water.sum()):,}; '
          f'ground {np.percentile(z, 5):.2f}-{np.percentile(z, 95):.2f} m')


if __name__ == '__main__':
    main(*sys.argv[1:])
