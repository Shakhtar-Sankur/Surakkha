# The ground under Kolkata, without its buildings, checked against NASA's ICESat-2 laser.
#
# Copernicus GLO-30 is a surface model: over a city it measures rooftops and trees, not the ground. Kolkata's ground
# varies by only a few metres, so that error decides where water collects. This script:
#   1. reads GLO-30 (EGM2008 heights) over the Kolkata window;
#   2. rasterises every building outline (Mohanagar's, and Google's and Microsoft's beyond it) onto it and keeps
#      only open pixels (little building cover nearby), taking each pixel's local minimum so walls and trees count
#      less; the gaps under buildings are filled by interpolation;
#   3. corrects what is left with ICESat-2 ATL08 ground heights from half of the satellite passes, and tests the
#      result on the other half, which the correction never sees;
#   4. writes the ground on a 10 m UTM grid over the model area (window.py), ready for the flood model.
# Usage: python surakkha/ground.py      (needs data/glo30.tif, data/icesat2/*.json from fetch.py, data/outlines.npy)
import glob, json, os, sys
import numpy as np
import pyproj
os.environ.setdefault('PROJ_DATA', pyproj.datadir.get_data_dir())
os.environ.setdefault('PROJ_NETWORK', 'ON')                      # the EGM2008 geoid grid is fetched once if missing
import rasterio
import shapely
from rasterio import features
from rasterio.warp import reproject, Resampling
from rasterio.windows import from_bounds
from scipy import interpolate, ndimage
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from window import W, S, E, N, UTM, LEFT, TOP, RIGHT, BOTTOM
GRID = (LEFT, TOP, RIGHT, BOTTOM)
PAD = 0.01                                                      # read the DEM a little beyond the window
CELL = 10.0
OPEN_COVER = 0.10                                               # "open": under 10% building cover around the pixel


def robust(x):
    x = x[np.isfinite(x)]
    m = np.median(x)
    return dict(bias=round(float(m), 2), nmad=round(float(1.4826 * np.median(np.abs(x - m))), 2),
                rmse=round(float(np.sqrt(np.mean(x ** 2))), 2), n=int(len(x)))


def icesat2(folder):
    """ATL08 ground heights (EGM2008) and the pass each comes from."""
    g = pyproj.Transformer.from_crs('EPSG:4979', 'EPSG:4326+3855', always_xy=True)
    rows = []
    for f in sorted(glob.glob(f'{folder}/*.json')):
        try:
            s = json.load(open(f))
        except Exception:
            continue
        p = os.path.basename(f)[:-5]
        for b in s['series']:
            for la, lo, h, c in b['lat_lon_elev_canopy']:
                if W <= lo <= E and S <= la <= N and abs(h) < 1e3:
                    rows.append((lo, la, h, 0.0 if c > 1e30 else c, p))
    lo, la, h, can, pas = map(np.array, zip(*rows))
    _, _, H = g.transform(lo, la, h)
    return lo, la, H, can, pas


def building_cover(data, shape, transform):
    """Share of each DEM pixel covered by building outlines (data/outlines.npy, 3x supersampled)."""
    tl = pyproj.Transformer.from_crs(UTM, 4326, always_xy=True)
    geoms = []
    for r in np.load(f'{data}/outlines.npy', allow_pickle=True):     # surakkha/outlines.py
        lo, la = tl.transform(r[:, 0], r[:, 1])
        if lo.min() > E + PAD or lo.max() < W - PAD or la.min() > N + PAD or la.max() < S - PAD or len(r) < 4:
            continue
        geoms.append((shapely.Polygon(np.c_[lo, la]), 1))
    c = features.rasterize(geoms, out_shape=(shape[0] * 3, shape[1] * 3), transform=transform * rasterio.Affine.scale(1 / 3),
                           fill=0, dtype='uint8')
    return c.reshape(shape[0], 3, shape[1], 3).mean(axis=(1, 3))


def bare_earth(Z, cover):
    open_ = ndimage.uniform_filter(cover, 3) < OPEN_COVER
    low = ndimage.minimum_filter(Z, 3)
    yy, xx = np.nonzero(open_)
    grid = np.mgrid[0:Z.shape[0], 0:Z.shape[1]].reshape(2, -1).T
    fill = interpolate.griddata((yy, xx), low[open_], grid, method='linear').reshape(Z.shape)
    fill = np.where(np.isnan(fill), Z, fill)
    return ndimage.gaussian_filter(fill, 1)


def correction(x, y, resid, qx, qy, k=12, power=2.0):
    """Inverse-distance mean of the k nearest calibration residuals (metres in UTM)."""
    t = cKDTree(np.c_[x, y]); d, i = t.query(np.c_[qx, qy], k=k)
    w = 1.0 / np.maximum(d, 30.0) ** power
    return (w * resid[i]).sum(1) / w.sum(1)


def main(data='data', out='results'):
    with rasterio.open(f'{data}/glo30.tif') as src:
        win = from_bounds(W - PAD, S - PAD, E + PAD, N + PAD, src.transform)
        Z = src.read(1, window=win).astype(float); T = src.window_transform(win)
    cover = building_cover(data, Z.shape, T)
    dtm = bare_earth(Z, cover)

    lo, la, H, can, pas = icesat2(f'{data}/icesat2')
    inv = ~T; cols, rows = inv * (lo, la)
    r = np.clip(rows.astype(int), 0, Z.shape[0] - 1); c = np.clip(cols.astype(int), 0, Z.shape[1] - 1)
    bc = cover[r, c]
    # ATL08's terrain height is the ground even under canopy; in the city its canopy flag often marks rooftops, so
    # every point is used, and the open-ground check uses only canopy-free points
    ground = np.isfinite(H)
    rng = np.random.default_rng(7); passes = np.unique(pas); rng.shuffle(passes)
    calib = np.isin(pas, passes[: len(passes) // 2]) & ground
    test = ~np.isin(pas, passes[: len(passes) // 2]) & ground

    to_m = pyproj.Transformer.from_crs(4326, UTM, always_xy=True)
    px, py = to_m.transform(lo, la)
    resid = dtm[r, c] - H
    # the 10 m grid, and the correction from the calibration passes, judged on the test passes
    xs = np.arange(GRID[0] + CELL / 2, GRID[2], CELL); ys = np.arange(GRID[1] - CELL / 2, GRID[3], -CELL)
    gt = rasterio.Affine(CELL, 0, GRID[0], 0, -CELL, GRID[1])
    g10 = np.empty((len(ys), len(xs)))
    reproject(dtm, g10, src_transform=T, src_crs='EPSG:4326', dst_transform=gt, dst_crs=f'EPSG:{UTM}',
              resampling=Resampling.bilinear)
    keep = calib & (np.abs(resid - np.median(resid[calib])) < 5)  # drop the few gross outliers from calibration
    corr_test = correction(px[keep], py[keep], resid[keep], px[test], py[test])
    X, Y = np.meshgrid(xs, ys)
    corr = correction(px[keep], py[keep], resid[keep], X.ravel(), Y.ravel()).reshape(g10.shape)
    g10c = g10 - corr

    built, opn = bc >= 0.3, (bc < 0.1) & (can == 0)
    report = {
        'icesat2': {'passes': int(len(passes)), 'points': int(ground.sum()),
                    'calibration_passes': int(len(passes) // 2), 'test_points': int(test.sum())},
        'glo30_as_is': {'open': robust((Z[r, c] - H)[test & opn]), 'built_up': robust((Z[r, c] - H)[test & built])},
        'bare_earth': {'open': robust(resid[test & opn]), 'built_up': robust(resid[test & built])},
        'bare_earth_corrected': {'open': robust((resid[test] - corr_test)[opn[test]]),
                                 'built_up': robust((resid[test] - corr_test)[built[test]])},
        'ground_m_p5_p50_p95': [round(float(v), 2) for v in np.percentile(g10c, [5, 50, 95])],
        'note': 'Heights above EGM2008 (mean sea level), metres. Statistics are on test passes only. NMAD is a robust spread.',
    }
    os.makedirs(out, exist_ok=True)
    with rasterio.open(f'{out}/ground_10m.tif', 'w', driver='GTiff', width=len(xs), height=len(ys), count=1,
                       dtype='float32', crs=f'EPSG:{UTM}', transform=gt, compress='deflate') as dst:
        dst.write(g10c.astype('float32'), 1)
    json.dump(report, open(f'{out}/ground_check.json', 'w'), indent=1)
    print(json.dumps(report, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:])
