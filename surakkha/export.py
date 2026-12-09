# A run's flood map as a small file other tools can read: results/{run}_flood.tif, two bands on the model's
# 20 m grid (UTM 45N): 1 = deepest water during the run in cm, 2 = hours with more than 10 cm of water, in tenths.
# Cells of the river, canals and standing water are -1 in both bands (their depth is not flooding).
# The Mohanagar viewer's Flood module reads this file under every building's outline (its tools/flood.py).
# Usage: python surakkha/export.py [run name]       (default storm2025_v3; needs data/{run}.npz and data/grid20.npz)
import json, sys
import numpy as np
import rasterio


def main(run='storm2025_v3', data='data', out='results'):
    r = np.load(f'{data}/{run}.npz'); g = np.load(f'{data}/grid20.npz')
    wet = g['water'].astype(bool) | g['river'].astype(bool) | g['canal'].astype(bool)
    depth = np.where(wet, -1, np.clip(np.round(r['hmax'] * 100), 0, 32767)).astype('int16')
    hours = np.where(wet, -1, np.clip(np.round(r['wet_h'] * 10), 0, 32767)).astype('int16')
    prof = dict(driver='GTiff', width=depth.shape[1], height=depth.shape[0], count=2, dtype='int16',
                crs=f"EPSG:{int(g['epsg'])}", transform=rasterio.Affine(*g['transform'][:6]), nodata=-1,
                compress='deflate', predictor=2, tiled=True)
    path = f'{out}/{run}_flood.tif'
    with rasterio.open(path, 'w', **prof) as dst:
        dst.write(depth, 1); dst.write(hours, 2)
        dst.set_band_description(1, 'deepest water (cm)'); dst.set_band_description(2, 'hours above 10 cm (tenths)')
    land = depth >= 0
    print(json.dumps(dict(file=path, cells=int(land.sum()), over_30cm_km2=round(float((depth >= 30).sum()) * 400 / 1e6, 1))))


if __name__ == '__main__':
    main(*sys.argv[1:2])
