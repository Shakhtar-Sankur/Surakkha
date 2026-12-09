# Standing water seen by Sentinel-1 radar on real flood days, for checking the model.
#
# Calm water reflects radar away from the satellite, so a flooded field, park or road turns dark. Each flood-day image
# (HyP3 RTC, gamma0, 20 m) is compared with dry days on the same orbit: a cell counts as newly wet if it is dark on the
# flood day (VV below -15 dB) and at least 3 dB darker than the dry days, and was not already dark (permanent water)
# on them. In streets between tall buildings radar sees walls, not water (double bounce), so only open cells are
# judged: at least 80% open, not canal, river or mapped pond.
# Usage: python surakkha/sar.py rtc_folder        (HyP3 RTC zips; crops them to data/sar_<date>.npz)
#        python surakkha/sar.py check             (compares with the model; writes results/sar_check.json)
import glob, json, os, re, sys
import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling

DARK_DB, DROP_DB, OPEN = -15.0, -3.0, 0.8


def crop(zp, grid):
    name = os.path.basename(zp)[:-4]
    T = rasterio.Affine(*grid['transform']); H, W = grid['z'].shape
    out = {}
    for pol in ('VV', 'VH'):
        with rasterio.open(f'/vsizip/{zp}/{name}/{name}_{pol}.tif') as s:
            a = np.full((H, W), np.nan, 'float32')
            reproject(rasterio.band(s, 1), a, dst_transform=T, dst_crs='EPSG:32645', resampling=Resampling.average,
                      src_nodata=0, dst_nodata=np.nan)
        out[pol] = 10 * np.log10(np.where(a > 0, a, np.nan))
    return re.search(r'_(\d{8})T', name).group(1), out


def main(folder, data='data'):
    g = np.load(f'{data}/grid20.npz')
    for zp in sorted(glob.glob(f'{folder}/*.zip')):
        day, img = crop(zp, g)
        np.savez_compressed(f'{data}/sar_{day}.npz', vv=img['VV'], vh=img['VH'])
        print(day, f'VV median {np.nanmedian(img["VV"]):.1f} dB')


def wet_map(event, dry, data='data'):
    """Newly wet open cells on `event` (yyyymmdd) against the list `dry`; returns (wet, judged) boolean grids."""
    g = np.load(f'{data}/grid20.npz')
    ev = np.load(f'{data}/sar_{event}.npz')['vv']
    dr = np.nanmean([np.load(f'{data}/sar_{d}.npz')['vv'] for d in dry], axis=0)
    judged = (g['phi'] >= OPEN) & ~g['chan'].astype(bool) & ~g['water'].astype(bool) & np.isfinite(ev) & np.isfinite(dr) \
        & (dr > DARK_DB)                                       # already dark on dry days: permanent water, left out
    wet = judged & (ev < DARK_DB) & (ev - dr < DROP_DB)
    return wet, judged


EVENTS = {'20190817': ['20190805', '20190724'], '20221024': ['20220930'], '20241025': ['20241013', '20241001']}
DRY_PAIRS = {'20190805': ['20190724'], '20241013': ['20241001']}


def check(depth_tif='results/storm_25mmh_6h_drain6_max_depth.tif', out='results/sar_check.json'):
    """Is radar-seen new water more common where the model floods (>30 cm) than elsewhere? Dry-day pairs show chance."""
    with rasterio.open(depth_tif) as s:
        h = s.read(1)
    res = {}
    for kind, evs in (('flood_day', EVENTS), ('dry_vs_dry', DRY_PAIRS)):
        for ev, dry in evs.items():
            wet, judged = wet_map(ev, dry)
            m = judged & np.isfinite(h); inside, outside = wet[m & (h > 0.3)].mean(), wet[m & ~(h > 0.3)].mean()
            res[f'{kind} {ev}'] = {'newly_wet_share_of_open_land': round(float(wet.sum() / judged.sum()), 4),
                                   'where_model_floods': round(float(inside), 4), 'elsewhere': round(float(outside), 4),
                                   'ratio': round(float(inside / outside), 2)}
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    check() if sys.argv[1:] == ['check'] else main(*sys.argv[1:])
