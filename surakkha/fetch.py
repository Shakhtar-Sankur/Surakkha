# Open data for Surakkha, downloaded once into data/ (no login needed for either source):
#   data/glo30.tif        Copernicus GLO-30 surface model, the 1x1 degree tile N22 E088 (AWS open data)
#   data/icesat2/*.json   NASA ICESat-2 ATL08 ground heights over the Kolkata window, every pass since late 2018,
#                         listed by NASA's CMR catalogue and cut to the window by NASA's OpenAltimetry service
#   data/osm_water.json   OpenStreetMap waterways (canals, drains, rivers) and water areas; data/osm_green.json parks,
#                         gardens, woods and grass (Overpass API, first mirror that answers)
# Usage: python surakkha/fetch.py
import json, os, re, sys, time, urllib.parse, urllib.request
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from window import W, S, E, N
UA = {'User-Agent': 'research-list-builder/1.0'}
GLO30 = ('https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N22_00_E088_00_DEM/'
         'Copernicus_DSM_COG_10_N22_00_E088_00_DEM.tif')


def get(url, path=None, tries=3):
    for k in range(tries):
        try:
            data = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()
            if path:
                open(path, 'wb').write(data)
            return data
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


OVERPASS = ['https://maps.mail.ru/osm/tools/overpass/api/interpreter', 'https://overpass-api.de/api/interpreter',
            'https://overpass.kumi.systems/api/interpreter', 'https://overpass.private.coffee/api/interpreter']
WATER_Q = ('[out:json][timeout:300][bbox:{b}];(way["waterway"~"^(river|canal|drain|ditch|stream|riverbank)$"];'
           'way["natural"="water"];rel["natural"="water"];way["landuse"~"^(reservoir|basin|aquaculture)$"];'
           'way["natural"="wetland"];);out geom;')
GREEN_Q = ('[out:json][timeout:300][bbox:{b}];(way["leisure"~"^(park|garden|pitch|golf_course|recreation_ground)$"];'
           'way["landuse"~"^(grass|forest|meadow|farmland|recreation_ground|village_green)$"];'
           'way["natural"~"^(wood|scrub|grassland)$"];);out geom;')


def overpass(query, path):
    b = f'{S - 0.01},{W - 0.01},{N + 0.01},{E + 0.01}'
    for url in OVERPASS:
        try:
            data = urllib.request.urlopen(urllib.request.Request(url, data=urllib.parse.urlencode(
                {'data': query.format(b=b)}).encode(), headers=UA), timeout=400).read()
            json.loads(data)                                     # an error page is not JSON
            open(path, 'wb').write(data)
            return url
        except Exception:
            continue
    raise RuntimeError('no Overpass mirror answered')


def main(data='data'):
    os.makedirs(f'{data}/icesat2', exist_ok=True)
    if not os.path.exists(f'{data}/glo30.tif'):
        get(GLO30, f'{data}/glo30.tif')
    q = urllib.parse.urlencode({'short_name': 'ATL08', 'bounding_box': f'{W},{S},{E},{N}',
                                'temporal': '2018-10-01T00:00:00Z,2026-12-01T00:00:00Z', 'page_size': 2000})
    entries = json.loads(get('https://cmr.earthdata.nasa.gov/search/granules.json?' + q))['feed']['entry']
    passes = sorted({re.search(r'ATL08_(\d{8})\d{6}_(\d{4})', e['title']).groups() for e in entries})
    for d, trk in passes:
        f = f'{data}/icesat2/{d}_{int(trk)}.json'
        if os.path.exists(f):
            continue
        params = [('date', f'{d[:4]}-{d[4:6]}-{d[6:]}'), ('minx', W), ('miny', S), ('maxx', E), ('maxy', N),
                  ('trackId', int(trk))] + [('beamNames', b) for b in ('gt1l', 'gt1r', 'gt2l', 'gt2r', 'gt3l', 'gt3r')]
        get('https://openaltimetry.earthdatacloud.nasa.gov/data/api/icesat2/atl08?' +
            urllib.parse.urlencode(params + [('outputFormat', 'json')]), f)
    for name, q in (('osm_water', WATER_Q), ('osm_green', GREEN_Q)):
        if not os.path.exists(f'{data}/{name}.json'):
            overpass(q, f'{data}/{name}.json')
    print(f'GLO-30 tile, {len(passes)} ICESat-2 passes and OpenStreetMap water and green areas in {data}/')


if __name__ == '__main__':
    main()
