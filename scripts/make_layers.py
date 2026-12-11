"""Turn the project GeoTIFFs into web-map image layers (Web Mercator PNG/JPEG + manifest).

Run from the data repo folder. Writes into OUT.
"""
import json, math, os, sys, zipfile
import xml.etree.ElementTree as ET
import numpy as np
import rasterio
from rasterio.windows import from_bounds
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_bounds as tf_from_bounds
from PIL import Image
from matplotlib import colormaps

SRC = sys.argv[1]
OUT = sys.argv[2]
BOUNDS = (-57.5, 3.9, -51.0, 6.2)          # same study box as the notebook
CHUNK = 0.25                               # degrees per detail image
OVERVIEW_W = 3200                          # px across the full study box
R = 6378137.0

def merc(lon, lat):
    return R * math.radians(lon), R * math.log(math.tan(math.pi / 4 + math.radians(lat) / 2))

def dst_grid(w, s, e, n, width):
    x0, y0 = merc(w, s); x1, y1 = merc(e, n)
    px = (x1 - x0) / width
    height = max(1, int(round((y1 - y0) / px)))
    return tf_from_bounds(x0, y0, x1, y1, width, height), (height, width)

def warp(src_arr, src_tf, w, s, e, n, width, resampling, nodata=None, dtype="float32"):
    tf, shape = dst_grid(w, s, e, n, width)
    dst = np.full(shape, -9999, dtype=dtype)
    reproject(src_arr, dst, src_transform=src_tf, src_crs="EPSG:4326", dst_transform=tf,
              dst_crs="EPSG:3857", resampling=resampling,
              src_nodata=(-9999 if nodata is None else nodata), dst_nodata=-9999)
    dst[(dst == -9999) | ~np.isfinite(dst)] = 0
    return dst

def hexrgb(h):
    h = h.lstrip("#"); return [int(h[i:i + 2], 16) for i in (0, 2, 4)]

GAIN, LOSS = hexrgb("#1f4fff"), hexrgb("#ff2a1a")
CLASS_COLORS = [hexrgb(c) for c in ["#ffffb2", "#c2e699", "#78c679", "#238443"]]
ylgn = colormaps["YlGn"]

def rgba_gainloss(g, l):
    """g, l = fraction of gain / loss pixels in each output pixel."""
    img = np.zeros(g.shape + (4,), np.uint8)
    gm = (g > 0) & (g >= l); lm = (l > 0) & (l > g)
    img[gm, :3] = GAIN; img[lm, :3] = LOSS
    img[gm | lm, 3] = 255
    return img

def rgba_fcc(f):
    img = np.zeros(f.shape + (4,), np.uint8)
    m = (f > 0) & (f <= 100)
    img[m] = (ylgn(np.clip(f[m], 0, 100) / 100.0) * 255).astype(np.uint8)
    img[m, 3] = 255
    return img

def rgba_class(f):
    img = np.zeros(f.shape + (4,), np.uint8)
    m = (f > 0) & (f <= 100)
    cls = np.select([f < 20, f < 50, f <= 80], [0, 1, 2], 3)
    for k, c in enumerate(CLASS_COLORS):
        sel = m & (cls == k); img[sel, :3] = c; img[sel, 3] = 255
    return img

def read_box(path):
    with rasterio.open(path) as s:
        win = from_bounds(*BOUNDS, s.transform).round_offsets().round_lengths()
        return s.read(1, window=win), s.window_transform(win)

manifest = {"bounds": BOUNDS, "layers": {}}

def save(img, rel):
    p = os.path.join(OUT, rel); os.makedirs(os.path.dirname(p), exist_ok=True)
    Image.fromarray(img).save(p, optimize=False)
    return rel

def build(name, kind, path):
    arr, tf = read_box(path)
    w, s, e, n = BOUNDS
    entry = {"overview": None, "chunks": []}
    # ---- overview (coarse, whole box)
    if kind == "gainloss":
        g = warp((arr == 1).astype("float32"), tf, w, s, e, n, OVERVIEW_W, Resampling.average)
        l = warp((arr == 2).astype("float32"), tf, w, s, e, n, OVERVIEW_W, Resampling.average)
        img = rgba_gainloss(g, l)
    else:
        f = arr.astype("float32"); f[(f <= 0) | (f > 100)] = np.nan
        avg = warp(f, tf, w, s, e, n, OVERVIEW_W, Resampling.average, nodata=np.nan)
        img = rgba_fcc(avg) if kind == "fcc" else rgba_class(avg)
    entry["overview"] = {"file": save(img, f"layers/{name}/overview.png"), "bounds": [[s, w], [n, e]]}
    # ---- detail chunks at native 30 m
    res = abs(tf.a)
    step = int(round(CHUNK / res))
    H, W = arr.shape
    valid = (arr > 0) if kind == "gainloss" else ((arr > 0) & (arr <= 100))
    for i in range(0, H, step):
        for j in range(0, W, step):
            sub = arr[i:i + step, j:j + step]
            if not valid[i:i + step, j:j + step].any():
                continue
            cw = tf.c + j * res; cn = tf.f - i * res
            ce = cw + sub.shape[1] * res; cs = cn - sub.shape[0] * res
            stf = rasterio.transform.from_origin(cw, cn, res, res)
            if kind == "gainloss":
                d = warp(sub.astype("float32"), stf, cw, cs, ce, cn, sub.shape[1], Resampling.nearest)
                img = rgba_gainloss((d == 1).astype(float), (d == 2).astype(float))
            else:
                d = warp(sub.astype("float32"), stf, cw, cs, ce, cn, sub.shape[1], Resampling.nearest)
                img = rgba_fcc(d) if kind == "fcc" else rgba_class(d)
            rel = save(img, f"layers/{name}/c_{i // step}_{j // step}.png")
            entry["chunks"].append({"file": rel, "bounds": [[round(cs, 6), round(cw, 6)], [round(cn, 6), round(ce, 6)]]})
    manifest["layers"][name] = entry
    print(name, "chunks:", len(entry["chunks"]), flush=True)

build("gainloss_2004_2023", "gainloss", f"{SRC}/suriname_fguiana_mangrove_change_2004_2023.tif")
build("gainloss_1984_2023", "gainloss", f"{SRC}/suriname_fguiana_mangrove_change_1984_2023.tif")
build("canopy_cover_2023", "fcc", f"{SRC}/suriname_fguiana_mangrove_fcc_2023.tif")
build("canopy_class_2023", "class", f"{SRC}/suriname_fguiana_mangrove_fcc_2023.tif")

# ---- hotspots: Landsat before/after + WorldCover (boxes from the notebook)
HOT = {
    "suriname_loss": ("Suriname", "loss", (-56.80, 5.85, -56.50, 6.05)),
    "fguiana_loss": ("French Guiana", "loss", (-52.83, 5.18, -52.63, 5.32)),
    "suriname_gain": ("Suriname", "gain", (-55.90, 5.85, -55.40, 6.05)),
    "fguiana_gain": ("French Guiana", "gain", (-53.47, 5.44, -52.98, 5.68)),
}
WC = {10: "#006400", 20: "#ffbb22", 30: "#ffff4c", 40: "#f096ff", 50: "#4d4d4d",
      60: "#b4b4b4", 80: "#cde6f5", 90: "#0096a0", 95: "#00cf75"}
hot = {}
for key, (country, kind, box) in HOT.items():
    h = {"country": country, "kind": kind, "box": box}
    for period in ("2003_2005", "2022_2024"):
        with rasterio.open(f"{SRC}/landsat_{key}_{period}.tif") as s:
            b = s.bounds; rgb = s.read([1, 2, 3])
            out = np.zeros((3,) + dst_grid(b.left, b.bottom, b.right, b.top, s.width)[1], np.uint8)
            tf, _ = dst_grid(b.left, b.bottom, b.right, b.top, s.width)
            for k in range(3):
                reproject(rgb[k], out[k], src_transform=s.transform, src_crs=s.crs, dst_transform=tf,
                          dst_crs="EPSG:3857", resampling=Resampling.bilinear)
            p = f"hotspots/landsat_{key}_{period}.jpg"
            os.makedirs(os.path.join(OUT, "hotspots"), exist_ok=True)
            Image.fromarray(np.transpose(out, (1, 2, 0))).save(os.path.join(OUT, p), quality=86)
            h[period] = {"file": p, "bounds": [[b.bottom, b.left], [b.top, b.right]]}
    with rasterio.open(f"{SRC}/worldcover_{key}.tif") as s:
        b = s.bounds; a = s.read(1)
        width = s.width // 2
        d = warp(a.astype("float32"), s.transform, b.left, b.bottom, b.right, b.top, width, Resampling.mode)
        img = np.zeros(d.shape + (4,), np.uint8)
        for code, col in WC.items():
            sel = d == code; img[sel, :3] = hexrgb(col); img[sel, 3] = 255
        h["worldcover"] = {"file": save(img, f"hotspots/worldcover_{key}.png"),
                           "bounds": [[b.bottom, b.left], [b.top, b.right]]}
    # roads (OpenStreetMap via overpass-turbo), coordinates rounded to ~1 m
    gj = json.load(open(f"{SRC}/roads_{key}.geojson"))
    feats = []
    def rnd(c):
        return [round(c[0], 5), round(c[1], 5)] if isinstance(c[0], (int, float)) else [rnd(x) for x in c]
    for f in gj["features"]:
        g = f.get("geometry") or {}
        if g.get("type") in ("LineString", "MultiLineString"):
            feats.append({"type": "Feature", "properties": {"highway": (f.get("properties") or {}).get("highway")},
                          "geometry": {"type": g["type"], "coordinates": rnd(g["coordinates"])}})
    json.dump({"type": "FeatureCollection", "features": feats},
              open(os.path.join(OUT, f"hotspots/roads_{key}.json"), "w"), separators=(",", ":"))
    hot[key] = h
    print("hotspot", key, flush=True)
manifest["hotspots"] = hot

# ---- flight plan: survey lines + survey boxes (ferry, avoid areas and airport left out)
kml = zipfile.ZipFile(f"{SRC}/BlueCarbon_Suriname.kmz").read("doc.kml").decode("utf-8")
root = ET.fromstring(kml)
feats = []
for pm in root.iter():
    if not pm.tag.endswith("Placemark"):
        continue
    name = next((e.text for e in pm if e.tag.endswith("name")), "")
    if not (name.endswith("Zamboni") or name.endswith("Box")):
        continue
    coords = next(e for e in pm.iter() if e.tag.endswith("coordinates")).text.split()
    pts = [[round(float(c.split(",")[0]), 5), round(float(c.split(",")[1]), 5)] for c in coords]
    geom = {"type": "LineString", "coordinates": pts} if name.endswith("Zamboni") else {"type": "Polygon", "coordinates": [pts]}
    feats.append({"type": "Feature", "properties": {"name": name, "kind": "line" if name.endswith("Zamboni") else "box"}, "geometry": geom})
os.makedirs(os.path.join(OUT, "data"), exist_ok=True)
json.dump({"type": "FeatureCollection", "features": feats}, open(os.path.join(OUT, "data/flights.json"), "w"), separators=(",", ":"))

json.dump(manifest, open(os.path.join(OUT, "layers/manifest.json"), "w"), separators=(",", ":"))
print("done")
