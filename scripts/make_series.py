"""ERA5 + mangrove-area CSVs -> compact JSON for the site's charts.
Follows the unit conversions and smoothing in InitialPlots.ipynb."""
import json, sys
import numpy as np, pandas as pd

SRC, OUT, ONI = sys.argv[1], sys.argv[2], sys.argv[3]
NINO = [2015, 2016]
r = lambda a, d=3: [None if (v is None or not np.isfinite(v)) else round(float(v), d) for v in a]

def smooth(s, w):
    return s.rolling(w, center=True, min_periods=1).mean()

def doy_key(df):
    df["md"] = df["date"].dt.strftime("%m-%d")
    return df

out = {}

# ---------- Suriname daily: 20-yr climatology vs 2015/16 ----------
d = pd.read_csv(f"{SRC}/suriname_all_vars_2004_2023.csv", parse_dates=["date"])
d["rain"] = d["total_precipitation"] * 1000
d["conv"] = d["convective_precipitation"] * 1000
d["ssrd"] = d["surface_solar_radiation_downwards"] / 1e6
d["cloud"] = d["total_cloud_cover"] * 100
d["convfrac"] = np.where(d["rain"] > 0.01, d["conv"] / d["rain"], np.nan)
t = pd.read_csv(f"{SRC}/suriname_temp_2004_2023.csv", parse_dates=["date"])
t["temp"] = t["temperature_2m"] - 273.15
d = d.merge(t[["date", "temp"]], on="date", how="left")
d = doy_key(d); d["year"] = d["date"].dt.year
VARS = ["rain", "ssrd", "cloud", "convfrac", "temp"]
clim = d.groupby("md")[VARS].mean().sort_index()
nino = d[d["year"].isin(NINO)].groupby("md")[VARS].mean().reindex(clim.index)
out["daily"] = {"md": list(clim.index),
                "clim": {v: r(smooth(clim[v], 7)) for v in VARS},
                "nino": {v: r(smooth(nino[v], 7)) for v in VARS},
                "temp_stats": {"mean": round(float(clim["temp"].mean()), 1),
                               "min": round(float(smooth(clim["temp"], 7).min()), 1),
                               "max": round(float(smooth(clim["temp"], 7).max()), 1)}}

# ---------- Morning vs afternoon + weekly bands, both countries ----------
def ampm(path):
    a = pd.read_csv(path, parse_dates=["date"])
    for p in ("am", "pm"):
        a[f"{p}_rain"] = a[f"{p}_precip"] * 1000
        a[f"{p}_convmm"] = a[f"{p}_convective"] * 1000
        a[f"{p}_ssrd"] = a[f"{p}_ssrd"] / 1e6
        a[f"{p}_cloud"] = a[f"{p}_cloud"] * 100
        a[f"{p}_convfrac"] = np.where(a[f"{p}_rain"] > 0.01, a[f"{p}_convmm"] / a[f"{p}_rain"], np.nan)
    a = doy_key(a); a["year"] = a["date"].dt.year
    a["week"] = (a["date"].dt.dayofyear - 1) // 7 + 1
    a = a[a["week"] <= 52]
    V = ["rain", "ssrd", "cloud", "convfrac"]
    cols = [f"{p}_{v}" for p in ("am", "pm") for v in V]
    c = a.groupby("md")[cols].mean().sort_index()
    res = {"md": list(c.index), "clim": {k: r(smooth(c[k], 7)) for k in cols}}
    wk = a.groupby(["year", "week"])[cols].mean().reset_index()
    others = wk[~wk["year"].isin(NINO)]
    g = others.groupby("week")
    band = {}
    for k in cols:
        band[k] = {"lo": r(smooth(g[k].quantile(0.10), 3)), "hi": r(smooth(g[k].quantile(0.90), 3)),
                   "med": r(smooth(g[k].median(), 3))}
        for y in NINO:
            band[k][str(y)] = r(smooth(wk[wk["year"] == y].set_index("week")[k].reindex(range(1, 53)), 3))
    res["weeks"] = list(range(1, 53)); res["band"] = band
    return res

out["ampm"] = {"Suriname": ampm(f"{SRC}/suriname_ampm_2004_2023.csv"),
               "French Guiana": ampm(f"{SRC}/frenchguiana_ampm_2004_2023.csv")}

# ---------- Mangrove area by year + ENSO (NOAA ONI, as in the notebook) ----------
area = pd.read_csv(f"{SRC}/mangrove_area_clipped_by_year.csv", usecols=["year", "country", "area_km2"])
area["year"] = area["year"].astype(int)
ar = {}
for cty in ["Suriname", "French Guiana"]:
    x = area[area["country"] == cty].sort_values("year")
    ar[cty] = {"year": x["year"].tolist(), "area": r(x["area_km2"], 2), "change": r(x["area_km2"].diff(), 2)}
oni = pd.read_csv(ONI, sep=r"\s+")
cm = {"DJF": 1, "JFM": 2, "FMA": 3, "MAM": 4, "AMJ": 5, "MJJ": 6, "JJA": 7, "JAS": 8, "ASO": 9, "SON": 10, "OND": 11, "NDJ": 12}
oni["x"] = oni["YR"] + (oni["SEAS"].map(cm) - 0.5) / 12
def episodes(hit):
    rid = (hit != hit.shift()).cumsum()
    return hit & (hit.groupby(rid).transform("size") >= 5)
oni["nino"] = episodes(oni["ANOM"] >= 0.5); oni["nina"] = episodes(oni["ANOM"] <= -0.5)
oni = oni[(oni["x"] >= 1984) & (oni["x"] < 2024)].reset_index(drop=True)
def spans(flag):
    rid = (flag != flag.shift()).cumsum()
    return [[round(g["x"].min() - 1 / 24, 3), round(g["x"].max() + 1 / 24, 3)] for _, g in oni[flag].groupby(rid[flag])]
out["area"] = {"countries": ar, "nino": spans(oni["nino"]), "nina": spans(oni["nina"]),
               "oni": {"x": r(oni["x"], 3), "anom": r(oni["ANOM"], 2)}}

json.dump(out, open(f"{OUT}/data/series.json", "w"), separators=(",", ":"))
print("daily temp", out["daily"]["temp_stats"])
for c in ar:
    print(c, ar[c]["year"][0], ar[c]["area"][0], ar[c]["year"][-1], ar[c]["area"][-1])
print("nino spans", len(out["area"]["nino"]), "nina", len(out["area"]["nina"]))
