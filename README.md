# Guiana coast mangrove explorer

An interactive website about mangrove change along the coasts of Suriname and French Guiana. It covers gain, loss and canopy cover from Zhang et al. (2026), Landsat before/after comparisons at four hotspots, the planned survey flights, mangrove area through ENSO years, and ERA5 weather for flight planning.

It is a static site: `index.html` plus image and JSON files, served by GitHub Pages. No server or build step is needed to view it.

## Folders

| Folder | What's in it |
|---|---|
| `index.html` | The page: map (Leaflet), charts (Plotly), text |
| `layers/` | Mangrove map layers as Web Mercator PNGs: a coarse overview per layer, plus 0.25° detail images at the native 30 m. `manifest.json` lists them with their bounds |
| `hotspots/` | Landsat before/after composites, ESA WorldCover and OpenStreetMap roads for the four hotspot boxes |
| `data/` | Chart data (`series.json`), survey flights, country outlines |
| `assets/` | Seasonal Sentinel-2 snapshots |
| `scripts/` | The scripts that make `layers/`, `hotspots/` and `data/` from the analysis files |

## Rebuilding the data

The inputs are the GeoTIFFs, CSVs and KMZ in [Suriname-Mangrove-Project](https://github.com/L1laBan3/Suriname-Mangrove-Project).

```bash
pip install rasterio numpy pandas pillow matplotlib
python scripts/make_layers.py /path/to/Suriname-Mangrove-Project .
curl -o oni.ascii.txt https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt
python scripts/make_series.py /path/to/Suriname-Mangrove-Project . oni.ascii.txt
# country outlines (Natural Earth via world-atlas)
npm i world-atlas@2 topojson-client@3 && node scripts/borders.js && mv countries.json data/
```

## Sources

Zhang et al. (2026) annual mangrove maps (CGMD-Extent30, CGMD-AFCC30); ERA5 (ECMWF/C3S); NOAA CPC Oceanic Niño Index; Landsat composites; ESA WorldCover 2021; OpenStreetMap; ICOS GF-Guy (Guyaflux); Sentinel-2 via Copernicus Browser; Esri World Imagery; Natural Earth.
