# Watershed CN Analyzer — FastAPI Backend

Clips the Copernicus CORINE Land Cover 2018 raster to a watershed polygon
and returns SCS Curve Number parameters (CN, Manning's n, S, Ia).

---

## Setup

```bash
# 1. Create and activate a virtual environment
conda create -n watershed_api python=3.11
conda activate watershed_api

# 2. Install dependencies
pip install -r requirements.txt

# 3. Place your data files in the project folder
#    (or set environment variables pointing to them)
cp /path/to/U2018_CLC2018_V2020_20u1.tif .
cp /path/to/watersheds_europe.gpkg .          # optional — for /watershed/{id}

# 4. Start the server
uvicorn main:app --reload --port 8000
```

Interactive docs: http://localhost:8000/docs

---

## Environment variables

| Variable              | Default                            | Description                          |
|-----------------------|------------------------------------|--------------------------------------|
| `CORINE_RASTER_PATH`  | `U2018_CLC2018_V2020_20u1.tif`     | Path to CORINE 2018 GeoTIFF          |
| `WATERSHEDS_GPKG_PATH`| `watersheds_europe.gpkg`           | GeoPackage with pre-loaded basins    |

---

## Endpoints

### `GET /watershed/{watershed_id}`
Analyse a pre-loaded basin by its ID.

```
GET /watershed/sliv_01?id_field=basin_id
```

### `POST /watershed/upload`
Upload a zipped shapefile.

```bash
curl -X POST http://localhost:8000/watershed/upload \
  -F "file=@Sliv.zip"
```

### `POST /watershed/geojson`
Send a GeoJSON Feature directly (ideal for Leaflet click events).

```bash
curl -X POST http://localhost:8000/watershed/geojson \
  -H "Content-Type: application/json" \
  -d @my_watershed.geojson
```

### `GET /lookup/{clc_code}`
Look up CN parameters for a known CLC code.

```
GET /lookup/311
```

---

## Response format

```json
{
  "watershed_id": "sliv_01",
  "corine_index": 23,
  "corine_code": 311,
  "land_cover": "Broad-leaved forest",
  "CN": 55.0,
  "mannings_n": 0.12,
  "S": 8.1818,
  "Ia": 0.4091,
  "pixel_count": 1842,
  "all_codes": {
    "311": 1203,
    "324": 421,
    "321": 218
  }
}
```

---

## Connecting to the frontend (Leaflet)

On a watershed polygon click, POST the feature geometry:

```javascript
map.on('click', async (e) => {
  const feature = clickedLayer.toGeoJSON();  // Leaflet GeoJSON feature
  const res = await fetch('http://localhost:8000/watershed/geojson', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(feature),
  });
  const data = await res.json();
  // data.CN, data.S, data.Ia, etc.
});
```