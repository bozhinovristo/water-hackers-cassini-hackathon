"""
Watershed CN Analysis API
-------------------------
FastAPI backend that accepts a watershed ID or uploaded shapefile,
clips CORINE Land Cover 2018, computes dominant land cover code,
maps it to CN + Manning's n, and returns SCS parameters.

Run:
    uvicorn main:app --reload --port 8000

Docs:
    http://localhost:8000/docs
"""

from fastapi import FastAPI, HTTPException, UploadFile, File, Query
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field
from typing import Optional
import tempfile
import os
import json
import zipfile
import shutil

import numpy as np
import geopandas as gpd
import rasterio
import rasterio.mask
from rasterstats import zonal_stats

# ---------------------------------------------------------------------------
# App setup
# ---------------------------------------------------------------------------

app = FastAPI(
    title="Watershed CN Analyzer",
    description="Clips CORINE 2018 to a watershed and returns SCS Curve Number parameters.",
    version="1.0.0",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],   # tighten this in production
    allow_methods=["*"],
    allow_headers=["*"],
)

# ---------------------------------------------------------------------------
# Config — update these paths to point at your actual files
# ---------------------------------------------------------------------------

CORINE_RASTER_PATH = os.getenv(
    "CORINE_RASTER_PATH",
    "U2018_CLC2018_V2020_20u1.tif",   # default: same folder as main.py
)

WATERSHEDS_GPKG_PATH = os.getenv(
    "WATERSHEDS_GPKG_PATH",
    "watersheds_europe.gpkg",          # GeoPackage with all pre-loaded basins
)

# ---------------------------------------------------------------------------
# CORINE sequential index → real CLC code
# (rasterio returns 1-based band indices, not the actual CLC codes)
# ---------------------------------------------------------------------------

CLC_INDEX_TO_CODE: dict[int, int] = {
    1:  111,   # Continuous urban fabric
    2:  112,   # Discontinuous urban fabric
    3:  121,   # Industrial / commercial units
    4:  122,   # Road and rail networks
    5:  123,   # Port areas
    6:  124,   # Airports
    7:  131,   # Mineral extraction sites
    8:  132,   # Dump sites
    9:  133,   # Construction sites
    10: 141,   # Green urban areas
    11: 142,   # Sport and leisure facilities
    12: 211,   # Non-irrigated arable land
    13: 212,   # Permanently irrigated land
    14: 213,   # Rice fields
    15: 221,   # Vineyards
    16: 222,   # Fruit trees and berry plantations
    17: 223,   # Olive groves
    18: 231,   # Pastures
    19: 241,   # Annual crops + permanent crops
    20: 242,   # Complex cultivation patterns
    21: 243,   # Agriculture + natural vegetation
    22: 244,   # Agro-forestry areas
    23: 311,   # Broad-leaved forest
    24: 312,   # Coniferous forest
    25: 313,   # Mixed forest
    26: 321,   # Natural grasslands
    27: 322,   # Moors and heathland
    28: 323,   # Sclerophyllous vegetation
    29: 324,   # Transitional woodland-shrub
    30: 331,   # Beaches, dunes, sands
    31: 332,   # Bare rocks
    32: 333,   # Sparsely vegetated areas
    33: 334,   # Burnt areas
    34: 335,   # Glaciers and perpetual snow
    35: 411,   # Inland marshes
    36: 412,   # Peat bogs
    37: 421,   # Salt marshes
    38: 422,   # Salines
    39: 423,   # Intertidal flats
    40: 511,   # Water courses
    41: 512,   # Water bodies
    42: 521,   # Coastal lagoons
    43: 522,   # Estuaries
    44: 523,   # Sea and ocean
}

# ---------------------------------------------------------------------------
# Lookup table: CLC code → hydrological parameters
# CN values follow SCS-CN for hydrological soil group B (most common default).
# ---------------------------------------------------------------------------

CORINE_TO_PARAMS: dict[int, dict] = {
    # --- Urban ---
    111: {"CN": 98, "n": 0.011, "description": "Continuous urban fabric"},
    112: {"CN": 85, "n": 0.020, "description": "Discontinuous urban fabric"},
    121: {"CN": 98, "n": 0.011, "description": "Industrial / commercial units"},
    122: {"CN": 98, "n": 0.011, "description": "Road and rail networks"},
    124: {"CN": 98, "n": 0.011, "description": "Airports"},
    # --- Agriculture ---
    211: {"CN": 72, "n": 0.035, "description": "Non-irrigated arable land"},
    212: {"CN": 72, "n": 0.035, "description": "Permanently irrigated land"},
    213: {"CN": 76, "n": 0.035, "description": "Rice fields"},
    221: {"CN": 70, "n": 0.040, "description": "Vineyards"},
    222: {"CN": 70, "n": 0.040, "description": "Fruit trees"},
    231: {"CN": 69, "n": 0.035, "description": "Pastures"},
    241: {"CN": 72, "n": 0.035, "description": "Annual crops + permanent crops"},
    242: {"CN": 72, "n": 0.035, "description": "Complex cultivation patterns"},
    243: {"CN": 72, "n": 0.035, "description": "Agriculture + natural vegetation"},
    # --- Forest ---
    311: {"CN": 55, "n": 0.120, "description": "Broad-leaved forest"},
    312: {"CN": 55, "n": 0.120, "description": "Coniferous forest"},
    313: {"CN": 55, "n": 0.120, "description": "Mixed forest"},
    # --- Grassland / shrub ---
    321: {"CN": 79, "n": 0.035, "description": "Natural grasslands"},
    322: {"CN": 79, "n": 0.040, "description": "Moors and heathland"},
    323: {"CN": 79, "n": 0.040, "description": "Sclerophyllous vegetation"},
    324: {"CN": 77, "n": 0.050, "description": "Transitional woodland-shrub"},
    # --- Wetlands ---
    411: {"CN": 98, "n": 0.100, "description": "Inland marshes"},
    412: {"CN": 98, "n": 0.035, "description": "Peat bogs"},
    421: {"CN": 98, "n": 0.035, "description": "Salt marshes"},
    # --- Water ---
    511: {"CN": 98, "n": 0.011, "description": "Water courses"},
    512: {"CN": 98, "n": 0.011, "description": "Water bodies"},
    # --- Bare / rock ---
    331: {"CN": 91, "n": 0.010, "description": "Beaches, dunes, sands"},
    332: {"CN": 91, "n": 0.010, "description": "Bare rocks"},
    333: {"CN": 88, "n": 0.015, "description": "Sparsely vegetated areas"},
}

DEFAULT_PARAMS = {"CN": 75, "n": 0.050, "description": "Unknown / default"}

# ---------------------------------------------------------------------------
# Pydantic response model
# ---------------------------------------------------------------------------

class WatershedResult(BaseModel):
    watershed_id: Optional[str] = Field(None, description="ID of the queried watershed")
    corine_index: int = Field(..., description="Raw CORINE raster index (1-based)")
    corine_code: int = Field(..., description="Actual CLC code (e.g. 311)")
    land_cover: str = Field(..., description="Land cover description")
    CN: float = Field(..., description="SCS Curve Number")
    mannings_n: float = Field(..., description="Manning's roughness coefficient")
    S: float = Field(..., description="Potential maximum retention (mm)")
    Ia: float = Field(..., description="Initial abstraction (mm)")
    pixel_count: int = Field(..., description="Number of CORINE pixels inside watershed")
    all_codes: dict = Field(..., description="All CLC codes found and their pixel counts")


# ---------------------------------------------------------------------------
# Core analysis function (reusable)
# ---------------------------------------------------------------------------

def analyse_watershed(watershed_gdf: gpd.GeoDataFrame, corine_path: str, watershed_id: str = "custom") -> WatershedResult:
    """
    Clip the CORINE raster to the watershed, find the dominant land cover,
    map to CN + Manning's n, compute S and Ia.
    """
    if not os.path.exists(corine_path):
        raise FileNotFoundError(f"CORINE raster not found: {corine_path}")

    with rasterio.open(corine_path) as src:
        # Reproject watershed to raster CRS for masking
        ws_reproj = watershed_gdf.to_crs(src.crs)

        clc_array, _ = rasterio.mask.mask(src, ws_reproj.geometry, crop=True)
        clc_array = clc_array[0].astype(np.int16)
        clc_array[clc_array < 0] = 0  # nodata → 0

    # Dominant code via zonal_stats (categorical)
    stats = zonal_stats(
        ws_reproj,
        corine_path,
        categorical=True,
        nodata=0,
    )

    # stats is a list of dicts; merge counts across all features
    merged: dict[int, int] = {}
    for s in stats:
        if s:
            for k, v in s.items():
                merged[int(k)] = merged.get(int(k), 0) + int(v)

    if not merged:
        raise ValueError("No valid CORINE pixels found inside the watershed geometry.")

    # Dominant index (excluding 0 = nodata)
    valid = {k: v for k, v in merged.items() if k > 0}
    dominant_index = int(max(valid, key=valid.get))
    pixel_count = int(sum(valid.values()))

    # Map index → CLC code → parameters
    clc_code = CLC_INDEX_TO_CODE.get(dominant_index, 0)
    params = CORINE_TO_PARAMS.get(clc_code, DEFAULT_PARAMS)

    CN = float(params["CN"])
    n  = float(params["n"])
    S  = round((1000.0 / CN) - 10.0, 4)
    Ia = round(0.05 * S, 4)

    # Human-readable code counts for transparency
    all_codes = {
        str(CLC_INDEX_TO_CODE.get(k, k)): v
        for k, v in sorted(valid.items(), key=lambda x: -x[1])
    }

    return WatershedResult(
        watershed_id=watershed_id,
        corine_index=dominant_index,
        corine_code=clc_code,
        land_cover=params["description"],
        CN=CN,
        mannings_n=n,
        S=S,
        Ia=Ia,
        pixel_count=pixel_count,
        all_codes=all_codes,
    )


# ---------------------------------------------------------------------------
# Endpoints
# ---------------------------------------------------------------------------

@app.get("/", summary="Health check")
def root():
    return {"status": "ok", "message": "Watershed CN Analyzer is running."}


@app.get(
    "/watershed/{watershed_id}",
    response_model=WatershedResult,
    summary="Analyse a pre-loaded watershed by ID",
    description=(
        "Looks up the watershed by ID from the pre-loaded GeoPackage "
        "(watersheds_europe.gpkg), clips CORINE 2018, and returns CN parameters."
    ),
)
def analyse_by_id(
    watershed_id: str,
    id_field: str = Query("basin_id", description="Column name used as the basin identifier"),
):
    if not os.path.exists(WATERSHEDS_GPKG_PATH):
        raise HTTPException(
            status_code=503,
            detail=f"Watershed GeoPackage not found at '{WATERSHEDS_GPKG_PATH}'. "
                   "Set the WATERSHEDS_GPKG_PATH environment variable.",
        )

    gdf = gpd.read_file(WATERSHEDS_GPKG_PATH)

    if id_field not in gdf.columns:
        raise HTTPException(
            status_code=400,
            detail=f"Column '{id_field}' not found. Available columns: {list(gdf.columns)}",
        )

    match = gdf[gdf[id_field].astype(str) == str(watershed_id)]
    if match.empty:
        raise HTTPException(status_code=404, detail=f"Watershed '{watershed_id}' not found.")

    try:
        return analyse_watershed(match.to_crs("EPSG:4326"), CORINE_RASTER_PATH, watershed_id)
    except FileNotFoundError as e:
        raise HTTPException(status_code=503, detail=str(e))
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))


@app.post(
    "/watershed/upload",
    response_model=WatershedResult,
    summary="Upload a shapefile (.zip) and analyse it",
    description=(
        "Upload a zipped shapefile of a single watershed polygon. "
        "The API clips CORINE 2018 to it and returns CN parameters."
    ),
)
async def analyse_uploaded_shapefile(
    file: UploadFile = File(..., description="Zipped shapefile (.zip containing .shp, .dbf, .shx, .prj)"),
):
    if not file.filename.endswith(".zip"):
        raise HTTPException(status_code=400, detail="Please upload a .zip file containing the shapefile.")

    tmp_dir = tempfile.mkdtemp()
    try:
        zip_path = os.path.join(tmp_dir, "upload.zip")
        with open(zip_path, "wb") as f:
            content = await file.read()
            f.write(content)

        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(tmp_dir)

        shp_files = [
            os.path.join(root, fname)
            for root, _, files in os.walk(tmp_dir)
            for fname in files
            if fname.endswith(".shp")
        ]

        if not shp_files:
            raise HTTPException(status_code=400, detail="No .shp file found inside the zip archive.")

        gdf = gpd.read_file(shp_files[0]).to_crs("EPSG:4326")

        try:
            return analyse_watershed(gdf, CORINE_RASTER_PATH, watershed_id=file.filename)
        except FileNotFoundError as e:
            raise HTTPException(status_code=503, detail=str(e))
        except ValueError as e:
            raise HTTPException(status_code=422, detail=str(e))

    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


@app.post(
    "/watershed/geojson",
    response_model=WatershedResult,
    summary="Analyse a watershed from a GeoJSON body",
    description=(
        "POST a GeoJSON Feature or FeatureCollection representing the watershed polygon. "
        "Useful when the frontend sends a clicked polygon geometry directly."
    ),
)
async def analyse_geojson(request: dict):
    try:
        gdf = gpd.GeoDataFrame.from_features(
            request.get("features", [request]) if request.get("type") == "FeatureCollection"
            else [request],
            crs="EPSG:4326",
        )
    except Exception as e:
        raise HTTPException(status_code=400, detail=f"Invalid GeoJSON: {e}")

    if gdf.empty:
        raise HTTPException(status_code=400, detail="GeoJSON contained no valid features.")

    try:
        return analyse_watershed(gdf, CORINE_RASTER_PATH, watershed_id="geojson_upload")
    except FileNotFoundError as e:
        raise HTTPException(status_code=503, detail=str(e))
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))


@app.get("/lookup/{clc_code}", summary="Look up CN parameters for a CLC code")
def lookup_params(clc_code: int):
    params = CORINE_TO_PARAMS.get(clc_code)
    if not params:
        raise HTTPException(status_code=404, detail=f"CLC code {clc_code} not in lookup table.")
    CN = params["CN"]
    S  = round((1000.0 / CN) - 10.0, 4)
    Ia = round(0.05 * S, 4)
    return {
        "clc_code": clc_code,
        "description": params["description"],
        "CN": CN,
        "mannings_n": params["n"],
        "S": S,
        "Ia": Ia,
    }