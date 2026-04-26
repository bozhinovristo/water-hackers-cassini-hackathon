import rasterio
import rasterio.mask
import geopandas as gpd
import numpy as np
from rasterstats import zonal_stats

# --- 1. Load watershed ---
watershed = gpd.read_file("Sliv.shp").to_crs("EPSG:4326")

# --- 2. Clip CORINE to watershed ---
with rasterio.open("U2018_CLC2018_V2020_20u1.tif") as src:
    watershed_reproj = watershed.to_crs(src.crs)
    clc_array, clc_transform = rasterio.mask.mask(src, watershed_reproj.geometry, crop=True)
    clc_array = clc_array[0].astype(np.int16)
    clc_array[clc_array < 0] = 0

print("Unique CLC codes:", np.unique(clc_array))

# --- 3. Zonal stats (use filepath directly) ---
stats = zonal_stats(watershed_reproj, "U2018_CLC2018_V2020_20u1.tif", categorical=True, nodata=0)
watershed["corine_code"] = [int(max(s, key=s.get)) if s else 0 for s in stats]
print("Assigned codes:\n", watershed["corine_code"].value_counts())

# CLC sequential index → real CLC code
clc_index_to_code = {
    2: 112,   # Discontinuous urban
    14: 213,  # Rice fields
    20: 242,  # Complex cultivation
    21: 243,  # Agriculture + natural vegetation
    23: 311,  # Broad-leaved forest  ← your dominant class, correct!
    26: 321,  # Natural grasslands
    29: 324,  # Transitional woodland/shrub
}

# Apply BEFORE the lookup table
watershed["corine_code"] = watershed["corine_code"].map(
    lambda c: clc_index_to_code.get(c, 0)
)
print("Mapped CLC codes:", watershed["corine_code"].value_counts())

# --- 4. Lookup table ---
corine_to_params = {
    111: {"CN": 98, "n": 0.011},
    112: {"CN": 85, "n": 0.020},
    211: {"CN": 72, "n": 0.035},
    231: {"CN": 69, "n": 0.035},
    311: {"CN": 55, "n": 0.120},
    312: {"CN": 55, "n": 0.120},
    313: {"CN": 55, "n": 0.120},
    321: {"CN": 79, "n": 0.035},
    412: {"CN": 98, "n": 0.035},
    512: {"CN": 98, "n": 0.011},
}

# --- 5. Map parameters ---
watershed["CN"]         = watershed["corine_code"].map(lambda c: corine_to_params.get(c, {"CN": 75})["CN"])
watershed["mannings_n"] = watershed["corine_code"].map(lambda c: corine_to_params.get(c, {"n": 0.05})["n"])

# --- 6. SCS calculations ---
watershed["S"]  = (1000 / watershed["CN"]) - 10
watershed["Ia"] = 0.05 * watershed["S"]

print(watershed[["corine_code", "CN", "mannings_n", "S", "Ia"]])
watershed.to_file("watershed_with_CN.gpkg",driver = "GPKG")