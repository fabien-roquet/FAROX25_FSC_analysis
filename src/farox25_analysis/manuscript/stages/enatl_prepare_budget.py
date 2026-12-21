"""Load the native-grid budget intermediate; no daily model fields are read."""
from datetime import date, timedelta
import json

from farox25_analysis.config import load_config
from farox25_analysis.control_volumes import model_vertices
from farox25_analysis.density_thresholds import model_equivalent_threshold, model_thresholds
from farox25_analysis.enatl_sections import diagnostic_cache_paths

ENATL_CONFIG = load_config("enatl")
ENATL_ANALYSIS = ENATL_CONFIG["analysis"]
START_DATE = date.fromisoformat(ENATL_ANALYSIS["start_date"])
END_DATE = date.fromisoformat(ENATL_ANALYSIS["end_date"])
SIGMA_THRESH = model_equivalent_threshold(ENATL_CONFIG)
MODEL_SIGMA_THRESHOLDS = model_thresholds(ENATL_CONFIG)
PRIMARY_THRESHOLD_INDEX = 0
SV = 1e6
DT = 86400.0
A, B, C, D = (tuple(ENATL_CONFIG["control_volume"][key]) for key in "ABCD")
vertices = model_vertices(ENATL_CONFIG)
poly_lon = vertices[:, 0].tolist()
poly_lat = vertices[:, 1].tolist()
all_dates = [START_DATE + timedelta(days=i) for i in range((END_DATE - START_DATE).days + 1)]
ndays = len(all_dates)
BUDGET_CACHE_FILE = diagnostic_cache_paths(ENATL_CONFIG)["control_volume"]
if not BUDGET_CACHE_FILE.is_file():
    raise FileNotFoundError(
        f"Missing {BUDGET_CACHE_FILE}. Restore the data bundle or explicitly run "
        "scripts/process_enatl60.py budget using the daily model archive."
    )
with np.load(BUDGET_CACHE_FILE, allow_pickle=False) as budget_cache:
    budget_metadata = json.loads(str(budget_cache["metadata_json"]))
    np.testing.assert_array_equal(
        budget_cache["model_sigma0_thresholds_kg_m3"], MODEL_SIGMA_THRESHOLDS
    )
    cached_dates = budget_cache["dates"].astype(str).tolist()
    if cached_dates != [day.isoformat() for day in all_dates]:
        raise ValueError("Model budget dates differ from the configured daily interval.")
    for budget_key in ("V", "Qnet", "dVdt", "Residual", "T_AB", "T_CD", "T_AC", "T_BD"):
        array = np.asarray(budget_cache[budget_key], float).copy()
        if array.shape != (1, ndays):
            raise ValueError(f"Unexpected {budget_key} dimensions: {array.shape}")
        globals()[budget_key + "_by_threshold"] = array
        globals()[budget_key] = array[0]
np.testing.assert_allclose(Qnet, T_AB + T_CD + T_AC + T_BD, atol=1e-6)
np.testing.assert_allclose(Residual, dVdt - Qnet, equal_nan=True, atol=1e-6)
print(f"Loaded native-grid budget: {ndays} days, sigma0 >= {SIGMA_THRESH:.3f}.")
