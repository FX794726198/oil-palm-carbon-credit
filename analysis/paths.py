"""Repository paths. Every script resolves its inputs and outputs from here, so the repository can live anywhere."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
CELLS = str(DATA / 'cells') + '/'          # 1-degree cell summaries extracted in Google Earth Engine
MODEL = str(DATA / 'model') + '/'          # posterior draws of the growth models, GEDI biomass bootstrap
DEDUCE = str(DATA / 'deduce') + '/'        # oil palm rows of DeDuCE v2.1
PLOTS = str(DATA / 'plots') + '/'          # converted-plot point sample (TreeMap x Hansen x GLCLU)
EXT = str(DATA / 'external') + '/'         # Natural Earth boundaries, FAOSTAT production
RES = str(ROOT / 'results') + '/'          # analysis outputs read by the figure scripts
FIG = str(ROOT / 'figures' / 'out') + '/'  # rendered figures (not stored in the repository)
COUNTRIES = EXT + 'naturalearth/ne_50m_admin_0_countries.geojson'
LAND = EXT + 'naturalearth/ne_50m_land.geojson'
FAO_PALM = EXT + 'fao/palm-oil-production.csv'
