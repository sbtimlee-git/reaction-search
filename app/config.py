from pathlib import Path
import os

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

DB_PATH = Path(os.getenv("REACTION_DB_PATH", str(DATA_DIR / "reactions.db")))

DEFAULT_SEARCH_LIMIT = 25
DEFAULT_MIN_SIMILARITY = 0.35
