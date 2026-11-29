"""Configuration. The Compound Explorer reads only its data folder: compounds.db + public.env, made by
`python -m chemsearch.build` from Excel/CSV files. It never connects to any other database.

The data folder is searched for under CHEM_DATA_SEARCH (up to 3 levels deep), by default data
next to this project; in the Docker image it is /home/app/data, where the data folder is mounted.
Settings come from public.env in that folder (and may be overridden by environment variables).
"""
import os
from dataclasses import dataclass, field
from pathlib import Path

# ---------------------------------------------------------------- finding the data folder
ROOT = Path(__file__).resolve().parent.parent
DATA_FILES = ("compounds.db", "public.env")  # written by chemsearch.build


def find_data(root: Path, max_depth: int = 3):
    """The first folder under root (searched breadth-first) holding both files made by chemsearch.build."""
    level = [root]
    for _ in range(max_depth + 1):
        nxt = []
        for d in level:
            if all((d / f).is_file() for f in DATA_FILES):
                return d
            try:
                nxt += sorted(p for p in d.iterdir() if p.is_dir() and not p.name.startswith("."))
            except OSError:
                pass
        level = nxt
    return None


DATA_SEARCH = Path(os.environ.get("CHEM_DATA_SEARCH") or ROOT / "data")
DATA_DIR = find_data(DATA_SEARCH)
if DATA_DIR is not None:
    try:
        from dotenv import load_dotenv
        load_dotenv(DATA_DIR / "public.env")
    except ImportError:  # python-dotenv is a requirement; this only keeps imports working without it
        pass
    os.environ.setdefault("CHEM_CACHE_DIR", str(DATA_DIR / ".chemsearch_cache"))
# The only database chemsearch ever opens is the data folder's own SQLite file.
os.environ["CHEM_DB_URL"] = f"sqlite:///{(DATA_DIR / 'compounds.db').as_posix()}" if DATA_DIR else ""


# ---------------------------------------------------------------- settings
def _list(name: str) -> list[str]:
    """A comma-separated environment variable as a list (empty items dropped; [] if the variable isn't set)."""
    raw = os.environ.get(name, "").strip()
    return [c.strip() for c in raw.split(",") if c.strip()]


@dataclass
class Config:
    """The app's settings, read from the environment (public.env of the data folder, or environment variables)."""
    # set above from the data folder; not configurable
    db_url: str = field(default_factory=lambda: os.environ.get("CHEM_DB_URL", ""))
    table: str = field(default_factory=lambda: os.environ.get("CHEM_TABLE", "compounds"))
    id_col: str = field(default_factory=lambda: os.environ.get("CHEM_ID_COL", "id"))
    struct_col: str = field(default_factory=lambda: os.environ.get("CHEM_STRUCT_COL", "smiles"))
    # smiles | molblock | inchi
    struct_format: str = field(default_factory=lambda: os.environ.get("CHEM_STRUCT_FORMAT", "smiles").lower())
    # Extra columns to show in results (empty = all columns except the structure column)
    display_cols: list[str] = field(default_factory=lambda: _list("CHEM_DISPLAY_COLS"))
    # Where the fingerprint index is cached between restarts
    cache_dir: Path = field(default_factory=lambda: Path(os.environ.get("CHEM_CACHE_DIR", ".chemsearch_cache")))
    max_results: int = field(default_factory=lambda: int(os.environ.get("CHEM_MAX_RESULTS", "5000")))
    fp_radius: int = field(default_factory=lambda: int(os.environ.get("CHEM_FP_RADIUS", "2")))
    fp_bits: int = field(default_factory=lambda: int(os.environ.get("CHEM_FP_BITS", "2048")))
    # CPU cores used to build the index: 0 = all of them, 1 = no parallelism
    workers: int = field(default_factory=lambda: int(os.environ.get("CHEM_WORKERS", "0")))
    # Time limit (seconds) for a maximum-common-substructure search; the best MCS found so far is used
    mcs_timeout: int = field(default_factory=lambda: int(os.environ.get("CHEM_MCS_TIMEOUT", "10")))
    app_title: str = field(default_factory=lambda: os.environ.get("CHEM_APP_TITLE", "Compound Explorer").strip() or "Compound Explorer")

    def validate(self) -> None:
        """Check the settings: raises RuntimeError if there is no data folder or the structure format is not supported.
        """
        if not self.db_url:
            raise RuntimeError(f"No data folder found under {DATA_SEARCH}: run  python -m chemsearch.build  first")
        if self.struct_format not in {"smiles", "molblock", "inchi"}:
            raise RuntimeError("CHEM_STRUCT_FORMAT must be smiles, molblock or inchi")

    def signature(self) -> str:
        """Identifies the index contents, so a config change triggers a rebuild."""
        return "|".join(
            map(str, [self.db_url.split("@")[-1], self.table, self.id_col, self.struct_col,
                      self.struct_format, self.fp_radius, self.fp_bits, 4])  # 4: properties + libraries
        )
