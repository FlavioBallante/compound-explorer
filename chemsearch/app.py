"""Compound Explorer web app: compound search by ID, exact structure, similarity, substructure and properties.

Author: Flavio Ballante, Chemical Biology Consortium Sweden (CBCS-KI), Karolinska Institutet - 2026 | e-mail: flavio.ballante@ki.se

It reads only its own data folder (compounds.db + public.env, made by `python -m chemsearch.build` from
Excel/CSV files); it never connects to any other database and never changes its data.
"""
from __future__ import annotations

import functools
import logging
import os
import threading
import time
from contextlib import asynccontextmanager, contextmanager
from pathlib import Path
from typing import Literal

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.middleware.gzip import GZipMiddleware
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from rdkit import Chem, DataStructs
from rdkit.Chem import rdDepictor, rdFingerprintGenerator, rdFMCS
from rdkit.Chem.Draw import rdMolDraw2D
from sqlalchemy import bindparam, inspect, text

from . import __version__
from .config import DATA_DIR, DATA_SEARCH, Config
from .index import ChemIndex, load_or_build, make_engine, q, structure_keys, worker_count

# ---------------------------------------------------------------- set-up: logging, settings and shared state
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("chemsearch")

cfg = Config()
STATE: dict = {"index": None, "engine": None, "building": False, "error": None}
_lock = threading.Lock()


# ---------------------------------------------------------------- data and search index loading
def engine():
    """The database engine of the data folder; HTTP 503 if no data was found at start-up."""
    if STATE["engine"] is None:
        raise HTTPException(503, "No data: build it first with  python -m chemsearch.build")
    return STATE["engine"]


def _build() -> None:
    """Load or build the search index (runs in the background thread started by start_build).

    Records build progress in STATE for /api/status, and the error if the build fails; always releases the build
    lock.
    """
    try:
        STATE["build_progress"] = None
        STATE["index"] = load_or_build(STATE["engine"], cfg,
                                       progress=lambda done, total: STATE.update(build_progress=(done, total)))
        STATE["error"] = None
    except Exception as e:
        log.error("index build failed: %s", e)
        STATE["index"] = None
        STATE["error"] = f"{type(e).__name__}: {str(e).splitlines()[0][:300]}"
    finally:
        STATE["building"] = False
        _lock.release()


def start_build() -> None:
    """Load the saved search index, or build it (first start after new data) in a background thread."""
    if STATE["engine"] is None or not _lock.acquire(blocking=False):
        return
    STATE["building"] = True
    threading.Thread(target=_build, daemon=True).start()


@asynccontextmanager
async def lifespan(app: FastAPI):
    """Start-up and shut-down of the app: open the data folder and start loading the index; close the engine at the
    end.
    """
    if DATA_DIR is None:
        log.error("no data found: looked for a folder with compounds.db and public.env under %s "
                  "(up to 3 levels deep). Build it with  python -m chemsearch.build  (in the Docker image: "
                  "mount that folder at %s).", DATA_SEARCH, DATA_SEARCH)
        STATE["error"] = "no data found"
    else:
        log.info("using data in %s", DATA_DIR)
        STATE["engine"] = make_engine(cfg)
        start_build()
    yield
    if STATE["engine"] is not None:
        STATE["engine"].dispose()


# -------------------------------------------------------------- the web app, its static files and compression
app = FastAPI(title=cfg.app_title, version=__version__, lifespan=lifespan,
              description="Search and compare the compound collection.")
STATIC = Path(__file__).parent / "static"
# Bundled front-end files (the JSME structure editor), so the page needs no internet access.
app.mount("/static", StaticFiles(directory=STATIC), name="static")
# Compress responses: result lists are mostly SVG drawings (text), which shrink about tenfold.
app.add_middleware(GZipMiddleware, minimum_size=2000)

# ---------------------------------------------------------------- limits that protect a public site
# The site is open to anyone, so every input is bounded: one oversized structure or request must not be
# able to keep the server busy for minutes.
MAX_BODY_BYTES = 4_000_000    # largest request body accepted (5,000 IDs with filters are far below this)
MAX_ID_CHARS = 2_000_000      # longest ID list (text) of an ID search
MAX_SMILES_CHARS = 2_000      # longest SMILES drawn or used in the common substructure
MAX_STRUCT_CHARS = 20_000     # longest query structure (a drawn query arrives as a molfile)
MAX_ATOMS = 400               # largest structure parsed for a query or a drawing
PREFIX_CAP = 50_000           # most IDs a prefix match looks at
HEAVY_SLOTS = max(1, int(os.environ.get("CHEM_HEAVY_SLOTS", "4")))  # expensive requests running at once
HEAVY_WAIT = 15               # seconds an expensive request waits for a free slot before giving up
_heavy_slots = threading.BoundedSemaphore(HEAVY_SLOTS)


@app.middleware("http")
async def limit_body(request: Request, call_next):
    """Refuse requests whose body is larger than MAX_BODY_BYTES (by their Content-Length), with HTTP 413."""
    n = request.headers.get("content-length", "")
    if n.isdigit() and int(n) > MAX_BODY_BYTES:
        return JSONResponse({"detail": "The request is too large."}, status_code=413)
    return await call_next(request)


@contextmanager
def heavy_slot():
    """Hold one of the HEAVY_SLOTS slots for an expensive piece of work (common substructure, clustering,
    substructure search, analogues), so that a burst of such requests cannot take every worker thread and
    core. Raises HTTP 503 if no slot becomes free within HEAVY_WAIT seconds."""
    if not _heavy_slots.acquire(timeout=HEAVY_WAIT):
        raise HTTPException(503, "The server is busy with other searches. Please try again in a moment.")
    try:
        yield
    finally:
        _heavy_slots.release()


def heavy(fn):
    """Decorator: run an endpoint inside heavy_slot()."""
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        """Run the endpoint while holding a slot."""
        with heavy_slot():
            return fn(*args, **kwargs)
    return wrapper


def small_mol(smiles: str):
    """A SMILES as an RDKit molecule, or None if it is unreadable, empty, or larger than the limits allow."""
    if not smiles or len(smiles) > MAX_SMILES_CHARS:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not 0 < mol.GetNumAtoms() <= MAX_ATOMS:
        return None
    return mol

# Result lists can be long (up to 5000): only the first DRAW_FIRST structures are drawn with the results;
# the page asks /api/draw for the others as they scroll into view.
DRAW_FIRST = 100


def index() -> ChemIndex:
    """The loaded search index; HTTP 503 while it is still being built or if it could not be built."""
    idx = STATE["index"]
    if idx is None:
        engine()
        if STATE["building"]:
            raise HTTPException(503, "The search index is still being built; try again shortly.")
        raise HTTPException(503, "Search is not available: " + (STATE["error"] or "no index"))
    return idx


# ---------------------------------------------------------------- query parsing
QueryFormat = Literal["auto", "smiles", "smarts", "molblock"]


def parse_query(structure: str, fmt: QueryFormat, for_substructure: bool = False):
    """Parse a query structure into an RDKit molecule.

    fmt "auto" recognises a molfile, an InChI or a SMILES; for a substructure query, text that is not valid SMILES
    is tried as SMARTS. Raises HTTP 400 if the structure can't be read.
    """
    raw = (structure or "").rstrip()
    s = raw.strip()
    if not s:
        raise HTTPException(400, "Empty structure")
    if len(raw) > MAX_STRUCT_CHARS:
        raise HTTPException(400, "The structure is too large.")
    is_molblock = "M  END" in s or "V2000" in s or "V3000" in s
    if fmt == "auto":
        if is_molblock:
            fmt = "molblock"
        elif s.startswith("InChI="):
            mol = Chem.MolFromInchi(s)
            if mol is None:
                raise HTTPException(400, "Could not parse InChI")
            return mol
        else:
            fmt = "smiles"
    if fmt == "molblock":
        # Keep leading blank lines: the first three lines of a molfile are positional headers.
        mol = Chem.MolFromMolBlock(raw)
    elif fmt == "smarts":
        mol = Chem.MolFromSmarts(s)
    else:
        mol = Chem.MolFromSmiles(s)
        if mol is None and for_substructure:  # e.g. queries with explicit query features
            mol = Chem.MolFromSmarts(s)
            fmt = "smarts"
    if mol is None or mol.GetNumAtoms() == 0:
        raise HTTPException(400, f"Could not parse the structure as {fmt.upper()}")
    if mol.GetNumAtoms() > MAX_ATOMS:
        raise HTTPException(400, f"The structure is too large (more than {MAX_ATOMS} atoms).")
    if fmt == "smarts" and not for_substructure:
        mol.UpdatePropertyCache(strict=False)
    return mol


# ---------------------------------------------------------------- depiction
def svg(smiles: str, highlight=None, w: int = 240, h: int = 180) -> str:
    """Draw a SMILES as an SVG for a result card, highlighting the match of `highlight` (a query molecule) if given; ""
    if the SMILES can't be read (or is larger than the limits allow).
    """
    mol = small_mol(smiles)
    if mol is None:
        return ""
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    opts = d.drawOptions()
    opts.clearBackground = False
    opts.addStereoAnnotation = True
    opts.fixedBondLength = 28
    atoms, bonds = [], []
    if highlight is not None:
        match = mol.GetSubstructMatch(highlight)
        atoms = list(match)
        if match:
            for b in highlight.GetBonds():
                bond = mol.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()])
                if bond is not None:
                    bonds.append(bond.GetIdx())
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, highlightAtoms=atoms, highlightBonds=bonds)
    d.FinishDrawing()
    return d.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>\n", "")


MCS_COLOUR = (0.62, 0.86, 0.80)  # teal, distinct from the pink substructure-query highlight


MCS_PX_PER_UNIT = 22.0  # drawing scale for aligned cards (RDKit bonds are 1.5 units, ~28 px on screen)


def svg_mol(mol, atoms=(), bonds=(), colour=MCS_COLOUR, w: int = 240, h: int = 180) -> str:
    """Draw a molecule using the 2D coordinates it already has (used for MCS-aligned drawings).

    Every card uses the same scale, so the shared core is the same size everywhere; a molecule is
    only shrunk if it would not otherwise fit. (RDKit's default scales each drawing to fill its card.)"""
    from rdkit import Geometry

    m = rdMolDraw2D.PrepareMolForDrawing(mol)
    conf = m.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(m.GetNumAtoms())]
    ys = [conf.GetAtomPosition(i).y for i in range(m.GetNumAtoms())]
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    margin = 1.2  # room for atom labels, in coordinate units
    s = min(MCS_PX_PER_UNIT, w / (max(xs) - min(xs) + 2 * margin), h / (max(ys) - min(ys) + 2 * margin))
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    opts = d.drawOptions()
    opts.clearBackground = False
    opts.addStereoAnnotation = True
    opts.setHighlightColour(colour)
    opts.minFontSize = 11  # keep atom labels readable when a large molecule is shrunk to fit
    d.SetScale(w, h, Geometry.Point2D(cx - w / (2 * s), cy - h / (2 * s)),
               Geometry.Point2D(cx + w / (2 * s), cy + h / (2 * s)))
    d.DrawMolecule(m, highlightAtoms=list(atoms), highlightBonds=list(bonds))
    d.FinishDrawing()
    return d.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>\n", "")


# ---------------------------------------------------------------- DB metadata
def fetch_rows(ids: list) -> dict:
    """Fetch full rows for the given IDs from the database, keyed by str(id)."""
    if not ids:
        return {}
    eng = engine()
    out = {}
    sql = text(
        f"SELECT * FROM {q(eng, cfg.table)} WHERE {q(eng, cfg.id_col)} IN :ids"
    ).bindparams(bindparam("ids", expanding=True))
    with eng.connect() as conn:
        for start in range(0, len(ids), 900):
            for row in conn.execute(sql, {"ids": ids[start:start + 1000]}).mappings():
                out[str(row[cfg.id_col])] = row
    return out


def clean_value(v):
    """Make a database value safe to send as JSON: binary data is summarised, long text cut to 300 characters."""
    if v is None or isinstance(v, (int, float, bool)):
        return v
    if isinstance(v, (bytes, bytearray)):
        return f"<{len(v)} bytes>"
    s = str(v)
    return s if len(s) <= 300 else s[:300] + "..."


# ---------------------------------------------------------------- result cards
PROP_DIGITS = {"mw": 1, "logp": 2, "tpsa": 1, "fsp3": 2}


def hit_storage(idx, p: int) -> list[str]:
    """Codes of the storage classes (in order) of the compound at index position p; [] if none or no data."""
    m = getattr(idx, "storage_matrix", None)
    return [] if m is None else [c["code"] for c, on in zip(idx.storage_classes, m[p]) if on]


def hit_props(idx, p: int) -> dict:
    """Calculated properties, PAINS/covalent flags and storage classes of the compound at index position p, for its
    result card.
    """
    if not idx.props:
        return {"storage": hit_storage(idx, p)}
    import math
    props = {}
    for name, col in idx.props.items():
        v = col[p].item()
        if isinstance(v, float):
            v = None if math.isnan(v) else round(v, PROP_DIGITS.get(name, 2))
        props[name] = v
    ph = getattr(idx, "charge_ph74", None)
    if ph is not None:  # only when the data has it, so the page knows which charge it shows
        v = float(ph[p])
        props["charge_ph74"] = None if math.isnan(v) else (int(v) if v.is_integer() else round(v, 2))
    return {"props": props, "flags": {"pains": idx.pains[p], "covalent": idx.covalent[p]},
            "storage": hit_storage(idx, p)}


def build_hits(positions_scores: list[tuple[int, float | None]], highlight=None, total=None, elapsed=0.0):
    """Result cards for these index positions; only the first DRAW_FIRST come with a drawing ("svg": None
    for the rest, drawn on request by /api/draw)."""
    idx = index()
    ids = [idx.ids[p] for p, _ in positions_scores]
    rows = fetch_rows(ids)
    hits = []
    for n, ((p, score), cid) in enumerate(zip(positions_scores, ids)):
        row = rows.get(str(cid), {})
        cols = cfg.display_cols or [c for c in row.keys() if c not in (cfg.id_col, cfg.struct_col)]
        hits.append({
            "id": cid,
            "smiles": idx.smiles[p],
            "score": None if score is None else round(score, 4),
            "svg": svg(idx.smiles[p], highlight) if n < DRAW_FIRST else None,
            "data": {c: clean_value(row.get(c)) for c in cols if c in row},
            **hit_props(idx, p),
        })
    return {
        "count": len(hits),
        "total": len(hits) if total is None else total,
        "truncated": total is not None and total > len(hits),
        "elapsed_ms": round(elapsed * 1000, 1),
        "hits": hits,
    }


# ---------------------------------------------------------------- property filters
# "charge" is the formal charge of the structure as stored (its parent); "charge_ph74" the predicted net charge at
# pH 7.4, when the data has it (chemsearch.build --charge-ph74).
RANGE_FIELDS = ("heavy_atoms", "mw", "logp", "hbd", "hba", "rotb", "tpsa",
                "arom_rings", "aliph_rings", "fsp3", "charge", "charge_ph74")


# The criteria of each rule: name -> (property column, test that is True when the criterion is VIOLATED).
# Rule of 5 (Lipinski 1997) counts donors/acceptors as NH + OH / N + O; Rule of 3 (Congreve 2003) uses
# RDKit's functional-group-based counts. rotb/tpsa are the extra Rule-of-3 criteria from Congreve's paper.
RO5_CRITERIA = {"mw": ("mw", lambda v: v > 500), "logp": ("logp", lambda v: v > 5),
                "hbd": ("hbd", lambda v: v > 5), "hba": ("hba", lambda v: v > 10)}
RO3_CRITERIA = {"mw": ("mw", lambda v: v >= 300), "logp": ("logp", lambda v: v > 3),
                "hbd": ("hbd_lip", lambda v: v > 3), "hba": ("hba_lip", lambda v: v > 3),
                "rotb": ("rotb", lambda v: v > 3), "tpsa": ("tpsa", lambda v: v > 60)}
Ro5Name = Literal["mw", "logp", "hbd", "hba"]
Ro3Name = Literal["mw", "logp", "hbd", "hba", "rotb", "tpsa"]


class Filters(BaseModel):
    """Property filters, applied to every search type before the result limit."""
    ro5: Literal["any", "pass", "fail"] = "any"
    ro5_criteria: list[Ro5Name] = Field(default_factory=lambda: list(RO5_CRITERIA),
                                        description="Rule of 5 criteria to apply (unlisted ones are ignored)")
    ro5_max_violations: int = Field(1, ge=0, le=4, description="how many of those criteria may be violated to pass (Lipinski: 1)")
    ro3: Literal["any", "pass", "fail"] = "any"
    ro3_criteria: list[Ro3Name] = Field(default_factory=lambda: ["mw", "logp", "hbd", "hba"],
                                        description="Rule of 3 criteria to apply; add rotb and tpsa for the extended rule")
    ro3_max_violations: int = Field(0, ge=0, le=6, description="how many of those criteria may be violated to pass")
    ro3_extended: bool = Field(False, description="(older option) same as adding rotb and tpsa to ro3_criteria")
    ranges: dict[str, list[float | None]] = Field(default_factory=dict, description="field -> [min, max]")
    covalent: Literal["any", "only", "exclude"] = "any"
    pains: Literal["any", "only", "exclude"] = "any"
    libraries: list[str] = Field(default_factory=list, description="keep compounds in ANY of these libraries")
    storage: list[str] = Field(default_factory=list, max_length=30,
                               description="keep compounds stored in ANY of these ways: codes of storage classes, "
                                           "e.g. plate, tube, vial (those of the data are listed by /api/status)")

    def active(self) -> bool:
        """Whether any filter is set."""
        return (self.ro5 != "any" or self.ro3 != "any" or self.covalent != "any" or self.pains != "any"
                or bool(self.libraries) or bool(self.storage)
                or any(v is not None for r in self.ranges.values() for v in r))


def filter_mask(f: "Filters | None"):
    """Boolean numpy array over index positions, or None when no filter is set."""
    import numpy as np
    if f is None or not f.active():
        return None
    idx = index()
    P = idx.props
    if not P:
        raise HTTPException(503, "This index has no properties yet; rebuild the index to use filters.")
    m = np.ones(len(idx.ids), dtype=bool)
    for rule, label, table, names, max_v in (
            (f.ro5, "Rule of 5", RO5_CRITERIA, f.ro5_criteria, f.ro5_max_violations),
            (f.ro3, "Rule of 3", RO3_CRITERIA, list(dict.fromkeys(f.ro3_criteria + (["rotb", "tpsa"] if f.ro3_extended else []))),
             f.ro3_max_violations)):
        if rule == "any":
            continue
        if not names:
            raise HTTPException(400, f"{label}: tick at least one criterion.")
        viol = np.zeros(len(idx.ids), dtype=np.int16)
        for n in dict.fromkeys(names):
            col, broken = table[n]
            viol += broken(P[col]).astype(np.int16)  # NaN (no structure) compares False: counted as passing
        ok = viol <= max_v
        m &= ok if rule == "pass" else ~ok
    for name, (lo, hi) in ((k, (list(v) + [None, None])[:2]) for k, v in f.ranges.items()):
        if name not in RANGE_FIELDS:
            raise HTTPException(400, f"Unknown filter {name!r}")
        if name == "charge_ph74":
            col = getattr(idx, "charge_ph74", None)
            if col is None:
                raise HTTPException(400, "This data has no predicted net charge at pH 7.4; filter on 'charge' "
                                         "(the formal charge as stored) instead.")
        else:
            col = P[name]
        if lo is not None:  # compounds without a value (NaN) never pass
            m &= col >= lo
        if hi is not None:
            m &= col <= hi
    for flag in ("covalent", "pains"):
        mode = getattr(f, flag)
        if mode != "any":
            m &= P[flag] if mode == "only" else ~P[flag]
    if f.libraries:
        names = [lib for lib, _ in idx.libraries]
        unknown = [x for x in f.libraries if x not in names]
        if unknown:
            raise HTTPException(400, f"Unknown library: {unknown}")
        m &= idx.lib_matrix[:, [names.index(x) for x in f.libraries]].any(axis=1)
    if f.storage:
        sm = getattr(idx, "storage_matrix", None)
        if sm is None:
            raise HTTPException(400, "This data has no storage information, so it can't be filtered by availability.")
        codes = [c["code"] for c in idx.storage_classes]
        unknown = [c for c in f.storage if c not in codes]
        if unknown:
            raise HTTPException(400, f"Unknown storage class: {[str(c)[:40] for c in unknown[:5]]}")
        m &= sm[:, [codes.index(c) for c in dict.fromkeys(f.storage)]].any(axis=1)
    return m


# ---------------------------------------------------------------- API: request bodies and status
class StructureQuery(BaseModel):
    """A structure search: the query structure, its format, the result limit and optional filters."""
    structure: str = Field(..., description="SMILES, SMARTS, molfile or InChI")
    format: QueryFormat = "auto"
    limit: int = Field(100, ge=1, le=5000)
    filters: Filters | None = None


class ExactQuery(StructureQuery):
    """An exact-structure search; ignore_stereo matches on the InChIKey without its stereo layer."""
    ignore_stereo: bool = False


class SimilarityQuery(StructureQuery):
    """A similarity search: compounds with a Tanimoto similarity (Morgan fingerprints) of at least `threshold`."""
    threshold: float = Field(0.7, ge=0.0, le=1.0)


class SubstructureQuery(StructureQuery):
    """A substructure search; use_chirality makes stereocentres in the query count."""
    use_chirality: bool = False


@app.get("/api/status")
def status():
    """State of the app for the page: whether the index is ready or building, the data's size, libraries, storage
    classes and settings.
    """
    idx = STATE["index"]
    eng = STATE["engine"]
    return {
        "ready": idx is not None,
        "building": STATE["building"],
        "build_progress": STATE.get("build_progress") if STATE["building"] else None,
        "build_workers": worker_count(cfg),
        "last_build": {"seconds": idx.build_seconds, "cores": idx.build_workers} if idx and idx.build_seconds else None,
        "error": STATE["error"],
        "connected": eng is not None,
        "public": True,
        "version": __version__,
        "title": cfg.app_title,
        "config": {"table": cfg.table, "id_col": cfg.id_col, "struct_col": cfg.struct_col,
                   "struct_format": cfg.struct_format, "display_cols": cfg.display_cols},
        "table": cfg.table,
        "rows": idx.row_count if idx else None,
        "structures": len(idx.ids) if idx else None,
        "unparsable": len(idx.unparsable) if idx else None,
        "built_at": idx.built_at if idx else None,
        "fingerprint": f"Morgan r={cfg.fp_radius}, {cfg.fp_bits} bits",
        "libraries": [{"name": lib, "type": typ, "count": int(idx.lib_matrix[:, i].sum())}
                      for i, (lib, typ) in enumerate(idx.libraries)] if idx and getattr(idx, "libraries", None) else [],
        "storage": storage_status(idx),
        # how many compounds have a predicted net charge at pH 7.4 (None: the data has none, the net-charge
        # filter then uses the formal charge as stored)
        "charge_ph74": charge_ph74_count(idx),
    }


def charge_ph74_count(idx):
    """Number of compounds with a predicted net charge at pH 7.4, or None if the data has none."""
    import numpy as np
    arr = getattr(idx, "charge_ph74", None) if idx is not None else None
    return None if arr is None else int((~np.isnan(arr)).sum())


def storage_status(idx) -> list[dict]:
    """The storage classes with their descriptions, icons and compound counts, if the data has storage
    information."""
    from .storage import icon_url
    m = getattr(idx, "storage_matrix", None) if idx else None
    if m is None:
        return []
    return [{k: v for k, v in c.items() if k != "icon"} | {"icon_url": icon_url(c["icon"]), "count": int(m[:, i].sum())}
            for i, c in enumerate(idx.storage_classes)]


@app.get("/api/storage-icon/{name}", include_in_schema=False)
def storage_icon(name: str):
    """The icon of an added storage class, from the storage-icons folder of the data folder."""
    from .storage import ICON_DIR, ICON_NAME_RE, IMAGE_TYPES
    if not DATA_DIR or not ICON_NAME_RE.match(name):
        raise HTTPException(404, "No such icon.")
    path = Path(DATA_DIR) / ICON_DIR / name
    if not path.is_file():
        raise HTTPException(404, "No such icon.")
    # shown only as an image: no scripts, even if the file is opened directly
    return FileResponse(path, media_type=IMAGE_TYPES[path.suffix.lower()],
                        headers={"Cache-Control": "max-age=3600", "X-Content-Type-Options": "nosniff",
                                 "Content-Security-Policy": "default-src 'none'; style-src 'unsafe-inline'; sandbox"})


# --------------------------------------------------- ID search (also batch IDs, through the id_aliases table)
_ALIASES: dict = {}


def has_aliases(eng) -> bool:
    """Whether the database has an id_aliases(alias, id) table (checked once per connection)."""
    if eng not in _ALIASES:
        try:
            _ALIASES[eng] = inspect(eng).has_table("id_aliases")
        except Exception:
            _ALIASES[eng] = False
    return _ALIASES[eng]


# Closest analogues of an ID search: at most MAX_ANALOGUES per compound, for at most MAX_ANALOGUE_QUERIES
# compounds, and at most cfg.max_results cards in all (compounds plus analogues).
MAX_ANALOGUES = 50
MAX_ANALOGUE_QUERIES = 500


@app.get("/api/search/id")
def search_id(q_: str = Query(..., alias="q", min_length=1, max_length=MAX_ID_CHARS), partial: bool = False, limit: int = Query(100, ge=1, le=5000),
              filters: str | None = Query(None, description="Filters as JSON"),
              analogues: int = Query(0, ge=0, le=MAX_ANALOGUES, description="closest analogues per compound (0 = none)"),
              analogue_threshold: float = Query(0.0, ge=0.0, le=1.0, description="lowest Tanimoto similarity of an analogue")):
    """Look up compounds by ID (exact, or prefix match with partial=true). For long ID lists use POST: the
    whole list then travels in the request body, which proxies don't limit the way they limit addresses."""
    try:
        flt = Filters.model_validate_json(filters) if filters else None
    except Exception as e:
        raise HTTPException(400, f"Invalid filters: {e}")
    return lookup_ids(q_, partial, limit, flt, analogues, analogue_threshold)


class IdQuery(BaseModel):
    """An ID search: compound or batch IDs separated by commas, semicolons or new lines."""
    q: str = Field(..., min_length=1, max_length=MAX_ID_CHARS, description="the IDs, separated by commas, semicolons or new lines")
    partial: bool = Field(False, description="prefix match on the first ID")
    limit: int = Field(100, ge=1, le=5000)
    filters: Filters | None = None
    analogues: int = Field(0, ge=0, le=MAX_ANALOGUES, description="closest analogues per compound found (0 = none)")
    analogue_threshold: float = Field(0.0, ge=0.0, le=1.0, description="lowest Tanimoto similarity of an analogue")


@app.post("/api/search/id")
def search_id_post(body: IdQuery):
    """Look up compounds by ID, with the IDs in the request body: any number of IDs (the page uses this)."""
    return lookup_ids(body.q, body.partial, body.limit, body.filters, body.analogues, body.analogue_threshold)


_POS_BY_ID: dict = {}


def positions_by_id(idx) -> dict:
    """{compound ID as text: position in the index}, made once per loaded index."""
    if _POS_BY_ID.get("idx") is not idx:
        _POS_BY_ID["pos"] = {str(cid): p for p, cid in enumerate(idx.ids)}
        _POS_BY_ID["idx"] = idx
    return _POS_BY_ID["pos"]


def lookup_ids(q_: str, partial: bool, limit: int, flt, analogues: int = 0, analogue_threshold: float = 0.0):
    """Look up compounds by ID directly in the database (exact, or prefix match), then apply the filters.

    The result also lists, in the order given, the IDs that matched nothing in the collection ("not_found").
    With analogues > 0, each compound found is followed by its closest analogues (see closest_analogues), only
    those with a Tanimoto similarity of at least analogue_threshold.
    """
    t0 = time.time()
    eng = engine()
    col = q(eng, cfg.id_col)
    terms = [t.strip() for t in q_.replace(";", ",").replace("\n", ",").split(",") if t.strip()]
    with eng.connect() as conn:
        if partial:
            # % and _ in the text are matched as themselves; the result limit is applied after the filters
            like = terms[0].replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"
            sql = text(f"SELECT {col} FROM {q(eng, cfg.table)} WHERE CAST({col} AS TEXT) LIKE :p ESCAPE '\\' "
                       f"ORDER BY {col} LIMIT :n")
            found = [r[0] for r in conn.execute(sql, {"p": like, "n": PREFIX_CAP})]
            matched = {terms[0].casefold()} if found else set()
        else:
            sql = text(f"SELECT {col} FROM {q(eng, cfg.table)} WHERE {col} IN :ids").bindparams(
                bindparam("ids", expanding=True))
            found = []
            for i in range(0, len(terms), 900):  # in chunks: databases limit the values in one IN (...)
                found += [r[0] for r in conn.execute(sql, {"ids": terms[i:i + 900]})]
            # compared ignoring case, in case the database matched the IDs that way
            matched = {str(c).casefold() for c in found}
        if has_aliases(eng):  # e.g. batch IDs (made by chemsearch.build): they find their compound too
            if partial:
                extra = conn.execute(text("SELECT DISTINCT id, alias FROM id_aliases WHERE alias LIKE :p ESCAPE '\\' "
                                          "LIMIT :n"), {"p": like, "n": PREFIX_CAP}).all()
                if extra:
                    matched.add(terms[0].casefold())
            else:
                sql_a = text("SELECT DISTINCT id, alias FROM id_aliases WHERE alias IN :ids").bindparams(
                    bindparam("ids", expanding=True))
                extra = [r for i in range(0, len(terms), 900) for r in conn.execute(sql_a, {"ids": terms[i:i + 900]})]
                matched |= {str(r[1]).casefold() for r in extra}
            seen = {str(c) for c in found}
            found += [r[0] for r in extra if str(r[0]) not in seen and not seen.add(str(r[0]))]
    idx = index()
    pos_of = positions_by_id(idx)
    mask = filter_mask(flt)
    positions = [pos_of[str(c)] for c in found if str(c) in pos_of]
    before = len(positions)
    if mask is not None:
        positions = [p for p in positions if mask[p]]
    shown = positions[:limit]
    if analogues:
        with heavy_slot():
                res = with_analogues(idx, shown, analogues, mask, analogue_threshold, total=len(positions), t0=t0)
    else:
        res = build_hits([(p, None) for p in shown], total=len(positions), elapsed=time.time() - t0)
    res["before_filters"] = before if mask is not None else None
    # with Prefix match only the first text is searched for
    asked = terms[:1] if partial else terms
    res["not_found"] = list(dict.fromkeys(t for t in asked if t.casefold() not in matched))
    res["queried"] = len(dict.fromkeys(asked))
    missing_structure = [c for c in found if str(c) not in pos_of]
    if missing_structure:
        res["note"] = (res.get("note", "") + " " if res.get("note") else "") + \
            f"{len(missing_structure)} matching ID(s) have no parsable structure: {missing_structure[:10]}"
    return res


def closest_analogues(idx, p: int, k: int, mask, threshold: float = 0.0) -> list[tuple[int, float]]:
    """The k compounds most similar to the compound at index position p (Tanimoto on Morgan fingerprints),
    most similar first, as (position, similarity). The compound itself, compounds the filters remove (mask),
    compounds less similar than `threshold` and compounds with similarity 0 are left out; equal similarities
    keep index order."""
    import numpy as np
    sims = np.asarray(DataStructs.BulkTanimotoSimilarity(idx.fps[p], idx.fps))
    sims[p] = -1.0
    if mask is not None:
        sims[~mask] = -1.0
    if threshold > 0:
        sims[sims < threshold] = -1.0
    k = min(k, len(sims) - 1)
    if k <= 0:
        return []
    kth = -np.partition(-sims, k - 1)[k - 1]  # the k-th highest similarity
    top = np.nonzero(sims >= kth)[0]  # all compounds at least that similar, ties included
    top = top[np.lexsort((top, -sims[top]))][:k]  # most similar first, then index order
    return [(int(j), float(sims[j])) for j in top if sims[j] > 0]


def with_analogues(idx, positions: list[int], k: int, mask, threshold: float, total: int, t0: float) -> dict:
    """Result cards for an ID search with analogues: each compound found, followed by its k closest analogues.

    Every card gets "query" (the ID it belongs to) and "role" ("query" or "analogue"); analogues also "rank"
    (1 = most similar) and "score" (the Tanimoto similarity to their query); compounds "analogues" (how many were
    found, or None when none were looked up because of the limits).
    """
    # how many compounds get analogues: cards (compounds + their analogues) stay within cfg.max_results
    n_q = max(0, min(len(positions), MAX_ANALOGUE_QUERIES, (cfg.max_results - len(positions)) // k))
    rows, meta = [], []
    for n, p in enumerate(positions):
        near = closest_analogues(idx, p, k, mask, threshold) if n < n_q else None
        rows.append((p, None))
        meta.append({"query": idx.ids[p], "role": "query", "rank": None, "analogues": None if near is None else len(near)})
        for r, (j, sim) in enumerate(near or [], 1):
            rows.append((j, sim))
            meta.append({"query": idx.ids[p], "role": "analogue", "rank": r})
    res = build_hits(rows, total=len(rows), elapsed=time.time() - t0)
    for h, m in zip(res["hits"], meta):
        h.update(m)
    res["truncated"] = total > len(positions)
    res["total"] = total
    res["queries"] = len(positions)
    res["analogues_per_id"] = k
    res["analogue_threshold"] = threshold
    res["analogue_count"] = len(rows) - len(positions)
    if n_q == 0:
        res["note"] = (f"No analogues were looked up: the {len(positions)} compounds already fill the "
                       f"{cfg.max_results} cards that can be shown. Search fewer IDs to see their analogues.")
    elif n_q < len(positions):
        res["note"] = (f"Analogues were looked up for the first {n_q} of the {len(positions)} compounds "
                       f"(at most {MAX_ANALOGUE_QUERIES} compounds and {cfg.max_results} cards in all); "
                       "the others are shown without analogues.")
    return res


# ---------------------------------------------------------------- structure and property searches
@app.post("/api/search/exact")
def search_exact(body: ExactQuery):
    """Find compounds with exactly the query structure (same standard InChIKey, optionally ignoring stereochemistry)."""
    t0 = time.time()
    mol = parse_query(body.structure, body.format)
    k_full, k_flat = structure_keys(mol)
    idx = index()
    positions = (idx.flat_key if body.ignore_stereo else idx.full_key).get(k_flat if body.ignore_stereo else k_full, [])
    mask, before = filter_mask(body.filters), len(positions)
    if mask is not None:
        positions = [p for p in positions if mask[p]]
    return build_hits([(p, 1.0) for p in positions[: body.limit]], total=len(positions), elapsed=time.time() - t0) | {
        "query_key": k_flat if body.ignore_stereo else k_full, "before_filters": before if mask is not None else None}


@app.post("/api/search/similarity")
def search_similarity(body: SimilarityQuery):
    """Find compounds similar to the query (Tanimoto on Morgan fingerprints), most similar first."""
    t0 = time.time()
    mol = parse_query(body.structure, body.format)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=cfg.fp_radius, fpSize=cfg.fp_bits)
    try:
        qfp = gen.GetFingerprint(mol)
    except Exception:
        raise HTTPException(400, "A similarity search needs a complete structure (SMILES or molfile), not a SMARTS pattern.")
    idx = index()
    import numpy as np
    sims = np.asarray(DataStructs.BulkTanimotoSimilarity(qfp, idx.fps))
    keep = sims >= body.threshold
    before = int(keep.sum())
    mask = filter_mask(body.filters)
    if mask is not None:
        keep &= mask
    pos = np.nonzero(keep)[0]
    pos = pos[np.argsort(-sims[pos], kind="stable")]
    above = [(int(p), float(sims[p])) for p in pos]
    return build_hits(above[: body.limit], total=len(above), elapsed=time.time() - t0) | {
        "before_filters": before if mask is not None else None}


@app.post("/api/search/substructure")
@heavy
def search_substructure(body: SubstructureQuery):
    """Find compounds containing the query substructure, in index order, with the match highlighted.

    With filters, the library is searched in blocks until enough matches also pass the filters.
    """
    t0 = time.time()
    qmol = parse_query(body.structure, body.format, for_substructure=True)
    idx = index()
    limit = min(body.limit, cfg.max_results)
    params = Chem.SubstructMatchParameters()
    params.useChirality = body.use_chirality
    params.maxMatches = 1
    mask = filter_mask(body.filters)
    if mask is None:
        # Ask for one more than the limit so we can tell the user the list was truncated.
        matches = sorted(idx.lib.GetMatches(qmol, params, numThreads=-1, maxResults=limit + 1))
    else:
        # Filters can remove most matches, so go through the library in blocks (in order) until
        # enough matching compounds also pass the filters.
        matches, n, block = [], len(idx.ids), 50000
        for start in range(0, n, block):
            got = sorted(idx.lib.GetMatches(qmol, start, min(n, start + block), params, -1, block))
            matches += [p for p in got if mask[p]]
            if len(matches) > limit:
                break
    total = len(matches) if len(matches) <= limit else None
    res = build_hits([(p, None) for p in matches[:limit]], highlight=qmol, total=total, elapsed=time.time() - t0)
    if total is None:
        res["truncated"] = True
        res["total"] = f">{limit}"
    return res


class PropertiesQuery(BaseModel):
    """A search by filters alone (no structure query)."""
    filters: Filters
    limit: int = Field(100, ge=1, le=5000)


@app.post("/api/search/properties")
def search_properties(body: PropertiesQuery):
    """All compounds that pass the filters (no structure query), in database order."""
    import numpy as np
    t0 = time.time()
    mask = filter_mask(body.filters)
    if mask is None:
        raise HTTPException(400, "Set at least one filter.")
    pos = np.nonzero(mask)[0]
    return build_hits([(int(p), None) for p in pos[: body.limit]], total=int(len(pos)), elapsed=time.time() - t0)


# ------------------------------------------------- common core, R groups and pharmacophore (used by /api/mcs)
# Pharmacophore feature types, from RDKit's standard feature definitions (BaseFeatures.fdef).
FEATURE_FAMILIES = {"Donor": "donor", "Acceptor": "acceptor", "PosIonizable": "positive",
                    "NegIonizable": "negative", "Aromatic": "aromatic",
                    "Hydrophobe": "hydrophobic", "LumpedHydrophobe": "hydrophobic"}
_HALOGEN = Chem.MolFromSmarts("[Cl,Br,I]")  # hydrophobic in most pharmacophore schemes; not in BaseFeatures
_feature_factory = None


def compound_features(mol) -> list:
    """[(family, atom indices)] for one compound."""
    global _feature_factory
    if _feature_factory is None:
        import os
        from rdkit import RDConfig
        from rdkit.Chem import ChemicalFeatures
        _feature_factory = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
    feats = [(FEATURE_FAMILIES[f.GetFamily()], tuple(f.GetAtomIds()))
             for f in _feature_factory.GetFeaturesForMol(mol) if f.GetFamily() in FEATURE_FAMILIES]
    feats += [("hydrophobic", m) for m in mol.GetSubstructMatches(_HALOGEN)]
    return feats


def core_depiction(ref, qm, aligned: list, w: int = 460, h: int = 340) -> dict:
    """Draw the MCS on its own, in the cards' orientation, with an R vector on every core atom where at
    least one compound carries a heavy-atom substituent (ring fusions included), counted per position.

    ref: the reference compound with the shared 2D layout; aligned: [(compound, [(ref atom, compound atom)])]."""
    import math
    from rdkit import Geometry

    from collections import defaultdict, deque

    core = list(ref.GetSubstructMatch(qm))      # query atom i -> reference atom core[i]
    core_set = set(core)
    counts = {r: 0 for r in core}
    used = 0
    core_feat = defaultdict(int)       # (family, frozenset of ref atoms) -> compounds having it
    pos_feat = defaultdict(list)       # (ref atom of the R position, family) -> [bonds from the core, per compound]
    for m, pairs in aligned:
        to_ref = {x: r for r, x in pairs}
        if not set(to_ref.values()) <= core_set:  # mapped onto a different copy of the MCS in ref: skip
            continue
        used += 1
        for x, r in to_ref.items():
            if any(n.GetIdx() not in to_ref and n.GetAtomicNum() > 1 for n in m.GetAtomWithIdx(x).GetNeighbors()):
                counts[r] += 1

        # Which R position does each substituent atom hang off, and how many bonds from the core is it?
        # (Breadth-first from all attachment points at once; a ring bridging two positions is split between them.)
        attach, dist, queue = {}, {}, deque()
        for x, r in to_ref.items():
            for n in m.GetAtomWithIdx(x).GetNeighbors():
                j = n.GetIdx()
                if j not in to_ref and n.GetAtomicNum() > 1 and j not in attach:
                    attach[j], dist[j] = r, 1
                    queue.append(j)
        while queue:
            i = queue.popleft()
            for n in m.GetAtomWithIdx(i).GetNeighbors():
                j = n.GetIdx()
                if j not in to_ref and n.GetAtomicNum() > 1 and j not in attach:
                    attach[j], dist[j] = attach[i], dist[i] + 1
                    queue.append(j)
        seen_core, seen_pos = set(), {}
        for fam, ids in compound_features(m):
            outside = [i for i in ids if i not in to_ref]
            if not outside:  # feature made of core atoms only
                seen_core.add((fam, frozenset(to_ref[i] for i in ids)))
                continue
            placed_ids = [i for i in outside if i in attach]
            if not placed_ids:
                continue
            rs = [attach[i] for i in placed_ids]
            r = max(set(rs), key=rs.count)
            d_ = min(dist[i] for i in placed_ids)
            seen_pos[(r, fam)] = min(d_, seen_pos.get((r, fam), d_))
        for key in seen_core:  # count each feature once per compound
            core_feat[key] += 1
        for key, d_ in seen_pos.items():
            pos_feat[key].append(d_)

    conf = ref.GetConformer()
    pos = {r: (conf.GetAtomPosition(r).x, conf.GetAtomPosition(r).y) for r in core}

    # Build the core as a molecule of its own, keeping the reference coordinates.
    rw = Chem.RWMol()
    new = {}
    for r in core:
        a = ref.GetAtomWithIdx(r)
        na = Chem.Atom(a.GetAtomicNum())
        na.SetFormalCharge(a.GetFormalCharge())
        na.SetIsAromatic(a.GetIsAromatic())
        if a.GetAtomicNum() != 6:
            # Heteroatoms get explicit H so NH/OH are drawn right: the reference's H plus its substituents
            # there, minus one if an R vector takes that valence. Carbons' H aren't drawn; RDKit works them out.
            na.SetNoImplicit(True)
            outside = sum(1 for n in a.GetNeighbors() if n.GetIdx() not in core_set and n.GetAtomicNum() > 1)
            na.SetNumExplicitHs(max(0, a.GetTotalNumHs() + outside - (1 if counts[r] else 0)))
        new[r] = rw.AddAtom(na)
    for qb in qm.GetBonds():
        r1, r2 = core[qb.GetBeginAtomIdx()], core[qb.GetEndAtomIdx()]
        b = ref.GetBondBetweenAtoms(r1, r2)
        rw.AddBond(new[r1], new[r2], b.GetBondType())
        rw.GetBondBetweenAtoms(new[r1], new[r2]).SetIsAromatic(b.GetIsAromatic())

    # Place each R vector: prefer the direction the substituent takes in the reference compound (so it
    # matches the cards), else point away from the core; rotate in steps until it clears the other atoms
    # and vectors. A chain atom's vector is never in line with its core bond (RDKit would label the C).
    BOND = 1.5
    cx = sum(p[0] for p in pos.values()) / len(pos)
    cy = sum(p[1] for p in pos.values()) / len(pos)
    unit = lambda dx, dy: (dx / (math.hypot(dx, dy) or 1), dy / (math.hypot(dx, dy) or 1))
    rot = lambda v, deg: (v[0] * math.cos(math.radians(deg)) - v[1] * math.sin(math.radians(deg)),
                          v[0] * math.sin(math.radians(deg)) + v[1] * math.cos(math.radians(deg)))
    placed = []  # (ref atom, x, y)
    for r in sorted((r for r in core if counts[r]), key=lambda r: -counts[r]):
        px, py = pos[r]
        a = ref.GetAtomWithIdx(r)
        core_nb = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() in core_set]
        out_nb = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in core_set]
        if out_nb:
            vs = [unit(conf.GetAtomPosition(n).x - px, conf.GetAtomPosition(n).y - py) for n in out_nb]
            base = unit(sum(v[0] for v in vs), sum(v[1] for v in vs))
        else:
            vs = [unit(pos[n][0] - px, pos[n][1] - py) for n in core_nb]
            base = unit(-sum(v[0] for v in vs), -sum(v[1] for v in vs)) if vs else unit(px - cx, py - cy)
            if math.hypot(*base) < 1e-6:
                base = unit(px - cx, py - cy)
        if len(core_nb) == 1:  # chain atom: bend 60 degrees off the straight line, towards the outside
            bond_dir = unit(px - pos[core_nb[0]][0], py - pos[core_nb[0]][1])
            options = [rot(bond_dir, 60), rot(bond_dir, -60)]
            base = max(options, key=lambda v: (px + v[0] - cx) ** 2 + (py + v[1] - cy) ** 2)
        others = [p for rr, p in pos.items() if rr != r] + [(x, y) for _, x, y in placed]

        def clearance(v):
            """How free the R vector in direction v is: its distance to the nearest other atom or vector (larger is
            better).
            """
            ex, ey = px + BOND * v[0], py + BOND * v[1]
            mx, my = px + 0.5 * BOND * v[0], py + 0.5 * BOND * v[1]
            return min([math.dist((ex, ey), o) for o in others] + [1.4 * math.dist((mx, my), o) for o in others] or [9])

        best = None
        for deg in (0, 20, -20, 40, -40, 60, -60, 80, -80, 100, -100):
            v = rot(base, deg)
            if len(core_nb) == 1:
                bd = unit(px - pos[core_nb[0]][0], py - pos[core_nb[0]][1])
                if v[0] * bd[0] + v[1] * bd[1] > 0.96:  # within ~15 degrees of straight on
                    continue
            c = clearance(v)
            if c >= 1.25:
                best = v
                break
            if best is None or c > clearance(best):
                best = v
        placed.append((r, px + BOND * best[0], py + BOND * best[1]))

    # Number R1, R2, ... clockwise from 12 o'clock around the core.
    placed.sort(key=lambda t: math.atan2(t[1] - cx, t[2] - cy) % (2 * math.pi))
    positions, r_atoms = [], []
    for k, (r, x, y) in enumerate(placed, 1):
        dummy = Chem.Atom(0)
        dummy.SetProp("atomLabel", f"R<sub>{k}</sub>")
        di = rw.AddAtom(dummy)
        rw.AddBond(new[r], di, Chem.BondType.SINGLE)
        r_atoms.append(di)
        positions.append({"label": f"R{k}", "count": counts[r], "_r": r,
                          "element": ref.GetAtomWithIdx(r).GetSymbol(),
                          "in_ring": ref.GetAtomWithIdx(r).IsInRing()})
    m = rw.GetMol()
    c = Chem.Conformer(m.GetNumAtoms())
    for r in core:
        c.SetAtomPosition(new[r], Geometry.Point3D(pos[r][0], pos[r][1], 0))
    for di, (_, x, y) in zip(r_atoms, placed):
        c.SetAtomPosition(di, Geometry.Point3D(x, y, 0))
    m.AddConformer(c, assignId=True)
    try:
        Chem.SanitizeMol(m)
        kekulize = True
    except Exception:  # e.g. a partial aromatic ring when "whole rings" is off: draw it as aromatic
        m.UpdatePropertyCache(strict=False)
        kekulize = False
    dm = rdMolDraw2D.PrepareMolForDrawing(m, kekulize=kekulize, addChiralHs=False)
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    o = d.drawOptions()
    o.clearBackground = False
    o.prepareMolsBeforeDrawing = False
    o.setHighlightColour(MCS_COLOUR)
    o.minFontSize = 13
    o.updateAtomPalette({0: (0.06, 0.43, 0.39)})  # R labels in the app's dark teal
    o.padding = 0.16  # leave room around the core for the pharmacophore markers
    core_atoms = [new[r] for r in core]
    core_bonds = [b.GetIdx() for b in dm.GetBonds() if b.GetBeginAtom().GetAtomicNum() and b.GetEndAtom().GetAtomicNum()]
    d.DrawMolecule(dm, highlightAtoms=core_atoms, highlightBonds=core_bonds)

    # Pharmacophore summary, with the pixel positions the page needs to draw markers on this picture.
    px = lambda i: (round(d.GetDrawCoords(i).x, 1), round(d.GetDrawCoords(i).y, 1))
    core_index = {r: i for i, r in enumerate(core)}
    for p_, di in zip(positions, r_atoms):
        r = p_.pop("_r")
        p_["px"], p_["attach_px"] = px(di), px(new[r])
        feats = []
        for fam in ("donor", "acceptor", "positive", "negative", "aromatic", "hydrophobic"):
            ds = sorted(pos_feat.get((r, fam), []))
            if ds:
                feats.append({"family": fam, "n": len(ds), "frac": round(len(ds) / counts[r], 3),
                              "bonds": ds[len(ds) // 2]})  # median distance from the core, in bonds
        p_["features"] = feats
    # On the core, single-atom "hydrophobe" carbons just mirror the substitution pattern, and a hydrophobic
    # ring that is also aromatic is already shown as aromatic: keep only the informative features.
    aromatic_rings = {atoms for (fam, atoms) in core_feat if fam == "aromatic"}
    core_features = [{"family": fam, "atoms": sorted(core_index[r] for r in atoms), "n": n,
                      "frac": round(n / used, 3) if used else 0}
                     for (fam, atoms), n in core_feat.items()
                     if not (fam == "hydrophobic" and (len(atoms) == 1 or atoms in aromatic_rings))]
    core_px = [px(new[r]) for r in core]
    d.FinishDrawing()
    return {"svg": d.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>\n", ""),
            "positions": positions, "compounds": used, "width": w, "height": h,
            "core_px": core_px, "core_features": core_features}


# --------------------------------------------------------------- drawings for result cards scrolled into view
class DrawBody(BaseModel):
    """Structures to draw for result cards, optionally with a substructure query to highlight."""
    smiles: list[str] = Field(..., min_length=1, max_length=200)
    query: str | None = Field(None, description="substructure query whose match is highlighted, as sent to the search")
    format: QueryFormat = "auto"


@app.post("/api/draw")
def draw(body: DrawBody):
    """Drawings for result cards that were sent without one (results beyond the first DRAW_FIRST), in order."""
    highlight = None
    if body.query:
        try:
            highlight = parse_query(body.query, body.format, for_substructure=True)
        except HTTPException:
            highlight = None
    return {"svgs": [svg(smi, highlight) for smi in body.smiles]}


# ---------------------------------------------------------------- maximum common substructure
class MCSBody(BaseModel):
    """The result structures to find the maximum common substructure (MCS) of, and how to find it."""
    smiles: list[str] = Field(..., min_length=1, max_length=1000,
                              description="Structures of the results, in display order (up to 1000)")
    threshold: float = Field(1.0, ge=0.1, le=1.0, description="Share of the compounds that must contain the MCS")
    complete_rings: bool = Field(True, description="Ring atoms only match ring atoms, and rings are never split")
    timeout: int | None = Field(None, ge=1, le=300, description="Seconds; at most CHEM_MCS_TIMEOUT (the default)")


@app.post("/api/mcs")
@heavy
def find_mcs(body: MCSBody):
    """Find the maximum common substructure of a set of compounds, lay it out once, and return every
    compound redrawn with its MCS atoms in the same positions (same orientation) and highlighted."""
    t0 = time.time()
    mols = [small_mol(s) for s in body.smiles]
    valid = [m for m in mols if m is not None]
    if len(valid) < 2:
        raise HTTPException(400, "A common substructure needs at least two readable structures")

    p = rdFMCS.MCSParameters()
    p.Timeout = min(body.timeout or cfg.mcs_timeout, cfg.mcs_timeout)
    p.Threshold = body.threshold
    for c in (p.AtomCompareParameters, p.BondCompareParameters):
        c.RingMatchesRingOnly = body.complete_rings
        c.CompleteRingsOnly = body.complete_rings
    res = rdFMCS.FindMCS(valid, p)
    base = {"timed_out": bool(res.canceled), "total": len(mols), "elapsed_ms": 0.0}
    qm = Chem.MolFromSmarts(res.smartsString) if res.numAtoms else None
    if qm is None:
        base["elapsed_ms"] = round((time.time() - t0) * 1000, 1)
        return {**base, "found": False}

    # One shared layout for the MCS: taken from the first compound that contains it, drawn with
    # RDKit's own layout engine (CoordGen occasionally misplaces fused ring systems when aligning).
    ref = Chem.Mol(next(m for m in valid if m.HasSubstructMatch(qm)))
    rdDepictor.Compute2DCoords(ref)
    ref_bonds = {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in ref.GetBonds()}
    cp = rdDepictor.ConstrainedDepictionParams()
    cp.acceptFailure = True
    cp.forceRDKit = True

    out, contained, aligned_n = [], 0, 0
    aligned_mols = []  # (compound with aligned coordinates, [(reference atom, compound atom)])
    for m in mols:
        if m is None:
            out.append({"svg": "", "contains": False, "aligned": False})
            continue
        if not m.HasSubstructMatch(qm):  # possible when threshold < 1
            out.append({"svg": svg_mol(m), "contains": False, "aligned": False})
            continue
        contained += 1
        m = Chem.Mol(m)
        try:
            pairs = rdDepictor.GenerateDepictionMatching2DStructure(m, ref, -1, qm, cp)
        except Exception:
            pairs = ()
        if pairs:
            # Highlight exactly the atoms used for the alignment. A compound can contain the MCS more
            # than once (e.g. carbazole holds two indoles); a fresh substructure match might pick the other copy.
            aligned_n += 1
            aligned_mols.append((m, pairs))
            to_ref = {x: r for r, x in pairs}  # this compound's atom -> reference atom
            atoms = list(to_ref)
            bonds = [b.GetIdx() for b in m.GetBonds()
                     if b.GetBeginAtomIdx() in to_ref and b.GetEndAtomIdx() in to_ref
                     and frozenset((to_ref[b.GetBeginAtomIdx()], to_ref[b.GetEndAtomIdx()])) in ref_bonds]
        else:  # alignment failed: still highlight, in the compound's own layout
            rdDepictor.Compute2DCoords(m)
            match = m.GetSubstructMatch(qm)
            atoms = list(match)
            bonds = [m.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]).GetIdx()
                     for b in qm.GetBonds()]
        out.append({"svg": svg_mol(m, atoms, bonds), "contains": True, "aligned": bool(pairs)})

    try:
        core = core_depiction(ref, qm, aligned_mols)
    except Exception as e:  # never lose the aligned cards because the core picture failed
        log.warning("core depiction failed: %s", e)
        core = None
    return {**base, "found": True, "smarts": res.smartsString, "num_atoms": res.numAtoms,
            "num_bonds": res.numBonds, "contained": contained, "aligned": aligned_n,
            "elapsed_ms": round((time.time() - t0) * 1000, 1), "results": out, "core": core}


# ---------------------------------------------------------------- clustering of the results
class ClusterBody(BaseModel):
    """The result compounds to cluster (by ID, in the order shown) and the similarity that puts two in one cluster."""
    ids: list[str] = Field(..., min_length=1, max_length=5000)
    threshold: float = Field(0.6, ge=0.2, le=0.95, description="Tanimoto similarity (Morgan fingerprints) for neighbours")


def butina(fps: list, threshold: float, keep: int = 256) -> list[list[int]]:
    """Taylor-Butina clustering of fingerprints; returns clusters as lists of positions in fps, centre first.

    Two compounds are neighbours when their Tanimoto similarity is at least `threshold`. The compound with the
    most neighbours not yet in a cluster becomes a centre, and it and those neighbours form a cluster; repeated
    until every compound is in one. Ties go to the earlier compound (e.g. the more similar one in a similarity search).
    Same clusters as RDKit's Butina.ClusterData, apart from that tie rule.

    The similarities are computed with matrix products on the fingerprint bits, a block of rows at a time, so
    5,000 compounds take about a second and under 100 MB: neighbour lists are kept only for compounds with at
    most `keep` neighbours; the others are looked up again if they become a centre.
    """
    import numpy as np
    n = len(fps)
    bits = np.zeros((n, fps[0].GetNumBits()), dtype=np.float32)
    for i, fp in enumerate(fps):
        bits[i, list(fp.GetOnBits())] = 1
    on = bits.sum(axis=1, dtype=np.float64)

    def similar(rows):
        """Rows x n array: whether compound rows[k] and compound j are neighbours (Tanimoto >= threshold)."""
        common = (bits[rows] @ bits.T).astype(np.float64)
        union = on[rows, None] + on[None, :] - common
        union[union == 0] = np.inf  # two empty fingerprints: similarity 0
        np.divide(common, union, out=common)
        near = common >= threshold
        near[np.arange(len(rows)), rows] = True  # every compound is its own neighbour
        return near

    # 1. the number of neighbours of every compound (and the short neighbour lists)
    counts = np.zeros(n, dtype=np.int64)
    nbrs = {}
    for first in range(0, n, 256):
        rows = np.arange(first, min(n, first + 256))
        near = similar(rows)
        counts[rows] = near.sum(axis=1)
        for k, i in enumerate(rows.tolist()):
            if counts[i] <= keep:
                nbrs[i] = np.nonzero(near[k])[0]
    # 2. centres in order of neighbour count; each takes its neighbours that are not in a cluster yet
    taken = np.zeros(n, dtype=bool)
    clusters = []
    for c in sorted(range(n), key=lambda i: (-counts[i], i)):
        if taken[c]:
            continue
        nb = nbrs[c] if c in nbrs else np.nonzero(similar(np.array([c]))[0])[0]
        members = [c] + [j for j in nb[~taken[nb]].tolist() if j != c]
        taken[members] = True
        clusters.append(members)
    # number them by size, largest first (stable: equal sizes keep the order they were made in)
    clusters.sort(key=len, reverse=True)
    return clusters


@app.post("/api/cluster")
@heavy
def cluster(body: ClusterBody):
    """Cluster the result compounds (Taylor-Butina on Morgan fingerprints) and name each cluster's representative.

    The representative is the cluster's centre: the compound with the most neighbours among the results.
    Clusters are numbered from 1, largest first.
    """
    t0 = time.time()
    idx = index()
    pos_of = positions_by_id(idx)
    ids = list(dict.fromkeys(body.ids))
    known = [i for i in ids if i in pos_of]
    if not known:
        raise HTTPException(400, "None of these IDs is in the collection.")
    groups = butina([idx.fps[pos_of[i]] for i in known], body.threshold)
    clusters = [{"cluster": k + 1, "size": len(g), "representative": known[g[0]], "members": [known[j] for j in g]}
                for k, g in enumerate(groups)]
    return {"clusters": clusters, "threshold": body.threshold, "n_clusters": len(clusters),
            "singletons": sum(1 for c in clusters if c["size"] == 1),
            "unknown": [i for i in ids if i not in pos_of], "elapsed_ms": round((time.time() - t0) * 1000, 1)}


# ---------------------------------------------------------------- other endpoints and the pages
@app.get("/api/depict")
def depict(smiles: str = Query(..., max_length=MAX_SMILES_CHARS), w: int = Query(300, ge=50, le=2000),
           h: int = Query(220, ge=50, le=2000)):
    """Draw a SMILES as an SVG image (w x h pixels)."""
    s = svg(smiles, w=w, h=h)
    if not s:
        raise HTTPException(400, "Invalid SMILES")
    return Response(s, media_type="image/svg+xml")


@app.get("/api/convert")
def convert(structure: str = Query(..., max_length=MAX_STRUCT_CHARS)):
    """Convert any accepted input to canonical SMILES (used by the UI to sync the editor)."""
    mol = parse_query(structure, "auto")
    return {"smiles": Chem.MolToSmiles(mol)}


@app.get("/")
def home():
    """The search page."""
    # no-cache: the browser always checks for a newer page, so an update is never hidden by an old copy
    return FileResponse(STATIC / "index.html", headers={"Cache-Control": "no-cache"})


@app.get("/favicon.ico", include_in_schema=False)
def favicon():
    """Browsers ask for /favicon.ico by themselves (the pages also link static/favicon.svg)."""
    return FileResponse(STATIC / "favicon.ico", media_type="image/x-icon", headers={"Cache-Control": "max-age=86400"})


@app.get("/help")
def help_page():
    """How to use the site: the searches, filters, results, common core and pharmacophore."""
    return FileResponse(STATIC / "help.html", headers={"Cache-Control": "no-cache"})
