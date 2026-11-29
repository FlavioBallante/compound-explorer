"""In-memory chemistry index built from the compounds table of the data folder (compounds.db).

SQL databases cannot do substructure or similarity search themselves, so on startup every
structure is read once, parsed with RDKit and turned into:
  * Morgan fingerprints        -> Tanimoto similarity search
  * an RDKit SubstructLibrary  -> fast, screened, multithreaded substructure search
  * InChIKeys                  -> exact-structure lookup (with or without stereo)
The result is cached on disk and only rebuilt when the row count or config changes.

Run `python -m chemsearch.index` to (re)build the cache from the command line.
"""
from __future__ import annotations

import hashlib
import logging
import os
import pickle
import time
from collections import defaultdict
from dataclasses import dataclass, field

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdSubstructLibrary
from sqlalchemy import create_engine, text
from sqlalchemy.engine import Engine

from .config import Config
from .props import FIELDS
from .props import compute as compute_props

import numpy as np

# ---------------------------------------------------------------- calculated properties
# Properties of a compound whose descriptors could not be calculated: NaN fails every range filter.
MISSING = tuple(float("nan") if t.startswith("float") else (False if t == "bool" else -1) for _, t in FIELDS)


def props_arrays(rows: list) -> dict:
    """[(values in FIELDS order)] -> {field: numpy array}"""
    cols = list(zip(*rows)) if rows else [()] * len(FIELDS)
    return {name: np.asarray(col, dtype=dt) for (name, dt), col in zip(FIELDS, cols)}

RDLogger.DisableLog("rdApp.*")
log = logging.getLogger("chemsearch")


# ---------------------------------------------------------------- structures and keys
def parse_structure(value, fmt: str):
    """Parse a stored structure (SMILES, molfile or InChI, as fmt says) into an RDKit molecule; None if empty or
    unreadable.
    """
    if value is None:
        return None
    if isinstance(value, (bytes, bytearray)):
        value = value.decode("utf-8", "replace")
    value = str(value)
    if not value.strip():
        return None
    if fmt == "molblock":
        # Don't strip: the first three molfile lines are positional (often a blank title line).
        return Chem.MolFromMolBlock(value.rstrip())
    value = value.strip()
    if fmt == "smiles":
        return Chem.MolFromSmiles(value)
    if fmt == "inchi":
        return Chem.MolFromInchi(value)
    raise ValueError(fmt)


def structure_keys(mol) -> tuple[str, str]:
    """(full key, stereo-insensitive key). InChIKey when possible, canonical SMILES otherwise."""
    try:
        ik = Chem.MolToInchiKey(mol)
    except Exception:
        ik = ""
    if ik:
        return ik, ik[:14]
    smi = Chem.MolToSmiles(mol)
    flat = Chem.MolToSmiles(mol, isomericSmiles=False)
    return "SMI:" + smi, "SMI:" + flat


# ---------------------------------------------------------------- the index
@dataclass
class ChemIndex:
    """The search index: every readable structure with its fingerprints, keys, properties, libraries and storage.

    Positions in the lists and arrays are index rows; `ids` maps a row to its compound ID. Pickled to the cache
    folder between starts (fingerprints as bytes).
    """
    signature: str
    row_count: int
    ids: list = field(default_factory=list)          # DB primary keys, position = index row
    smiles: list[str] = field(default_factory=list)  # canonical SMILES (for depiction)
    fps: list = field(default_factory=list)          # Morgan ExplicitBitVects
    lib_bytes: bytes = b""                           # serialized SubstructLibrary
    full_key: dict = field(default_factory=dict)     # key -> [row positions]
    flat_key: dict = field(default_factory=dict)
    unparsable: list = field(default_factory=list)   # ids whose structure RDKit could not read
    built_at: float = 0.0
    build_seconds: float = 0.0
    build_workers: int = 1
    props: dict = field(default_factory=dict)        # property name -> numpy array (position = index row)
    pains: list = field(default_factory=list)        # PAINS pattern names per row ("" = none), "; "-joined
    covalent: list = field(default_factory=list)     # covalent group names per row ("" = none), "; "-joined
    libraries: list = field(default_factory=list)    # [(library, type)] columns of lib_matrix
    lib_matrix: object = None                        # numpy bool [rows x libraries]: compound is in library
    data_stamp: object = None                        # (size, mtime) of a SQLite data file, to notice changes
    storage_matrix: object = None                    # numpy bool [rows x storage classes] (storage_classes), or None
    storage_classes: object = None                   # the storage classes of the data (see storage.py), or None
    charge_ph74: object = None                       # numpy float [rows]: predicted net charge at pH 7.4 (NaN = none), or None
    _lib: object = None

    @property
    def lib(self):
        """The RDKit SubstructLibrary for substructure search, rebuilt from its serialised bytes on first use."""
        if self._lib is None:
            self._lib = rdSubstructLibrary.SubstructLibrary(self.lib_bytes)
        return self._lib

    def __getstate__(self):
        """Pickle support: store fingerprints as bytes and leave out the (re-creatable) SubstructLibrary."""
        d = self.__dict__.copy()
        d["_lib"] = None
        d["fps"] = [fp.ToBinary() for fp in self.fps]
        return d

    def __setstate__(self, d):
        """Pickle support: turn the stored fingerprint bytes back into bit vectors."""
        d["fps"] = [DataStructs.ExplicitBitVect(b) for b in d["fps"]]
        self.__dict__.update(d)


# ---------------------------------------------------------------- database helpers
def q(engine: Engine, name: str) -> str:
    """Quote a table or column name for this database's SQL dialect."""
    return engine.dialect.identifier_preparer.quote(name)


def count_rows(engine: Engine, cfg: Config) -> int:
    """Number of rows in the compounds table."""
    with engine.connect() as conn:
        return conn.execute(text(f"SELECT COUNT(*) FROM {q(engine, cfg.table)}")).scalar_one()


# ---------------------------------------------------------------- per-compound work
# Everything expensive (parsing, InChIKeys, fingerprints) happens in _process_chunk, which runs
# either in this process or in worker processes. Both paths use the same code, so they give
# identical indexes; only the assembly step below runs in the main process.
_WORKER = None
CHUNK = 2000             # rows per task sent to a worker
PARALLEL_MIN_ROWS = 20000  # below this, starting worker processes costs more than it saves


def _worker_init(fmt: str, radius: int, bits: int) -> None:
    """Set up a process (worker or this one) for _process_chunk: structure format, fingerprint generators."""
    global _WORKER
    RDLogger.DisableLog("rdApp.*")
    _WORKER = (fmt, rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits),
               rdSubstructLibrary.PatternHolder())


def _process_chunk(rows: list) -> list:
    """[(id, value)] -> [(id, None) | (id, (smiles, morgan_fp, pattern_fp, full_key, flat_key, props))]"""
    fmt, gen, pattern = _WORKER
    out = []
    for cid, value in rows:
        try:
            mol = parse_structure(value, fmt)
        except Exception:
            mol = None
        if mol is None or mol.GetNumAtoms() == 0:
            out.append((cid, None))
            continue
        k_full, k_flat = structure_keys(mol)
        pfp = pattern.MakeFingerprint(mol)
        try:
            props = compute_props(mol, pfp)
        except Exception:  # an exotic structure some descriptor can't handle: no properties, still searchable
            props = None
        out.append((cid, (Chem.MolToSmiles(mol), gen.GetFingerprint(mol).ToBinary(),
                          pfp.ToBinary(), k_full, k_flat, props)))
    return out


def _row_chunks(engine: Engine, cfg: Config):
    """Stream (id, structure) rows from the database in chunks of CHUNK rows."""
    sql = text(f"SELECT {q(engine, cfg.id_col)}, {q(engine, cfg.struct_col)} FROM {q(engine, cfg.table)}")
    with engine.connect().execution_options(stream_results=True, yield_per=5000) as conn:
        batch = []
        for cid, value in conn.execute(sql):
            batch.append((cid, value))
            if len(batch) >= CHUNK:
                yield batch
                batch = []
        if batch:
            yield batch


def _results_serial(engine: Engine, cfg: Config):
    """Process all rows in this process, chunk by chunk (small data, or when worker processes can't start)."""
    _worker_init(cfg.struct_format, cfg.fp_radius, cfg.fp_bits)
    for chunk in _row_chunks(engine, cfg):
        yield _process_chunk(chunk)


def _results_parallel(engine: Engine, cfg: Config, workers: int):
    """Results in database order, with a bounded number of chunks in flight (keeps memory flat)."""
    from collections import deque
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp

    # "spawn" works the same on Windows, macOS and Linux, and is safe from inside the web
    # server's threads (forking a threaded process can deadlock).
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn"),
                             initializer=_worker_init,
                             initargs=(cfg.struct_format, cfg.fp_radius, cfg.fp_bits)) as pool:
        pending = deque()
        for chunk in _row_chunks(engine, cfg):
            pending.append(pool.submit(_process_chunk, chunk))
            if len(pending) >= workers * 3:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


# ---------------------------------------------------------------- building the index
def worker_count(cfg: Config) -> int:
    """How many CPU cores to use for building the index (CHEM_WORKERS; 0 means all cores)."""
    cores = os.cpu_count() or 1
    return max(1, min(cfg.workers, cores) if cfg.workers > 0 else cores)


def build_index(engine: Engine, cfg: Config, progress=None) -> ChemIndex:
    """Read every structure and build the search index. progress(done, total) is called as it goes."""
    t0 = time.time()
    total = count_rows(engine, cfg)
    workers = worker_count(cfg)
    if total < PARALLEL_MIN_ROWS:
        workers = 1
    log.info("building index for %d rows using %d core(s)", total, workers)

    def assemble(results) -> ChemIndex:
        """Collect the processed chunks, in database order, into a ChemIndex (runs in the main process)."""
        molholder = rdSubstructLibrary.CachedTrustedSmilesMolHolder()
        fpholder = rdSubstructLibrary.PatternHolder()
        idx = ChemIndex(signature=cfg.signature(), row_count=0)
        full, flat = defaultdict(list), defaultdict(list)
        vals, pains, cov = [], [], []
        n, last_log = 0, time.time()
        for chunk in results:
            for cid, res in chunk:
                n += 1
                if res is None:
                    idx.unparsable.append(cid)
                    continue
                smi, fp, pfp, k_full, k_flat, props = res
                if props is None:
                    vals.append(MISSING)
                    pains.append("")
                    cov.append("")
                else:
                    vals.append(props[0])
                    pains.append("; ".join(props[1]))
                    cov.append("; ".join(props[2]))
                pos = len(idx.ids)
                idx.ids.append(cid)
                idx.smiles.append(smi)
                idx.fps.append(DataStructs.ExplicitBitVect(fp))
                molholder.AddSmiles(smi)
                fpholder.AddFingerprint(DataStructs.ExplicitBitVect(pfp))
                full[k_full].append(pos)
                flat[k_flat].append(pos)
            if progress:
                progress(n, max(total, n))
            if time.time() - last_log > 10:
                log.info("indexed %d of %d rows (%.0fs)", n, total, time.time() - t0)
                last_log = time.time()
        lib = rdSubstructLibrary.SubstructLibrary(molholder, fpholder)
        idx.row_count = n
        idx.full_key, idx.flat_key = dict(full), dict(flat)
        idx.props = props_arrays(vals)
        idx.pains, idx.covalent = pains, cov
        idx.lib_bytes = lib.Serialize()
        idx._lib = lib
        idx.built_at = time.time()
        return idx

    if workers > 1:
        try:
            idx = assemble(_results_parallel(engine, cfg, workers))
        except Exception as e:  # e.g. a locked-down machine that won't start subprocesses
            log.warning("parallel build failed (%s: %s); building on a single core instead", type(e).__name__, e)
            workers = 1
            idx = assemble(_results_serial(engine, cfg))
    else:
        idx = assemble(_results_serial(engine, cfg))
    attach_libraries(engine, idx)
    idx.data_stamp = data_stamp(cfg)
    idx.build_seconds = round(time.time() - t0, 1)
    idx.build_workers = workers
    log.info("index built: %d structures, %d unparsable, %.1fs on %d core(s)",
             len(idx.ids), len(idx.unparsable), time.time() - t0, workers)
    return idx


# ---------------------------------------------------------------- library membership
def attach_libraries(engine: Engine, idx: ChemIndex) -> None:
    """Library membership from a compound_libraries(id, library, type) table, if the data has one
    (made by chemsearch.build --libraries)."""
    from sqlalchemy import inspect as sa_inspect
    try:
        if not sa_inspect(engine).has_table("compound_libraries"):
            return
        with engine.connect() as conn:
            rows = conn.execute(text("SELECT id, library, type FROM compound_libraries")).all()
    except Exception as e:
        log.warning("could not read library membership: %s", e)
        return
    libs = sorted({(lib, typ or "Other") for _, lib, typ in rows}, key=lambda x: (x[1].lower(), x[0].lower()))
    col = {lib: i for i, (lib, _) in enumerate(libs)}
    pos = {str(cid): p for p, cid in enumerate(idx.ids)}
    m = np.zeros((len(idx.ids), len(libs)), dtype=bool)
    for cid, lib, _ in rows:
        p = pos.get(str(cid))
        if p is not None:
            m[p, col[lib]] = True
    idx.libraries, idx.lib_matrix = libs, m
    log.info("library membership: %d libraries", len(libs))


# ---------------------------------------------------------------- cache file and data changes
def data_stamp(cfg: Config):
    """Size and modification time of a SQLite data file (None for server databases)."""
    url = cfg.db_url or ""
    if url.startswith("sqlite:///"):
        try:
            st = os.stat(url[len("sqlite:///"):])
            return (st.st_size, st.st_mtime_ns)
        except OSError:
            return None
    return None


def cache_path(cfg: Config):
    """File of the cached index for these settings (the name changes when the settings change)."""
    h = hashlib.sha1(cfg.signature().encode()).hexdigest()[:12]
    return cfg.cache_dir / f"index_{h}.pkl"


# ----------------------------------------------------- storage and net charge at pH 7.4 (read at every start)
def attach_storage(engine: Engine, idx: ChemIndex) -> None:
    """Storage from a compound_storage(id, storage) table, if the data has one (made by chemsearch.build
    --plates/--tubes/--vials/--storage), with the classes of the data folder (storage.read_data_classes).
    Read at every start: it is quick, and indexes cached before this table existed need no rebuild."""
    from sqlalchemy import inspect as sa_inspect
    from .config import DATA_DIR
    from .storage import read_data_classes
    idx.storage_matrix = None
    idx.storage_classes = None
    try:
        if not sa_inspect(engine).has_table("compound_storage"):
            return
        with engine.connect() as conn:
            rows = conn.execute(text("SELECT id, storage FROM compound_storage")).all()
    except Exception as e:
        log.warning("could not read storage information: %s", e)
        return
    classes = read_data_classes(DATA_DIR)
    col = {c["code"]: i for i, c in enumerate(classes)}
    pos = {str(cid): p for p, cid in enumerate(idx.ids)}
    m = np.zeros((len(idx.ids), len(classes)), dtype=bool)
    unknown = set()
    for cid, code in rows:
        p = pos.get(str(cid))
        if code not in col:
            unknown.add(code)
        elif p is not None:
            m[p, col[code]] = True
    if unknown:
        log.warning("storage classes in the data that are not defined (left out): %s", ", ".join(sorted(map(str, unknown))))
    idx.storage_matrix = m
    idx.storage_classes = classes
    log.info("storage information: %s", ", ".join(f"{c} {int(m[:, i].sum())}" for c, i in col.items()))


def attach_charge_ph74(engine: Engine, idx: ChemIndex) -> None:
    """Predicted net charge at pH 7.4 from a compound_charge_ph74(id, charge) table, if the data has one (made by
    chemsearch.build --charge-ph74). Read at every start, like storage: quick, and no index rebuild needed."""
    from sqlalchemy import inspect as sa_inspect
    idx.charge_ph74 = None
    try:
        if not sa_inspect(engine).has_table("compound_charge_ph74"):
            return
        with engine.connect() as conn:
            rows = conn.execute(text("SELECT id, charge FROM compound_charge_ph74")).all()
    except Exception as e:
        log.warning("could not read the charges at pH 7.4: %s", e)
        return
    pos = {str(cid): p for p, cid in enumerate(idx.ids)}
    arr = np.full(len(idx.ids), np.nan, dtype=np.float32)
    for cid, v in rows:
        p = pos.get(str(cid))
        if p is not None and v is not None:
            arr[p] = v
    idx.charge_ph74 = arr
    log.info("charge at pH 7.4: %d compounds", int((~np.isnan(arr)).sum()))


# ---------------------------------------------------------------- cache: load or build
def load_or_build(engine: Engine, cfg: Config, force: bool = False, progress=None) -> ChemIndex:
    """The search index: loaded from the cache when it matches the data and settings, otherwise built and saved.

    Storage and charge information are attached at every start. force=True always rebuilds.
    """
    path = cache_path(cfg)
    if not force and path.exists():
        try:
            with open(path, "rb") as f:
                idx: ChemIndex = pickle.load(f)
            current = count_rows(engine, cfg)
            # A replaced data file (e.g. new library assignments with the same number of rows) is noticed
            # by its size and modification time; server databases are compared by row count.
            if idx.signature == cfg.signature() and idx.row_count == current \
                    and getattr(idx, "data_stamp", None) == data_stamp(cfg):
                log.info("loaded cached index (%d structures)", len(idx.ids))
                attach_storage(engine, idx)
                attach_charge_ph74(engine, idx)
                return idx
            log.info("the data has changed since the index was saved (rows %d -> %d), rebuilding", idx.row_count, current)
        except Exception as e:  # corrupt or incompatible cache
            log.warning("could not load cache (%s), rebuilding", e)
    idx = build_index(engine, cfg, progress)
    tmp = path.with_suffix(".tmp")
    try:
        cfg.cache_dir.mkdir(parents=True, exist_ok=True)
        with open(tmp, "wb") as f:
            pickle.dump(idx, f, protocol=pickle.HIGHEST_PROTOCOL)
        tmp.replace(path)
    except OSError as e:  # read-only file system (e.g. a hosted container): keep using the index in memory
        log.warning("could not save the index cache (%s); using it without saving", e)
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
    attach_storage(engine, idx)
    attach_charge_ph74(engine, idx)
    return idx


def make_engine(cfg: Config) -> Engine:
    """SQLAlchemy engine for the data folder's database."""
    return create_engine(cfg.db_url, pool_pre_ping=True, pool_recycle=3600)


if __name__ == "__main__":
    # Use the functions from the package module, not from __main__: the pickled cache records the class's
    # module, and an index saved as "__main__.ChemIndex" could not be loaded back by the app.
    from chemsearch.index import load_or_build as _load_or_build, make_engine as _make_engine
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    c = Config()
    c.validate()
    i = _load_or_build(_make_engine(c), c, force=True)
    print(f"Indexed {len(i.ids)} structures from {i.row_count} rows; {len(i.unparsable)} could not be parsed.")
