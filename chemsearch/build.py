"""Build chemsearch's database from Excel/CSV library files (Compound ID, Batch ID, SMILES).

    python -m chemsearch.build --make-library-list libraries.xlsx --xlsx library-files/*.xlsx
        (then fill in the Library and Type columns of libraries.xlsx in Excel)
    python -m chemsearch.build --libraries libraries.xlsx
    python -m chemsearch.build --xlsx files/*.xlsx              # without library information

Net charge at pH 7.4 (optional), e.g. predicted with ChemAxon's cxcalc:
    python -m chemsearch.build --libraries libraries.xlsx --write-structures structures.sdf     (then stops)
    cxcalc -i "Compound ID" formalcharge -H 7.4 structures.sdf > charge-ph74.txt
    python -m chemsearch.build --libraries libraries.xlsx --charge-ph74 charge-ph74.txt
Without it, the site's net-charge filter uses the formal charge of the structures as stored.

Storage, i.e. availability (optional; files with a Compound ID column, matched by Compound ID):
    python -m chemsearch.build --libraries libraries.xlsx --plates plates.csv --tubes tubes.csv --vials vials.csv
Plate, tube and vial are built in. Your own storage classes, each with its own icon (see chemsearch/storage.py
and examples/storage-classes.json):
    python -m chemsearch.build --libraries libraries.xlsx --plates plates.csv \
        --storage-classes storage-classes.json --storage external partner-compounds.csv

Columns are found by "compound", "batch" and "smiles" in their headers, or by content (readable
SMILES; identifiers matching --id-pattern, if given). One entry per compound, with all its batch IDs and
libraries. Writes the data folder data/ (compounds.db + public.env, and storage-classes.json + storage-icons/ when storage classes
were added): what chemsearch reads, locally and online.
Rows to check are listed in deploy/build-report.csv (never uploaded). No other database is used.
"""
from __future__ import annotations

import argparse
import glob
import os
import sqlite3
import sys
from collections import Counter
from pathlib import Path

from .config import Config
from . import storage as storage_defs
from .storage import OPTIONS as STORAGE_OPTIONS
from .storage import STORAGE, label as storage_label

# ---------------------------------------------------------------- paths
ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "data"


# ---------------------------------------------------------------- command line
def main(argv=None) -> None:
    """Command line: read the options, expand wildcards in file names, then write a library list or build the data
    folder.
    """
    cfg = Config()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--libraries", metavar="LIST", help="library list (.xlsx/.csv with File, Library, Type)")
    ap.add_argument("--xlsx", nargs="+", metavar="FILE", help="Excel/CSV files (wildcards allowed)")
    ap.add_argument("--make-library-list", metavar="LIST", help="write a library list for the --xlsx files, then stop")
    ap.add_argument("--title", default=None, help="name of your collection, shown under the tool's name in the page header and in the browser tab "
                         "(default: none)")
    ap.add_argument("--compound-col", default=None, help="exact header of the compound ID column (default: found automatically)")
    ap.add_argument("--batch-col", default=None, help="exact header of the batch ID column (default: found automatically)")
    ap.add_argument("--smiles-col", default=None, help="exact header of the SMILES column (default: found automatically)")
    ap.add_argument("--id-pattern", default="",
                    help="compound IDs must match this regular expression, others are left out and reported "
                         "(e.g. '^CBK' keeps only IDs starting with CBK; default: any ID)")
    st = ap.add_argument_group("storage, i.e. availability (optional; Excel/CSV files with a Compound ID column)")
    for code, number, name, short, _ in STORAGE:
        st.add_argument(STORAGE_OPTIONS[code], nargs="+", metavar="FILE", dest=f"storage_{code}",
                        help=f"{number} {name} ({short}): file(s) listing these compounds")
    st.add_argument("--storage-classes", metavar="JSON",
                    help="your own storage classes (code, name, description, icon file), added to plate, tube and "
                         "vial: see examples/storage-classes.json")
    st.add_argument("--storage", nargs="+", action="append", metavar=("CODE", "FILE"), default=[],
                    help="file(s) listing the compounds of one of your own storage classes: its code, then the "
                         "file(s); repeat the option for each class")
    ch = ap.add_argument_group("net charge at pH 7.4 (optional)")
    ch.add_argument("--write-structures", metavar="SDF",
                    help="write the compounds' parent structures (largest fragment) with a 'Compound ID' field to an "
                         "SDF file, as input for a charge prediction (e.g. cxcalc), then stop")
    ch.add_argument("--charge-ph74", nargs="+", metavar="FILE", dest="charge_ph74",
                    help="table(s) with a Compound ID column and a charge column, e.g. the output of "
                         "cxcalc -i \"Compound ID\" formalcharge -H 7.4: shown and filtered as the predicted "
                         "net charge at pH 7.4")
    ap.add_argument("--yes", action="store_true", help="don't ask for confirmation")
    a = ap.parse_args(argv)
    # your own classes: checked here, then handled like the built-in ones (a.storage_files: {code: files})
    try:
        a.classes = storage_defs.load_classes(Path(a.storage_classes) if a.storage_classes else None)
    except ValueError as e:
        sys.exit(str(e))
    added = [c["code"] for c in a.classes if c["code"] not in STORAGE_OPTIONS]
    a.storage_files = {code: list(getattr(a, f"storage_{code}") or []) for code in STORAGE_OPTIONS}
    for code, *files in a.storage:
        if code in STORAGE_OPTIONS:
            sys.exit(f"--storage {code}: use {STORAGE_OPTIONS[code]} for this built-in class")
        if code not in added:
            sys.exit(f"--storage {code}: no such storage class"
                     + (f" in {a.storage_classes} (it has: {', '.join(added) or 'none'})" if a.storage_classes
                        else "; define it in a file given with --storage-classes"))
        if not files:
            sys.exit(f"--storage {code}: give at least one file after the code")
        a.storage_files.setdefault(code, []).extend(files)

    def expand(items):
        """File names with wildcards expanded: Windows (PowerShell, cmd) passes "folder\\*.xlsx" through as it is."""
        expanded = []
        for item in items:
            hits = sorted(glob.glob(os.path.expanduser(item))) if any(ch in item for ch in "*?[") else [item]
            if not hits:
                sys.exit(f"No files match {item}")
            expanded += hits
        return expanded

    for opt in ["xlsx", "charge_ph74"]:
        if getattr(a, opt):
            setattr(a, opt, expand(getattr(a, opt)))
    a.storage_files = {code: expand(files) for code, files in a.storage_files.items() if files}
    if a.make_library_list:
        if not a.xlsx:
            sys.exit("Give the library files with --xlsx, e.g. --xlsx library-files/*.xlsx")
        from .spreadsheet import write_manifest
        out = Path(a.make_library_list)
        if out.exists() and not a.yes and input(f"{out} exists. Overwrite? [y/N] ").strip().lower() not in ("y", "yes"):
            sys.exit("Cancelled.")
        write_manifest(out, a.xlsx)
        print(f"Wrote {out} with {len(a.xlsx)} file(s). Fill in the Library and Type columns (one row per file), then run:")
        print(f"  python -m chemsearch.build --libraries {out}")
        return
    if not (a.libraries or a.xlsx):
        ap.error("give --libraries LIST or --xlsx FILES (see --help)")
    build(a, cfg)


# ---------------------------------------------------------------- settings file
def write_env(cfg: Config, title, id_col, struct_col, fmt, keep) -> Path:
    """Write public.env, the site's settings for this data (title, column names, fingerprint and MCS settings), next to
    compounds.db.

    keep: the columns shown on the result cards besides the ID and structure. Returns the path written.
    """
    env = OUT_DIR / "public.env"
    env.write_text("\n".join([
        "# Settings for chemsearch (written by chemsearch.build). Keep next to compounds.db.",
        f"CHEM_APP_TITLE={title or cfg.app_title}",
        "CHEM_TABLE=compounds",
        f"CHEM_ID_COL={id_col}",
        f"CHEM_STRUCT_COL={struct_col}",
        f"CHEM_STRUCT_FORMAT={fmt}",
        f"CHEM_DISPLAY_COLS={','.join(keep)}",
        f"CHEM_FP_RADIUS={cfg.fp_radius}",
        f"CHEM_FP_BITS={cfg.fp_bits}",
        f"CHEM_MCS_TIMEOUT={cfg.mcs_timeout}",
        "",
    ]), encoding="utf-8")
    return env


# --------------------------------------------------------- storage and net charge at pH 7.4 (optional inputs)
REPORT = ROOT / "deploy" / "build-report.csv"   # never uploaded: outside the data folder


def read_storage(a, compounds) -> dict:
    """Read the storage files given on the command line and match them to the library compounds.

    Returns {storage code: set of compound IDs} for the classes that were given, with every ID spelled as
    in the library files (matching ignores upper/lower case). Prints which columns were used and how many
    IDs matched; IDs that are in no loaded library are counted but not kept.
    """
    from .spreadsheet import read_ids

    by_code = {c["code"]: c for c in a.classes}
    given = [(code, a.storage_files[code]) for code in by_code if a.storage_files.get(code)]
    if not given:
        return {}
    by_upper = {cid.upper(): cid for cid in compounds}
    out = {}
    print("\nStorage files (check these):")
    lines = []
    for code, files in given:
        try:
            ids, notes = read_ids(files, id_pattern=a.id_pattern)
        except FileNotFoundError as e:
            sys.exit(f"No file at {e} ({STORAGE_OPTIONS.get(code, '--storage ' + code)})")
        for n in notes:
            print("  " + n)
        matched = {by_upper[i.upper()] for i in ids if i.upper() in by_upper}
        out[code] = matched
        other = len(ids) - len(matched)
        lines.append(f"  {storage_label(by_code[code]):<44} {len(matched):>8,} of the compounds"
                     + (f" ({other:,} ID{'s' if other != 1 else ''} in the files {'are' if other != 1 else 'is'} in no loaded library)"
                        if other else ""))
    print("Storage:")
    for line in lines:
        print(line)
    stored = set().union(*out.values())
    print(f"  {len(compounds) - len(stored):,} compounds have no storage information")
    return out


def write_structures(path: Path, compounds) -> None:
    """Write every compound's parent structure (largest fragment, as used for all calculated properties) to an
    SDF file, with its Compound ID as molecule name and as the "Compound ID" field, for a charge prediction.

    Counter-ions and solvents are removed first, so they can't change a compound's predicted charge.
    """
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    chooser = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
    w = Chem.SDWriter(str(path))
    n = skipped = 0
    for cid, c in compounds.items():
        mol = Chem.MolFromSmiles(c["smiles"])
        if mol is None:
            skipped += 1
            continue
        mol = chooser.choose(mol)
        mol.SetProp("_Name", cid)
        mol.SetProp("Compound ID", cid)
        w.write(mol)
        n += 1
    w.close()
    print(f"\nWrote {n:,} parent structures to {path}" + (f" ({skipped:,} unreadable SMILES left out)" if skipped else ""))
    print("Calculate the charge at pH 7.4, keeping the Compound IDs, e.g. with ChemAxon's cxcalc:")
    print(f'  cxcalc -i "Compound ID" formalcharge -H 7.4 {path} > charge-ph74.txt')
    print("then build with  --charge-ph74 charge-ph74.txt")


def read_charges(a, compounds) -> dict:
    """Read the --charge-ph74 tables and match them to the library compounds (upper/lower case ignored).

    Returns {compound ID: charge} for the matched compounds and prints what was used and found. A value
    that isn't a whole number (e.g. an averaged charge) is kept as it is.
    """
    files = getattr(a, "charge_ph74", None)
    if not files:
        return {}
    from .spreadsheet import read_values
    try:
        values, notes, bad = read_values(files, "charge", id_pattern=a.id_pattern)
    except FileNotFoundError as e:
        sys.exit(f"No file at {e} (--charge-ph74)")
    print("\nNet charge at pH 7.4 (check these):")
    for n in notes:
        print("  " + n)
    by_upper = {cid.upper(): cid for cid in compounds}
    out = {by_upper[i.upper()]: v for i, v in values.items() if i.upper() in by_upper}
    other = len(values) - len(out)
    print(f"  {len(out):,} of the {len(compounds):,} compounds have a charge at pH 7.4"
          + (f"; {other:,} ID{'s' if other != 1 else ''} in the file{'s' if len(files) > 1 else ''} not in any loaded library" if other else "")
          + (f"; {bad:,} row{'s' if bad != 1 else ''} without a numeric value (left out)" if bad else ""))
    if not out:
        sys.exit("No charges matched the compounds: check the columns above (the IDs must be Compound IDs).")
    missing = len(compounds) - len(out)
    if missing:
        print(f"  {missing:,} compounds have no charge at pH 7.4: they don't pass a filter on it")
    return out


# ---------------------------------------------------------------- build the data folder
def build(a, cfg: Config) -> None:
    """Read the library files (and the optional storage and charge files), show what will be published, and on
    confirmation write data/compounds.db, public.env and the build report.

    With --write-structures it only writes the SDF for a charge prediction and stops.
    """
    from .spreadsheet import read_compounds, read_manifest

    files, labels = list(a.xlsx or []), {}
    if a.libraries:
        try:
            for f, lib, typ in read_manifest(a.libraries):
                files.append(f)
                labels[f] = (lib, typ)
        except (ValueError, FileNotFoundError) as e:
            sys.exit(str(e))
    try:
        compounds, aliases, problems, notes, n_rows = read_compounds(
            files, a.compound_col, a.batch_col, a.smiles_col, labels=labels, id_pattern=a.id_pattern)
    except FileNotFoundError as e:
        sys.exit(f"No file at {e} (check the File column of the library list)")
    with_libs = bool(labels)
    print("\nColumns used (check these):")
    for n in notes:
        print("  " + n)
    if not compounds:
        sys.exit("No compounds found. Check the columns above"
                 + (f" and that the compound IDs match '{a.id_pattern}' (see --id-pattern)." if a.id_pattern else "."))
    kinds = Counter(k for k, *_ in problems)
    print(f"\nRead {n_rows:,} rows from {len(files)} file(s): {len(compounds):,} compounds, {len(aliases):,} batch IDs")
    if with_libs:
        per_lib = Counter(l for c in compounds.values() for l in c["libraries"])
        for (typ, lib), n in sorted(per_lib.items()):
            print(f"  {typ:<24} {lib:<44} {n:>8,} compounds")
        multi = sum(1 for c in compounds.values() if len(c["libraries"]) > 1)
        print(f"  {multi:,} compounds are in more than one library")
    if a.write_structures:
        write_structures(Path(a.write_structures), compounds)
        return
    storage = read_storage(a, compounds)
    charges = read_charges(a, compounds)
    print("Building     : Compound ID, SMILES, Batch IDs" + (", Libraries (names and types)" if with_libs else "")
          + (", Storage" if storage else "") + (", Net charge at pH 7.4" if charges else ""))
    for k, n in kinds.most_common():
        print(f"  check: {n:,} x {k}")
    print("These fields will be searchable and visible on the site.")
    if not a.yes and input("Continue? [y/N] ").strip().lower() not in ("y", "yes"):
        sys.exit("Cancelled.")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    dest = OUT_DIR / "compounds.db"
    tmp_dest = dest.with_suffix(".tmp")
    tmp_dest.unlink(missing_ok=True)
    out = sqlite3.connect(tmp_dest)
    out.execute('CREATE TABLE compounds ("Compound ID" TEXT, "SMILES" TEXT, "Batch IDs" TEXT, "Libraries" TEXT)')
    out.executemany("INSERT INTO compounds VALUES (?, ?, ?, ?)",
                    [(cid, c["smiles"], ", ".join(c["batches"]), "; ".join(lib for _, lib in c["libraries"]))
                     for cid, c in compounds.items()])
    # Library membership (one row per compound and library): used by the Library filter.
    out.execute("CREATE TABLE compound_libraries (id TEXT, library TEXT, type TEXT)")
    out.executemany("INSERT INTO compound_libraries VALUES (?, ?, ?)",
                    [(cid, lib, typ) for cid, c in compounds.items() for typ, lib in c["libraries"]])
    out.execute('CREATE INDEX idx_compound_id ON compounds ("Compound ID")')
    # Lets the ID search find a compound by any of its batch IDs.
    out.execute("CREATE TABLE id_aliases (alias TEXT, id TEXT)")
    out.executemany("INSERT INTO id_aliases VALUES (?, ?)", aliases)
    out.execute("CREATE INDEX idx_alias ON id_aliases (alias)")
    # Predicted net charge at pH 7.4 (one row per compound that has one): replaces the formal charge in the
    # net-charge filter, and is shown on the cards.
    if charges:
        out.execute("CREATE TABLE compound_charge_ph74 (id TEXT, charge REAL)")
        out.executemany("INSERT INTO compound_charge_ph74 VALUES (?, ?)", sorted(charges.items()))
    # Storage (one row per compound and storage class): icons on the result cards.
    if storage:
        out.execute("CREATE TABLE compound_storage (id TEXT, storage TEXT)")
        out.executemany("INSERT INTO compound_storage VALUES (?, ?)",
                        [(cid, code) for code, cids in storage.items() for cid in sorted(cids)])
    out.commit()
    out.execute("VACUUM")
    out.close()
    tmp_dest.replace(dest)

    # the storage classes and the icons of added ones (nothing is written for the plain built-in classes)
    storage_defs.write_classes(a.classes if storage else storage_defs.builtin_classes(), OUT_DIR)
    if storage and (OUT_DIR / storage_defs.FILE_NAME).exists():
        print(f"  storage classes written to {(OUT_DIR / storage_defs.FILE_NAME).relative_to(ROOT)}"
              + (f" (icons in {storage_defs.ICON_DIR}/)" if (OUT_DIR / storage_defs.ICON_DIR).exists() else ""))
    env = write_env(cfg, a.title, "Compound ID", "SMILES", "smiles", ["Batch IDs"] + (["Libraries"] if with_libs else []))
    print(f"  {len(compounds):,} compounds written to {dest.relative_to(ROOT)} ({dest.stat().st_size / 1e6:.1f} MB)")
    print(f"  settings written to {env.relative_to(ROOT)}")
    if problems:
        import csv
        with open(REPORT, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["problem", "Compound ID", "Batch ID", "detail"])
            w.writerows(problems)
        print(f"  {len(problems):,} rows to check listed in {REPORT.relative_to(ROOT)} (not uploaded)")
    elif REPORT.exists():
        REPORT.unlink()
    print("Next: look at it with  python -m chemsearch.preview")
    print(f"To put it online: upload the contents of {OUT_DIR.relative_to(ROOT)} to your server's storage (DEPLOY.md).")



if __name__ == "__main__":
    main()
