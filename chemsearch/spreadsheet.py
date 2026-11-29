"""Read compound lists from Excel (.xlsx) or CSV files with Compound ID, Batch ID and SMILES columns
(found by "compound", "batch" and "smiles" in their headers).

Rows are grouped per compound: one entry per Compound ID, with all its batch IDs. Problems are
collected for a report instead of stopping the run (invalid SMILES, a compound whose batches have
different structures, a batch ID used for two compounds, rows without an ID).
"""
from __future__ import annotations

import csv
import re
from collections import Counter, OrderedDict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------- cell and header helpers
def _norm(name) -> str:
    """A header reduced to lower-case letters and digits, for matching ("Compound ID" -> "compoundid")."""
    return re.sub(r"[^a-z0-9]", "", str(name or "").lower())


def _cell(v) -> str:
    """Spreadsheet cell -> clean text. Excel keeps numbers as floats: 1234.0 becomes "1234"."""
    if v is None:
        return ""
    if isinstance(v, float) and v.is_integer():
        v = int(v)
    return str(v).strip()


# ---------------------------------------------------------------- finding the columns
# Columns are found by a keyword in their header (case, spaces and punctuation ignored), unless an exact
# header is given. A column plays one role only: "Compound SMILES" is the SMILES column and
# "Compound batch" the batch column. With several candidates, the values decide (see _choose).
ROLES = {"cid": "compound", "bid": "batch", "smi": "smiles"}
LABEL = {"cid": "Compound ID", "bid": "Batch ID", "smi": "SMILES"}
SAMPLE_ROWS = 200


def _candidates(header, spec: dict) -> dict:
    """Columns that could hold each role (compound ID, batch ID, SMILES) in this header row: {role: [column indices]}.

    spec gives exact headers for some roles; the others are found by keyword. A column is only a candidate for one
    role.
    """
    normed = [_norm(c) for c in header]
    found = {}
    for role, kw in ROLES.items():
        if spec.get(role):
            want = _norm(spec[role])
            found[role] = [i for i, n in enumerate(normed) if n == want]
        else:
            found[role] = [i for i, n in enumerate(normed) if kw in n]
    if not spec.get("bid"):
        found["bid"] = [i for i in found["bid"] if i not in found["smi"]]
    if not spec.get("cid"):
        found["cid"] = [i for i in found["cid"] if i not in found["smi"] and i not in found["bid"]]
    return found


def _choose(found: dict, header, sample, id_re) -> dict:
    """Pick one column per role. Compound: the most values matching the ID pattern (e.g. CBK...),
    then a header with "id". SMILES: the most values RDKit can read, then the shortest header
    (plain "SMILES" over "SMILES (salt stripped)"). Batch: a header with "id", then the first."""
    def values(i, n=SAMPLE_ROWS):
        """The first n non-empty values of column i in the sample rows."""
        return [v for v in (_cell(r[i]) if i < len(r) else "" for r in sample) if v][:n]

    def cid_score(i):
        """Ranking of a compound-ID candidate column: share of values matching the ID pattern, then "id" in the header.
        """
        vals = values(i)
        frac = sum(bool(id_re.match(v)) for v in vals) / len(vals) if vals and id_re else 0
        return (frac, "id" in _norm(header[i]), -i)

    def smi_score(i):
        """Ranking of a SMILES candidate column: share of readable SMILES, then the shorter header."""
        vals = values(i, 50)
        frac = sum(Chem.MolFromSmiles(v) is not None for v in vals) / len(vals) if vals else 0
        return (frac, -len(_norm(header[i])), -i)

    chosen = {"cid": max(found["cid"], key=cid_score), "smi": max(found["smi"], key=smi_score)}
    if found["bid"]:
        chosen["bid"] = max(found["bid"], key=lambda i: ("id" in _norm(header[i]), -i))
    return chosen


def _col_name(header, i) -> str:
    """How to name column i in messages: its header and spreadsheet letter, e.g. "'SMILES' (column C)"."""
    name = _cell(header[i]) if header is not None and i < len(header) else ""
    letters = ""
    n = i + 1
    while n:
        n, r = divmod(n - 1, 26)
        letters = chr(65 + r) + letters
    return f"'{name}' (column {letters})" if name else f"column {letters}"


def _by_content(head: list, id_re, spec: dict):
    """No usable header: find the columns from their values. The compound ID column is the one whose
    values match the ID pattern (CBK...), the SMILES column the one RDKit reads. Returns
    (header row or None, index of the first data row, {role: column}, description) or None."""
    if id_re is None or spec.get("cid") or spec.get("smi"):
        return None
    for k in range(min(10, len(head))):
        data = head[k:k + SAMPLE_ROWS]
        if len(data) < 2:
            break
        width = max(len(r) for r in data)
        col = lambda i: [v for v in (_cell(r[i]) if i < len(r) else "" for r in data) if v]

        def frac_id(i):
            """Share of the values in column i that match the ID pattern."""
            vals = col(i)
            return sum(bool(id_re.match(v)) for v in vals) / len(vals) if vals else 0

        def frac_smiles(i):
            """Share of the first values in column i that RDKit reads as SMILES."""
            vals = col(i)[:30]
            return sum(Chem.MolFromSmiles(v) is not None for v in vals) / len(vals) if vals else 0

        header = head[k - 1] if k > 0 else None
        is_batch = lambda i: header is not None and i < len(header) and "batch" in _norm(header[i])
        ids = sorted(((frac_id(i), not is_batch(i), -i) for i in range(width)), reverse=True)
        if not ids or ids[0][0] < 0.8:
            continue
        cid = -ids[0][2]
        smi_scores = [(frac_smiles(i), -i) for i in range(width) if i != cid]
        if not smi_scores or max(smi_scores)[0] < 0.8:
            continue
        smi = -max(smi_scores)[1]
        first = head[k]  # the first data row must itself be data, not a header
        if not (cid < len(first) and id_re.match(_cell(first[cid]))
                and smi < len(first) and Chem.MolFromSmiles(_cell(first[smi])) is not None):
            continue
        ch = {"cid": cid, "smi": smi}
        if header is not None:
            batch = [i for i in range(len(header)) if "batch" in _norm(header[i]) and i not in (cid, smi)]
            if batch:
                ch["bid"] = batch[0]
        desc = (f"found by content: Compound ID <- {_col_name(header, cid)} ({ids[0][0]:.0%} match '{id_re.pattern}')"
                + (f" | Batch ID <- {_col_name(header, ch['bid'])}" if "bid" in ch else " | no Batch column (batch IDs left empty)")
                + f" | SMILES <- {_col_name(header, smi)}")
        return header, k, ch, desc
    return None


def _select(rows, where: str, spec: dict, id_re, notes: list):
    """rows: raw rows of one sheet/file. Finds the columns, notes the choice, and yields
    {"cid", "bid", "smi"} dicts. First by header words (the header may sit below a title row or two);
    if that fails, by content (CBK identifiers, readable SMILES); else the sheet is skipped."""
    import itertools

    it = iter(rows)
    head = list(itertools.islice(it, 10 + SAMPLE_ROWS))
    ch = None
    for k, row in enumerate(head[:10]):
        f = _candidates(row, spec)
        if f["cid"] and f["smi"]:
            header = list(row)
            data = head[k + 1:]
            ch = _choose(f, header, data[:SAMPLE_ROWS], id_re)
            desc = " | ".join(f"{LABEL[r]} <- {_col_name(header, ch[r])}" for r in ("cid", "bid", "smi") if r in ch)
            if "bid" not in ch:
                desc += " | no Batch column (batch IDs left empty)"
            if id_re is not None:
                vals = [v for v in (_cell(r[ch["cid"]]) if ch["cid"] < len(r) else "" for r in data[:SAMPLE_ROWS]) if v]
                if vals and sum(bool(id_re.match(v)) for v in vals) < 0.5 * len(vals):
                    desc += f" | WARNING: most compound IDs here don't match '{id_re.pattern}'"
            break
    if ch is None:
        found = _by_content(head, id_re, spec)
        if found is None:
            preview = " | ".join(", ".join(_cell(c)[:25] for c in r[:6]) for r in head[:3] if any(_cell(c) for c in r))
            notes.append(f"{where}: SKIPPED, no Compound/SMILES columns found by header or content. "
                         f"First rows: {preview[:300] or '(empty)'}")
            return
        header, k, ch, desc = found
        data = head[k:]
    notes.append(f"{where}: {desc}")
    for row in itertools.chain(data, it):
        vals = {r: (_cell(row[i]) if i < len(row) else "") for r, i in ch.items()}
        vals.setdefault("bid", "")
        if any(vals.values()):
            yield vals


# ---------------------------------------------------------------- reading Excel and CSV files
def _rows_xlsx(path: Path, spec: dict, id_re, notes: list):
    """Yield ({"cid", "bid", "smi"}, where) for every data row of every sheet of an Excel file."""
    from openpyxl import load_workbook

    wb = load_workbook(path, read_only=True, data_only=True)  # data_only: values, not formulas
    for ws in wb.worksheets:
        where = f"{path.name} / {ws.title}"
        for vals in _select(ws.iter_rows(values_only=True), where, spec, id_re, notes):
            yield vals, where
    wb.close()


def _csv_reader(path: Path):
    """Rows of a CSV file. The encoding (UTF-8, Windows-1252, Latin-1) and the delimiter (comma, semicolon,
    tab) are detected, so files saved by Excel in any locale work."""
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            content = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    try:
        dialect = csv.Sniffer().sniff(content[:8192], delimiters=",;\t")
    except csv.Error:
        dialect = csv.excel
    return csv.reader(content.splitlines(), dialect)


def _rows_csv(path: Path, spec: dict, id_re, notes: list):
    """Yield ({"cid", "bid", "smi"}, where) for every data row of a CSV file."""
    for vals in _select(_csv_reader(path), path.name, spec, id_re, notes):
        yield vals, path.name


def _sheets(path: Path):
    """(where, rows) for every sheet of an Excel file, or the one table of a CSV file."""
    if path.suffix.lower() in (".xlsx", ".xlsm"):
        from openpyxl import load_workbook
        wb = load_workbook(path, read_only=True, data_only=True)
        try:
            for ws in wb.worksheets:
                yield f"{path.name} / {ws.title}", ws.iter_rows(values_only=True)
        finally:
            wb.close()
    else:
        yield path.name, _csv_reader(path)


# ---------------------------------------------------------------- storage lists: Compound IDs only
def read_ids(paths, compound_col=None, id_pattern=r"^CBK"):
    """Compound IDs listed in one or more Excel/CSV files, e.g. storage lists.

    Only a Compound ID column is needed (other columns are ignored). It is found like in read_compounds:
    by "compound" in its header (or the exact header `compound_col`), choosing the column whose values
    best match `id_pattern`; without such a header, by content (the column whose values match it).

    Returns (set of IDs, notes): the notes say which column was used in every file and sheet.
    """
    import itertools

    id_re = re.compile(id_pattern, re.I) if id_pattern else None
    ids, notes = set(), []
    for path in map(Path, paths):
        if not path.is_file():
            raise FileNotFoundError(path)
        for where, rows in _sheets(path):
            it = iter(rows)
            head = [list(r) for r in itertools.islice(it, 10 + SAMPLE_ROWS)]
            col = start = header = None
            for k, row in enumerate(head[:10]):
                normed = [_norm(c) for c in row]
                cands = [i for i, n in enumerate(normed)
                         if (n == _norm(compound_col) if compound_col else "compound" in n)]
                if cands:
                    sample = head[k + 1:k + 1 + SAMPLE_ROWS]

                    def score(i):
                        """Ranking of a Compound ID candidate column: share of values matching the ID pattern, then
                        "id" in the header.
                        """
                        vals = [v for v in (_cell(r[i]) if i < len(r) else "" for r in sample) if v]
                        frac = sum(bool(id_re.match(v)) for v in vals) / len(vals) if vals and id_re else 0
                        return frac, "id" in normed[i], -i
                    col, start, header = max(cands, key=score), k + 1, row
                    break
            if col is None and id_re is not None and not compound_col:  # no header: by content
                for k in range(min(10, len(head))):
                    data = head[k:k + SAMPLE_ROWS]
                    width = max((len(r) for r in data), default=0)
                    fracs = []
                    for i in range(width):
                        vals = [v for v in (_cell(r[i]) if i < len(r) else "" for r in data) if v]
                        fracs.append((sum(bool(id_re.match(v)) for v in vals) / len(vals) if vals else 0, -i))
                    if not fracs or max(fracs)[0] < 0.8:
                        continue
                    best = -max(fracs)[1]
                    first = data[0]  # the first data row must itself be an ID, not a header
                    if best < len(first) and id_re.match(_cell(first[best])):
                        col, start, header = best, k, (head[k - 1] if k > 0 else None)
                        break
            if col is None:
                notes.append(f"{where}: SKIPPED, no Compound ID column found by header or content")
                continue
            n = 0
            for row in itertools.chain(head[start:], it):
                v = _cell(row[col]) if col < len(row) else ""
                if v:
                    ids.add(v)
                    n += 1
            notes.append(f"{where}: Compound ID <- {_col_name(header, col)} ({n:,} IDs)")
    return ids, notes


# ------------------------------------------------------------- library files: compounds, batch IDs and SMILES
def read_compounds(paths, compound_col=None, batch_col=None, smiles_col=None, labels=None, id_pattern=r"^CBK"):
    """Returns (compounds, aliases, problems, notes, n_rows).

    *_col: exact header names; None = find the column by keyword ("compound", "batch", "smiles").
    id_pattern: regular expression compound IDs must match (case-insensitive); rows that don't are left
    out and reported. None or "" accepts any ID.
    labels: optional {file path: (library, type)}; every compound in that file belongs to that library.
    compounds: OrderedDict compound_id -> {"smiles": str, "batches": [batch ids], "libraries": [(type, library)]}
    aliases:   [(batch_id, compound_id)]
    problems:  [(kind, compound_id, batch_id, detail)]  (for the report, never published)
    """
    spec = {"cid": compound_col, "bid": batch_col, "smi": smiles_col}
    id_re = re.compile(id_pattern, re.I) if id_pattern else None
    notes, problems = [], []
    per_cpd: "OrderedDict[str, list]" = OrderedDict()   # cid -> [(bid, smiles, where)]
    libs: dict = {}                                      # cid -> {(type, library)}
    labels = {Path(k).expanduser().resolve(): v for k, v in (labels or {}).items()}
    n_rows = 0
    for p in paths:
        p = Path(p).expanduser()
        if not p.is_file():
            raise FileNotFoundError(p)
        label = labels.get(p.resolve())
        reader = _rows_xlsx if p.suffix.lower() in (".xlsx", ".xlsm") else _rows_csv
        for vals, where in reader(p, spec, id_re, notes):
            n_rows += 1
            if not vals["cid"]:
                problems.append(("row without Compound ID", "", vals["bid"], f"{where}: SMILES {vals['smi'][:60]}"))
                continue
            if id_re is not None and not id_re.match(vals["cid"]):
                problems.append((f"Compound ID doesn't match '{id_re.pattern}' (left out)", vals["cid"], vals["bid"], where))
                continue
            per_cpd.setdefault(vals["cid"], []).append((vals["bid"], vals["smi"], where))
            if label:
                libs.setdefault(vals["cid"], set()).add((label[1], label[0]))

    compounds, aliases, batch_owner = OrderedDict(), [], {}
    for cid, rows in per_cpd.items():
        # Compare structures by canonical SMILES, so different spellings of the same molecule agree.
        canon = {}
        for _, smi, _ in rows:
            if smi and smi not in canon:
                m = Chem.MolFromSmiles(smi)
                canon[smi] = Chem.MolToSmiles(m) if m is not None else None
        valid = [canon[s] for _, s, _ in rows if s and canon.get(s)]
        if valid:
            best = Counter(valid).most_common(1)[0][0]
            smiles = next(s for _, s, _ in rows if s and canon.get(s) == best)  # keep the original text
            if len(set(valid)) > 1:
                problems.append(("batches with different structures", cid, "",
                                 f"used {smiles}; also: " + "; ".join(sorted(set(valid) - {best}))[:300]))
        else:
            given = [s for _, s, _ in rows if s]
            smiles = given[0] if given else ""
            problems.append(("invalid SMILES" if given else "no SMILES", cid, "", smiles[:120]))
        batches = []
        for bid, _, where in rows:
            if not bid or bid in batches:
                continue
            if bid in batch_owner and batch_owner[bid] != cid:
                problems.append(("batch ID used for two compounds", cid, bid, f"also under {batch_owner[bid]}"))
                continue
            batch_owner[bid] = cid
            batches.append(bid)
            aliases.append((bid, cid))
        compounds[cid] = {"smiles": smiles, "batches": batches, "libraries": sorted(libs.get(cid, ()))}
    return compounds, aliases, problems, notes, n_rows


# ------------------------------------------------------------ values per compound (e.g. net charge at pH 7.4)
def read_values(paths, keyword="charge", id_pattern=r"^CBK"):
    """Numeric values per compound from one or more Excel/CSV/text tables, e.g. the output of ChemAxon's
    `cxcalc -i "Compound ID" formalcharge -H 7.4 structures.sdf` (tab-separated, with a header).

    The ID column is the one headed "compound..." or "id" whose values best match `id_pattern` (by content
    if no header fits); the value column is the other column with `keyword` in its header, or else the only
    other numeric column. Returns ({compound ID: float}, notes, number of rows whose value isn't a number).
    """
    import itertools

    id_re = re.compile(id_pattern, re.I) if id_pattern else None
    kw = _norm(keyword)
    values, notes, bad = {}, [], 0

    def as_float(v):
        """A cell as a number (decimal comma and the Unicode minus sign accepted), or None."""
        try:
            return float(str(v).strip().replace(",", ".").replace("\u2212", "-"))
        except ValueError:
            return None

    for path in map(Path, paths):
        if not path.is_file():
            raise FileNotFoundError(path)
        for where, rows in _sheets(path):
            it = iter(rows)
            head = [list(r) for r in itertools.islice(it, 10 + SAMPLE_ROWS)]
            found = None
            for k, row in enumerate(head[:10]):
                normed = [_norm(c) for c in row]
                sample = head[k + 1:k + 1 + SAMPLE_ROWS]

                def col_vals(i):
                    """The non-empty values of column i in the sample rows below this header."""
                    return [v for v in (_cell(r[i]) if i < len(r) else "" for r in sample) if v]

                def id_frac(i):
                    """Share of the values in column i that match the ID pattern."""
                    vals = col_vals(i)
                    return sum(bool(id_re.match(v)) for v in vals) / len(vals) if vals and id_re else 0

                def num_frac(i):
                    """Share of the values in column i that are numbers."""
                    vals = col_vals(i)
                    return sum(as_float(v) is not None for v in vals) / len(vals) if vals else 0

                id_cands = [i for i, n in enumerate(normed) if "compound" in n or n in ("id", "name", "molname")]
                if not id_cands:
                    continue
                cid = max(id_cands, key=lambda i: (id_frac(i), "compound" in normed[i], -i))
                if id_re is not None and id_frac(cid) < 0.5:
                    continue  # e.g. cxcalc's default "id" column with row numbers instead of Compound IDs
                val_cands = [i for i, n in enumerate(normed) if kw in n and i != cid]
                if not val_cands:
                    val_cands = [i for i in range(len(row)) if i != cid and num_frac(i) >= 0.8]
                    if len(val_cands) != 1:
                        continue
                vcol = max(val_cands, key=lambda i: (num_frac(i), "7" in normed[i] or "ph" in normed[i], -i))
                found = (k + 1, cid, vcol, row)
                break
            if found is None:
                notes.append(f"{where}: SKIPPED, no Compound ID column with a '{keyword}' column found "
                             "(the IDs must be Compound IDs, not row numbers)")
                continue
            start, cid, vcol, header = found
            n = 0
            for row in itertools.chain(head[start:], it):
                c = _cell(row[cid]) if cid < len(row) else ""
                if not c:
                    continue
                v = as_float(_cell(row[vcol])) if vcol < len(row) else None
                if v is None:
                    bad += 1
                    continue
                values[c] = v
                n += 1
            notes.append(f"{where}: Compound ID <- {_col_name(header, cid)} | {keyword} <- {_col_name(header, vcol)} ({n:,} values)")
    return values, notes, bad


# ---------------------------------------------------------------- library list (File, Library, Type)
MANIFEST_COLS = ("File", "Library", "Type")


def write_manifest(path, files) -> None:
    """A library list to fill in: one row per file, Library pre-filled from the file name and Type from
    the folder it sits in."""
    from openpyxl import Workbook
    from openpyxl.styles import Font

    path = Path(path)
    wb = Workbook()
    ws = wb.active
    ws.title = "Libraries"
    ws.append(list(MANIFEST_COLS))
    for c in ws[1]:
        c.font = Font(bold=True)
    for f in files:
        f = Path(f).expanduser().resolve()
        try:
            shown = f.relative_to(path.resolve().parent)
        except ValueError:
            shown = f
        ws.append([str(shown), f.stem.replace("_", " "), f.parent.name.replace("_", " ")])
    ws.column_dimensions["A"].width = 50
    ws.column_dimensions["B"].width = 40
    ws.column_dimensions["C"].width = 24
    wb.save(path)


def read_manifest(path) -> list:
    """[(file path, library, type)] from a library list (.xlsx or .csv). File paths may be relative to it."""
    path = Path(path).expanduser()
    if path.suffix.lower() in (".xlsx", ".xlsm"):
        from openpyxl import load_workbook
        rows = [[_cell(v) for v in r] for r in load_workbook(path, read_only=True, data_only=True).active.iter_rows(values_only=True)]
    else:
        content = path.read_bytes().decode("utf-8-sig", errors="replace")
        try:
            dialect = csv.Sniffer().sniff(content[:4096], delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        rows = [[c.strip() for c in r] for r in csv.reader(content.splitlines(), dialect)]
    if not rows:
        raise ValueError(f"{path.name} is empty")
    head = [_norm(c) for c in rows[0]]
    try:
        fi, li, ti = (head.index(_norm(c)) for c in MANIFEST_COLS)
    except ValueError:
        raise ValueError(f"{path.name}: the first row must have the headers {', '.join(MANIFEST_COLS)}")
    out = []
    for r in rows[1:]:
        r = list(r) + [""] * 3
        f, lib, typ = r[fi], r[li], r[ti]
        if not f:
            continue
        if not lib:
            raise ValueError(f"{path.name}: no Library name for {f}")
        fp = Path(f).expanduser()
        if not fp.is_absolute():
            fp = path.parent / fp
        out.append((fp, lib, typ or "Other"))
    return out
