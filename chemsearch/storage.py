"""How compounds are stored, i.e. how available they are (optional).

Three storage classes are built in, each with its own icon (chemsearch/static/icons): plate, tube and vial.
Each is given to `python -m chemsearch.build` as one or more files with a Compound ID column (--plates,
--tubes, --vials); compounds are matched to the library compounds by Compound ID, and a compound can be in
more than one class. The page shows one icon per class on the result cards, with the description on hover.

More classes can be added with a small JSON file, given as --storage-classes FILE (see
examples/storage-classes.json):

    [
      {"code": "external", "name": "External collection", "short": "Partner compounds",
       "description": "Held by a partner site. Agreement needed.", "icon": "external.svg"}
    ]

- "code" (letters, digits, - and _), "name" and "icon" are required for a new class. "icon" is an image file
  (.svg, .png, .jpg, .webp) next to the JSON file: you provide it, the build copies it into the data folder.
- "short", "description" and "number" are optional; new classes are numbered after the built-in ones (04, 05...).
- An entry with the code of a built-in class (plate, tube, vial) changes that class's texts, and its icon
  if "icon" is given.
The compounds of a new class are given with --storage CODE FILE [FILE ...].

The build writes all the classes to storage-classes.json in the data folder (icons of new classes in its
storage-icons folder); the app reads them from there at every start, and the page (through /api/status) and
the How to use page take the names, descriptions and icons from it. Without that file (no --storage-classes
given) the built-in classes below are used.
"""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

# ---------------------------------------------------------------- the built-in storage classes
# code, number, name, short name, description (shown on hover); icon: static/icons/<code>.svg
STORAGE = (
    ("plate", "01", "Plate storage", "Source plates",
     "Stored in plates, ready for dispensing: the fastest access. "
     "Suited to screening campaigns and quick follow-up."),
    ("tube", "02", "Tube storage", "Microtubes",
     "Stored as solutions in individual tubes, retrieved on request. "
     "Suited to compound selections and hit follow-up."),
    ("vial", "03", "Vial storage", "Vials",
     "Stored in vials; needs manual handling and often solution preparation, "
     "so allow more time and request limited numbers of compounds."),
)
BUILTIN = tuple(s[0] for s in STORAGE)

# command-line option of chemsearch.build for each built-in class
OPTIONS = {"plate": "--plates", "tube": "--tubes", "vial": "--vials"}

FILE_NAME = "storage-classes.json"   # in the data folder, next to compounds.db
ICON_DIR = "storage-icons"           # icons of added classes, in the data folder
IMAGE_TYPES = {".svg": "image/svg+xml", ".png": "image/png", ".jpg": "image/jpeg", ".jpeg": "image/jpeg",
               ".webp": "image/webp"}
CODE_RE = re.compile(r"^[A-Za-z0-9_-]{1,40}$")
ICON_NAME_RE = re.compile(r"^[A-Za-z0-9_-]{1,40}\.(svg|png|jpg|jpeg|webp)$")
MAX_CLASSES = 30
MAX_ICON_BYTES = 500_000


# ---------------------------------------------------------------- the classes
def builtin_classes() -> list[dict]:
    """The built-in classes as dictionaries, in order ("icon" is the name of a built-in icon)."""
    return [{"code": c, "number": n, "name": name, "short": short, "description": d, "icon": c}
            for c, n, name, short, d in STORAGE]


def label(c: dict) -> str:
    """How a class is named in messages, e.g. "01 Plate storage (Source plates)"."""
    text = f"{c['number']} {c['name']}".strip()
    return text + (f" ({c['short']})" if c.get("short") and c["name"] not in c["short"] else "")


def icon_url(icon: str) -> str:
    """Where the page finds a class's icon: a built-in one in static/icons, or a copied one through the API."""
    if icon.startswith("file:"):
        return "api/storage-icon/" + icon[5:]
    return f"static/icons/{icon}.svg"


# ---------------------------------------------------------------- added classes: reading the JSON file (build)
def load_classes(path: Path | None) -> list[dict]:
    """The built-in classes plus those of a --storage-classes file (None: just the built-in ones).

    For an added class "icon" is the path of its image file. Raises ValueError with a readable message if
    something in the file is wrong.
    """
    classes = builtin_classes()
    if path is None:
        return classes
    path = Path(path)
    try:
        raw = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError) as e:
        raise ValueError(f"{path}: not a readable JSON file ({e})")
    if isinstance(raw, dict):
        raw = raw.get("classes")
    if not isinstance(raw, list) or not raw:
        raise ValueError(f"{path}: needs a list of classes (see examples/storage-classes.json)")
    by_code = {c["code"]: c for c in classes}
    seen = set()
    for k, entry in enumerate(raw, 1):
        if not isinstance(entry, dict):
            raise ValueError(f"{path}: class {k} is not an object")
        code = str(entry.get("code", "")).strip()
        if not CODE_RE.match(code):
            raise ValueError(f"{path}: class {k} needs a \"code\" of letters, digits, - or _ (got {code!r})")
        if code in seen:
            raise ValueError(f"{path}: the code {code!r} is used twice")
        seen.add(code)
        new = code not in by_code
        c = by_code.get(code) or {"code": code, "number": "", "name": "", "short": "", "description": "", "icon": ""}
        for field in ("number", "name", "short", "description"):
            if entry.get(field) is not None:
                c[field] = str(entry[field]).strip()
        if not c["name"]:
            raise ValueError(f"{path}: class {code!r} needs a \"name\"")
        if entry.get("icon"):
            file = path.parent / str(entry["icon"]).strip()
            if file.suffix.lower() not in IMAGE_TYPES:
                raise ValueError(f"{path}: class {code!r}: \"icon\" must be an image file "
                                 f"({', '.join(IMAGE_TYPES)}), not {entry['icon']!r}")
            if not file.is_file():
                raise ValueError(f"{path}: class {code!r}: icon file {file} not found")
            if file.stat().st_size > MAX_ICON_BYTES:
                raise ValueError(f"{path}: class {code!r}: icon file {file} is larger than {MAX_ICON_BYTES // 1000} kB")
            c["icon"] = str(file)
        elif new:
            raise ValueError(f"{path}: class {code!r} needs an \"icon\": an image file ({', '.join(IMAGE_TYPES)}) "
                             "next to this file")
        if new:
            classes.append(c)
            by_code[code] = c
    if len(classes) > MAX_CLASSES:
        raise ValueError(f"{path}: at most {MAX_CLASSES} storage classes")
    used = {c["number"] for c in classes if c["number"]}
    n = 0
    for c in classes:  # number the added classes after the others: 04, 05...
        if not c["number"]:
            n += 1
            while f"{n:02d}" in used:
                n += 1
            c["number"] = f"{n:02d}"
            used.add(c["number"])
    return classes


def write_classes(classes: list[dict], out_dir: Path) -> None:
    """Write the classes to storage-classes.json in the data folder, copying the icons of added classes into its
    storage-icons folder (in the written file their "icon" is "file:<name>"). With only the untouched built-in
    classes nothing is needed: the file and the folder are removed.
    """
    out_dir = Path(out_dir)
    icon_dir = out_dir / ICON_DIR
    shutil.rmtree(icon_dir, ignore_errors=True)
    path = out_dir / FILE_NAME
    if classes == builtin_classes():
        path.unlink(missing_ok=True)
        return
    out = []
    for c in classes:
        c = dict(c)
        if c["icon"] not in BUILTIN:
            src = Path(c["icon"])
            name = f"{c['code']}{src.suffix.lower()}"
            icon_dir.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, icon_dir / name)
            c["icon"] = "file:" + name
        out.append(c)
    path.write_text(json.dumps({"classes": out}, indent=1), encoding="utf-8")


# ---------------------------------------------------------------- reading the classes of the data folder (app)
def read_data_classes(data_dir: Path | None) -> list[dict]:
    """The storage classes of a data folder: its storage-classes.json if it has a usable one, otherwise the
    built-in classes. Entries that are incomplete or point to an icon that is not there are left out.
    """
    path = Path(data_dir) / FILE_NAME if data_dir else None
    if not path or not path.is_file():
        return builtin_classes()
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))["classes"]
    except (OSError, ValueError, KeyError, TypeError):
        return builtin_classes()
    out, seen = [], set()
    for c in raw if isinstance(raw, list) else []:
        if not isinstance(c, dict) or len(out) >= MAX_CLASSES:
            continue
        code, icon = str(c.get("code", "")), str(c.get("icon", ""))
        if not CODE_RE.match(code) or code in seen or not c.get("name"):
            continue
        if icon.startswith("file:"):
            if not ICON_NAME_RE.match(icon[5:]) or not (Path(data_dir) / ICON_DIR / icon[5:]).is_file():
                continue
        elif icon not in BUILTIN:
            continue
        seen.add(code)
        out.append({"code": code, "number": str(c.get("number") or ""), "name": str(c["name"]),
                    "short": str(c.get("short") or ""), "description": str(c.get("description") or ""),
                    "icon": icon})
    return out or builtin_classes()
