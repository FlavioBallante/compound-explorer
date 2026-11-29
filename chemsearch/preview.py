"""Run chemsearch on your own computer: exactly the site you would put online.

    python -m chemsearch.preview                 # uses data (made by chemsearch.build)
    python -m chemsearch.preview --data FOLDER   # another data folder
    python -m chemsearch.preview --port 8001

It reads only the data folder made by chemsearch.build (compounds.db + public.env). Stop it with Ctrl+C.
"""
from __future__ import annotations

import argparse
import os
import sys
import socket
import threading
import time
import urllib.request
import webbrowser
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


# ---------------------------------------------------------------- helpers
def port_free(port: int) -> bool:
    """Whether nothing is listening on this port on 127.0.0.1 (so this preview can use it)."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        try:
            s.bind(("127.0.0.1", port))
            return True
        except OSError:
            return False


def open_when_ready(url: str) -> None:
    """Open the browser only once THIS server answers, never a page from another program."""
    for _ in range(120):
        try:
            with urllib.request.urlopen(url + "/api/status", timeout=2) as r:
                if b'"version"' in r.read():
                    webbrowser.open(url)
                    return
        except Exception:
            pass
        time.sleep(0.5)


# ---------------------------------------------------------------- command line
def main() -> None:
    """Command line: check the data folder, pick a free port, open the browser when ready and run the site."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=str(ROOT / "data"), help="the folder made by chemsearch.build")
    ap.add_argument("--port", type=int, default=8000)
    ap.add_argument("--no-browser", action="store_true", help="don't open the browser")
    a = ap.parse_args()

    data = Path(a.data).expanduser().resolve()
    missing = [f for f in ("compounds.db", "public.env") if not (data / f).is_file()]
    if missing:
        sys.exit(f"{data} has no {' or '.join(missing)}. Make it first, e.g.\n"
                 "  python -m chemsearch.build --libraries libraries.xlsx")

    # Same settings as the Docker image; must be set before the app is imported.
    # Settings that point at other data are dropped; tuning settings (cores, time limits) are kept.
    keep = {"CHEM_WORKERS", "CHEM_MCS_TIMEOUT", "CHEM_MAX_RESULTS", "CHEM_HEAVY_SLOTS"}
    for k in [k for k in os.environ if k.startswith("CHEM_") and k not in keep]:
        del os.environ[k]
    os.environ["CHEM_DATA_SEARCH"] = str(data)

    import uvicorn
    from . import __version__

    port = a.port
    if not port_free(port):
        free = next((p for p in range(port + 1, port + 50) if port_free(p)), None)
        print(f"\n*** Port {port} is already in use by another program, most likely an older copy of this app")
        print("*** that is still running (e.g. in another terminal window). Close it to avoid confusion.")
        if free is None:
            sys.exit("No free port found nearby; close the other program and try again.")
        print(f"*** This preview will use port {free} instead.\n")
        port = free
    url = f"http://127.0.0.1:{port}"
    print(f"Compound Explorer v{__version__}: previewing {data}\nOpen {url}  (the first start builds the search index; the page shows progress)\n"
          "Stop with Ctrl+C.")
    if not a.no_browser:
        threading.Thread(target=open_when_ready, args=(url,), daemon=True).start()
    uvicorn.run("chemsearch.app:app", host="127.0.0.1", port=port, log_level="info")


if __name__ == "__main__":
    main()
