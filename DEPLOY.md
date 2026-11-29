# Putting the Compound Explorer online

The site you put online is the same read-only app you run locally with `python -m chemsearch.preview`.
It reads only its data folder; it never connects to any other database.

The app is packaged as a Docker image, so it runs on any server or hosting platform that runs
containers. **The data is kept out of the image:** the image holds only the code, and the data folder
is attached when the container starts. That way the image can be public (e.g. on Docker Hub) while the
data stays on storage that only your server reads.

| Where | What | Who can download it |
|---|---|---|
| Image registry (e.g. Docker Hub) | the app's code only | anyone, if the image is public |
| Code repository (e.g. GitHub) | the app's code only (`.gitignore` keeps all data and spreadsheets out) | anyone, if the repository is public |
| Your server's storage | the data folder: `compounds.db` (Compound ID, SMILES, batch IDs, libraries) + `public.env` | whoever can read that storage |
| The running website | those fields, one search result at a time | visitors |

## 1. Build the data folder and check it

```bash
python -m chemsearch.build --libraries libraries.xlsx
python -m chemsearch.preview
```

(see README.md for making `libraries.xlsx`). The build writes the folder `data/` with `compounds.db` and
`public.env` (plus `storage-classes.json` and `storage-icons/`, if you added storage classes): that
folder is what the site needs. Look through the preview: it is exactly what visitors will see. To see
what the data file contains:

```bash
python -c "import sqlite3; c=sqlite3.connect('data/compounds.db'); print([r[1] for r in c.execute('pragma table_info(compounds)')]); print(c.execute('select * from compounds limit 3').fetchall())"
```

## 2. Build and test the Docker image (code only)

Install [Docker](https://docs.docker.com/get-docker/) (Docker Desktop on Windows/macOS). In this folder:

```bash
docker build --platform linux/amd64 -t YOUR_REGISTRY_USER/compound-explorer:1.3.23 .
```

Test it with your data folder attached at `/home/app/data`, where the app looks for it:

```bash
# Linux / macOS (Docker)
docker run --rm -p 8000:8000 -v "$PWD/data:/home/app/data" YOUR_REGISTRY_USER/compound-explorer:1.3.23
# Linux with Podman (where `docker` prints "Emulate Docker CLI using podman"): run as yourself, and allow SELinux
docker run --rm -p 8000:8000 --userns=keep-id -v "$PWD/data:/home/app/data:Z" YOUR_REGISTRY_USER/compound-explorer:1.3.23
# Windows PowerShell
docker run --rm -p 8000:8000 -v "${PWD}\data:/home/app/data" YOUR_REGISTRY_USER/compound-explorer:1.3.23
```

Open http://localhost:8000. The first start builds the search index (watch the status line under the
title), and the result cards should show only the data that is in the data folder. Stop it with Ctrl+C.
If port 8000 is already in use (e.g. by the preview), use `-p 8080:8000` and open http://localhost:8080.

If your server pulls the image from a registry, push it there:

```bash
docker login
docker push YOUR_REGISTRY_USER/compound-explorer:1.3.23
```

With Podman, give the destination explicitly (Podman names local images `localhost/...`):

```bash
docker login docker.io
docker push YOUR_REGISTRY_USER/compound-explorer:1.3.23 docker.io/YOUR_REGISTRY_USER/compound-explorer:1.3.23
```

## 3. Run it on your server

What the container needs, whatever the platform:

| Setting | Value |
|---|---|
| Image | `YOUR_REGISTRY_USER/compound-explorer:1.3.23` (linux/amd64) |
| Port | `8000` (plain HTTP; put your platform's proxy or a reverse proxy with HTTPS in front of it) |
| Storage | the data folder, mounted at `/home/app/data` and writable by user ID 1000 (the app saves its search index there) |
| Hardware | 2 CPU cores and 4 GB of memory are enough for about 300,000 compounds |
| Disk | about 250 MB per 276,000 compounds (data ~100 MB + search index ~135 MB) |

Copy the contents of `data/` to that storage: `compounds.db` and `public.env`, plus
`storage-classes.json` and the `storage-icons` folder if you added storage classes. Leave out the
`.chemsearch_cache` folder, if there is one: the app builds its own.

The app looks for the folder holding `compounds.db` and `public.env` anywhere up to three levels below
`/home/app/data` (or below the folder named by the environment variable `CHEM_DATA_SEARCH`), so the
folder name doesn't matter. If it can't find them, the page says so and the log says where it looked.

The first start builds the search index (about 5-7 minutes for 276,000 compounds on 2 CPU cores; the
status line under the title shows the progress) and saves it next to the data, so later restarts take
seconds. Two optional environment variables: `CHEM_WORKERS` (CPU cores used for building the index;
0 = all) and `CHEM_HEAVY_SLOTS` (how many expensive searches run at once; 4 by default).

## Updating

- **New code:** build the image with a **new tag** (e.g. `:1.3.18`; many platforms don't redeploy a tag
  they already ran) and restart the container with it.
- **New data:** build again locally, copy the files over the old ones and restart the container. The
  app sees that the data changed and rebuilds the search index by itself.

## Before making it public

- **The website shows the published data.** Anyone can look compounds up one search at a time, and with
  enough searches someone could collect a large part of the published fields. Publish only fields that
  may be public.
- **Check who can read the storage** holding the data folder on your server or platform, and what the
  platform's own rules say about public apps and their data.
- **The app has no login.** If only some people should use it, put access control in front of it (your
  platform's, or a reverse proxy's).
