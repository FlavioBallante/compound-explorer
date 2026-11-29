# Compound Explorer

*Flavio Ballante, Chemical Biology Consortium Sweden (CBCS-KI), Karolinska Institutet - 2026 | e-mail: flavio.ballante@ki.se*

A web app for searching compound libraries by **ID**, **exact structure**, **similarity**, **substructure** and **properties**, with a structure sketcher (JSME), compact result cards, a common-substructure view with a 2D pharmacophore, property filters (Rule of 5 / 3, ranges, PAINS, covalent groups) and a Libraries filter.

The Compound Explorer (Python package and folder: `chemsearch`) works **only from Excel/CSV files**. `python -m chemsearch.build` turns them into its own small database (the data folder `data/`), and the app reads nothing else: it never connects to any other database, and nothing on the page can change the data.

## Setup

The app runs in a [conda](https://conda-forge.org/download/) environment (Windows, macOS or Linux). Install Miniforge, or use the Anaconda or Miniconda you already have, then in this folder:

```bash
conda env create -f environment.yml
conda activate compound-explorer
```

On Windows, type these in the *Miniforge Prompt* (or *Anaconda Prompt*). The first command downloads what is needed, RDKit included, and takes a few minutes. Activate the environment again in every new terminal before using the commands below. After getting a newer version of the code, run `conda env update -f environment.yml --prune`.

Without conda, Python 3.10 or newer with `pip install -r requirements.txt` (ideally in a virtual environment) gives the same result.

## Try it with the example data

The folder `examples/` holds a small made-up collection of 65 well-known compounds, so you can try everything before using your own files:

| File | What it is |
|---|---|
| `examples/library-files/drugs.csv`, `fragments.csv` | two library files with Compound ID, Batch ID, Name and SMILES columns (40 drugs in a few series of analogues, 26 fragments; one compound is in both, some have two batches, one is a salt) |
| `examples/libraries.csv` | the library list: which file is which library, and its type |
| `examples/storage/plates.csv`, `tubes.csv`, `vials.csv` | lists of Compound IDs for the three built-in storage classes |
| `examples/storage-classes.json`, `external.svg`, `storage/partner-compounds.csv` | an added storage class, its icon and its compounds |

```bash
python -m chemsearch.build --libraries examples/libraries.csv --title "Example collection" \
    --plates examples/storage/plates.csv --tubes examples/storage/tubes.csv --vials examples/storage/vials.csv \
    --storage-classes examples/storage-classes.json --storage external examples/storage/partner-compounds.csv
python -m chemsearch.preview          # opens the browser; stop with Ctrl+C
```

(On Windows, write each command on one line.) Things to try: the IDs `CMP000015, CMP000033` with *Closest analogues*; a similarity search with `CC(C)Cc1ccc(C(C)C(=O)O)cc1` (ibuprofen) at a threshold of 0.3; a substructure search with `Nc1ccc(S(N)(=O)=O)cc1`, then *Common substructure* and *Cluster*; and the PAINS, covalent, library and availability filters under *Advanced options*. The compound IDs, batch IDs and storage lists are invented for the example.

## Build the data, then run

Put the library files (Compound ID, Batch ID and SMILES columns) in a folder, say `library-files`:

```bash
python -m chemsearch.build --make-library-list libraries.xlsx --xlsx library-files/*.xlsx
#   open libraries.xlsx in Excel: fill in Library and Type for each file, save, close
python -m chemsearch.build --libraries libraries.xlsx
python -m chemsearch.preview          # opens the browser; stop with Ctrl+C
```

On Windows, the commands are the same in the Miniforge Prompt, with backslashes in paths (`library-files\*.xlsx`).

- Columns are found by "compound", "batch" and "smiles" in their headers, or by content (readable SMILES; identifiers matching `--id-pattern`, if you give one); the build prints which columns it used for every file and sheet. Any compound ID is accepted; to keep only IDs of one form, give a pattern, e.g. `--id-pattern "^CBK"` for IDs starting with CBK.
- One entry per compound, with all its batch IDs and libraries. Rows to check (invalid SMILES, a compound whose batches have different structures, a batch ID under two compounds, rows without an accepted compound ID) are listed in `deploy/build-report.csv`.
- Without libraries: `python -m chemsearch.build --xlsx library-files/*.xlsx`.
- **Net charge at pH 7.4** (optional): by default the net charge is the formal charge of the structures as stored. To use the charge at physiological pH instead, predict it with ChemAxon's `cxcalc` (a ChemAxon licence is needed) and give the result to the build:

  ```bash
  python -m chemsearch.build --libraries libraries.xlsx --write-structures structures.sdf   # writes the input, then stops
  cxcalc -i "Compound ID" formalcharge -H 7.4 structures.sdf > charge-ph74.txt
  python -m chemsearch.build --libraries libraries.xlsx --charge-ph74 charge-ph74.txt       # plus your other options
  ```

  `structures.sdf` holds each compound's parent structure (largest fragment, as for all properties) with a `Compound ID` field, so counter-ions can't change the predicted charge; `formalcharge -H 7.4` gives the charge of the major species at pH 7.4, and `-i "Compound ID"` labels the results by Compound ID instead of row number. Any Excel/CSV/text table with a Compound ID column and a column with "charge" in its header also works. The build reports how many compounds got a charge; those without one don't pass a filter on it.
- **Storage, i.e. availability** (optional): three storage classes are built in, each with its icon: **01 Plate storage**, **02 Tube storage** and **03 Vial storage**. Give the lists of compounds, one option per class, each with one or more Excel/CSV files that have a Compound ID column (other columns are ignored):

  ```bash
  python -m chemsearch.build --libraries libraries.xlsx \
      --plates plates.csv --tubes tubes.csv --vials vials.csv
  ```

  (On Windows, write it on one line.) Compounds are matched by Compound ID (upper/lower case ignored); the build prints which column it used in each file, how many library compounds each class covers, and how many IDs in the files are in no loaded library (those are left out). A compound can be in several classes. Any of the three options can be left out.
- **Your own storage classes** (optional): to add a class, describe it in a small JSON file and put its icon, an image file you provide (`.svg`, `.png`, `.jpg` or `.webp`; shown at 16 x 16 pixels, so keep it simple), next to that file. `examples/storage-classes.json` with `examples/external.svg` is a working example:

  ```json
  [
   {"code": "external", "name": "External collection", "short": "Partner compounds",
    "description": "Held by a partner site and shipped on request. Agreement needed.",
    "icon": "external.svg"}
  ]
  ```

  Then give the file with `--storage-classes`, and the compounds of each added class with `--storage`, its code first:

  ```bash
  python -m chemsearch.build --libraries libraries.xlsx --plates plates.csv --tubes tubes.csv --vials vials.csv \
      --storage-classes examples/storage-classes.json --storage external partner-compounds.csv
  ```

  `code` (letters, digits, `-`, `_`), `name` and `icon` are required for a new class; `short` and `description` (the hover text) are optional. Added classes are numbered after the built-in ones (04, 05, ...) unless you give a `number`. An entry with the code `plate`, `tube` or `vial` changes that built-in class's texts (and its icon, if you give one). The build writes the classes to `storage-classes.json` and the added icons to `storage-icons/` in the data folder: upload both together with `compounds.db` and `public.env`. Nothing in the app's code or Docker image changes.
- After changing the files, build again and restart: the app notices the new data and rebuilds its search index (a few minutes per 400,000 compounds; the header shows progress). Later starts take a second.

## Run the app on your computer

With the conda environment active (`conda activate compound-explorer`) and the data built, start the app from this folder:

```bash
python -m chemsearch.preview
```

Despite its name, this starts the complete app, not a reduced version: the same site you would put online. It checks the data folder, prints the address, and opens it in your browser (http://127.0.0.1:8000). The very first start builds the search index, and the line under the title shows the progress; later starts take seconds. Leave the terminal window open while you use the app, and stop it with Ctrl+C.

| Option | What it does |
|---|---|
| `--port 8001` | use another port. If the port is already in use, the app picks the next free one by itself and says so. |
| `--data FOLDER` | use a data folder other than `data/`, e.g. to keep several collections side by side |
| `--no-browser` | don't open the browser |

- **Only your computer can open it:** the app listens on `127.0.0.1`. To let other computers use it, run it as a server: see DEPLOY.md.
- **No data yet?** The command says so and names the build command. To try the app at once, build the example data (see above).
- **The collection's name** shown under "Compound Explorer" comes from `--title` of the build. It is stored as the line `CHEM_APP_TITLE=...` in `data/public.env`: to change it, build again with another `--title`, or edit that line and restart the app.
- **New or changed data:** build again and restart the app.

Putting it online (Docker image, any server or hosting platform): see **DEPLOY.md**.

## How each search works

- **ID** – compound IDs or batch IDs (a batch ID finds its compound). Paste several, separated by commas or new lines; *Prefix match* finds every ID starting with the text.
- **Exact** – matches on the standard InChIKey. *Ignore stereochemistry* compares only the connectivity block (first 14 characters), so (S)-ibuprofen and racemic ibuprofen match. Structures InChI cannot handle fall back to canonical SMILES.
- **Similarity** – Tanimoto on Morgan fingerprints, sorted by score, with an adjustable threshold.
- **Substructure** – RDKit SubstructLibrary: a pattern-fingerprint screen followed by atom-by-atom matching, multithreaded. Accepts drawings, SMILES, or SMARTS (choose *SMARTS* as query type for patterns like `[#6]C(=O)[OX2H1]`). Matched atoms are highlighted.

Queries accept SMILES, SMARTS, InChI or a pasted molfile.

*Max results* goes up to 5,000. With long lists, the first 100 structures come with the results and the rest are drawn as you scroll to them, so the page stays quick; responses are compressed.

The page fills the browser window: the search panel on the left (title, status, search tabs, sketcher, *Max results*, **Search**, then the filters under **Advanced options**, click to open), the results on the right. **How to use** (top of the panel, or `/help`) opens a guide to every search and option, written for the people using the site.

Result cards show just the structure and the compound ID, with an icon for each way the compound is stored when the data includes it (**01** source plates, **02** microtubes, **03** vials, and any classes you added; hover or tap an icon for what it means), so many structures fit on screen. Click a structure or its ID to show its details (SMILES, which you can click to copy; the data columns; *Find similar*; *Edit as query*), and click again to hide them. *Expand all* / *Collapse all* does every card at once.

### Property filters and flags

The filters (under **Advanced options**, below the Search button; a badge shows how many are active while it is closed) apply to every search type, before the result limit, so you still get up to the limit of compounds that pass. The **Properties** tab lists all compounds that pass the filters, without a structure query.

- **Rule of 5** (Lipinski 1997): MW ≤ 500, cLogP ≤ 5, H-bond donors (NH + OH) ≤ 5, acceptors (N + O) ≤ 10, counted as in Lipinski's paper. **Rule of 3** (Congreve 2003): MW < 300, cLogP ≤ 3, H-bond donors ≤ 3, acceptors ≤ 3 (RDKit's functional-group-based counts), plus the optional extra criteria from the same paper, ≤ 3 rotatable bonds and TPSA ≤ 60 Å². For each rule, choose *passes* / *fails*, tick the criteria that count (untick to ignore one), and set how many of the ticked criteria may be violated (default: 1 for the Rule of 5, Lipinski's own cut-off; 0 for the Rule of 3). The card details list the violated criteria with their values. API: `ro5_criteria`, `ro5_max_violations`, `ro3_criteria`, `ro3_max_violations` (`ro3_extended` still works).
- **Ranges**: heavy atoms, molecular weight, cLogP (Wildman–Crippen), aromatic rings, aliphatic rings, fraction Csp3, net charge. The net charge is the **predicted net charge at pH 7.4** when the data was built with `--charge-ph74` (API field `charge_ph74`; compounds without a prediction don't pass), otherwise the **formal charge as stored** (field `charge`; e.g. a carboxylic acid drawn as COOH counts 0). The filter's label on the page says which.
- **Libraries** (when the data was built with a library list): tick libraries, or a whole library type, to keep compounds in any of them.
- **Availability** (when the data was built with storage files): tick storage classes (01 source plates, 02 microtubes, 03 vials, and any you added) to keep compounds stored in any of them, e.g. only those that can be dispensed from source plates. API: `"storage": ["plate", "tube"]` (the class codes).
- **PAINS** (RDKit's PAINS A/B/C patterns) and **covalent groups** (acrylamides and other Michael acceptors, vinyl sulfones, α-halo carbonyls, epoxides, aziridines, β-lactams, sulfonyl fluorides, acyl/sulfonyl chlorides, iso(thio)cyanates, cyanamides, alkyl bromides/iodides, and the reversible aldehydes, α-ketoamides and boronic acids): *exclude*, *only*, or *any*. Flagged compounds carry a **PAINS** or **Covalent** badge on their card; the details name the pattern or group. The covalent list is `COVALENT_GROUPS` in `chemsearch/props.py`, easy to edit. Note that these are structural alerts: e.g. steroid enones count as (weak) Michael acceptors.

All properties are calculated on the parent structure (the largest fragment), so counter-ions and solvents don't change MW, logP or charge (a carboxylate drawn as a sodium salt has charge −1). They are calculated once, while the index is built: this makes the build about 2.7 times slower than without them (measured: 103 s instead of 38 s per 100,000 compounds on 2 cores), and filtering itself takes milliseconds. The card details and the CSV export include all properties.

### Common substructure (MCS) view

Tick **Common substructure** above any set of results (ID, exact, similarity or substructure; up to 1,000 compounds). The app finds the maximum common substructure (MCS) of the compounds shown, highlights it in teal in every card, and redraws all compounds so the MCS atoms sit in exactly the same positions: same orientation, same size, easy to compare substituents. The bar above the results shows the MCS size, how many compounds contain it, and its SMARTS, with *Copy SMARTS* and *Search with it* (runs a substructure search for the MCS).

- **in all compounds / ≥ 90% / ≥ 75% / ≥ 50%**: how many of the results must contain the MCS. One unusual compound can shrink the MCS to a single ring; lowering this ignores such outliers (they are tagged *not in MCS* and drawn normally).
- **whole rings** (on by default): ring atoms only match ring atoms and rings are never split, which gives chemically meaningful cores. Untick it to allow partial rings and chains.
- **Common core panel** (below the Search button): the MCS on its own, in the same orientation as the cards, with an R vector on every atom where at least one compound has a substituent, numbered R1, R2, … clockwise from the top. Under it, how many compounds have a substituent at each position (e.g. *R2 46/100*). Ring atoms count fused rings as substituents, so a vector there can also mean "a ring is fused here". Each vector points the way the substituent points in the cards.
- **Pharmacophore** (in the core panel, on by default): a consensus 2D pharmacophore of the results, drawn on the core. Feature types are RDKit's standard definitions (`BaseFeatures.fdef`): H-bond donor (green), H-bond acceptor (red), positive ionizable (blue), negative ionizable (magenta), aromatic ring (violet) and hydrophobic (amber; Cl, Br and I are added as hydrophobic).
  - *On the core*: aromatic and hydrophobic ring regions are shaded circles, and donors, acceptors and charged atoms get a coloured ring. Each is drawn in proportion to the share of compounds that have it there (an indole NH stops being a donor once the N is substituted).
  - *At each R position*: a row of dots beyond the R label, one per feature type found in the substituents there, sized by how often (share of the compounds with a substituent at that position). Each substituent atom is assigned to the R position it hangs off.
  - Hover any marker for the exact numbers. The table under the picture lists the same per position, with the median distance from the core in bonds (e.g. *Pos 33% · 5b*: a basic group five bonds out in a third of the substituents). The selector hides features rarer than 10/25/50/75%.
  - This summarises where features occur across the result set; it is not a 3D pharmacophore model or an activity analysis.
- The MCS compares elements and bond orders; charges, isotopes and stereochemistry are ignored.
- Searching for an MCS gets harder with more, and more diverse, compounds. It stops after `CHEM_MCS_TIMEOUT` seconds (default 10) and uses the largest common substructure found by then; the bar says when that happened. In tests on NCI compounds, 18 indoles took 0.04 s, 12 steroids 0.4 s and 391 pyridines 0.5 s; the ≥ 50% setting is slower (8 s for those 391).

## Search index

The search index (fingerprints, substructure screens, InChIKeys and properties) is built from the data folder at the first start after a build, using all CPU cores, and saved in the data folder (`.chemsearch_cache`). Measured on 100,000 NCI compounds: 103 s on 2 cores, with identical results on any number of cores; restarts load it in about a second. Expect memory use on the order of 1 GB per million compounds (estimate). Compounds whose SMILES RDKit can't read are skipped and counted in the header. `CHEM_WORKERS=2` (environment variable) limits the cores used.

## Limits for a public site

Every input is bounded, so one oversized request cannot keep the server busy: request bodies up to 4 MB, ID lists up to 2 MB of text, query structures up to 400 atoms, and SMILES to draw up to 2,000 characters. The expensive requests (substructure search, common substructure, clustering, closest analogues) share `CHEM_HEAVY_SLOTS` slots (default 4): further ones wait up to 15 s and are then answered with "The server is busy" (HTTP 503). The time limit of the common substructure is `CHEM_MCS_TIMEOUT`; a request can ask for less, not more.

## API

All searches can also be used from scripts; interactive documentation at `/docs` while the app runs.

```
GET  /api/search/id?q=CBK000123,B000123-01&partial=false&limit=100&filters={...}
POST /api/search/id            {"q": "CBK000123\nB000123-01", "partial": false, "limit": 100, "filters": {...}, "analogues": 5, "analogue_threshold": 0.7}   (long ID lists; analogues: closest analogues per ID, 0-50, with Tanimoto >= analogue_threshold)
POST /api/search/exact         {"structure": "...", "ignore_stereo": false, "filters": {...}}
POST /api/search/similarity    {"structure": "...", "threshold": 0.7, "limit": 100, "filters": {...}}
POST /api/search/substructure  {"structure": "...", "format": "auto|smiles|smarts|molblock", "use_chirality": false}
POST /api/search/properties    {"filters": {"libraries": ["..."], "ro3": "pass", "ro3_criteria": ["mw", "hbd", "hba"],
                                "ro3_max_violations": 0, "pains": "exclude"}, "limit": 100}
POST /api/draw                 {"smiles": ["...", "..."], "query": "...", "format": "auto"}   (drawings, up to 200 per call)
POST /api/mcs                  {"smiles": ["...", "..."], "threshold": 1.0, "complete_rings": true}
POST /api/cluster              {"ids": ["CBK000123", "..."], "threshold": 0.6}   (Taylor-Butina, Morgan fingerprints)
GET  /api/status
```

## Notes

- The structure sketcher is [JSME](https://jsme-editor.github.io/) (BSD licence, see `chemsearch/static/jsme/LICENSE.txt`), bundled with the app, so it works without internet access. The page loads its fonts from Google Fonts; offline it falls back to system fonts.
- The app is read-only: there is no login, so everything in the data folder is visible to anyone who can open the page. Build only with data you want to show.
