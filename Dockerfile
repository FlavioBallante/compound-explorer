# Image of the Compound Explorer. It contains ONLY the code: no compound data, so it can be public.
# The data folder (made by `python -m chemsearch.build`) is attached when the container starts, mounted at
# /home/app/data, and found there by the app (see DEPLOY.md).
# Runs as user ID 1000 and listens on port 8000.
FROM python:3.12-slim

LABEL org.opencontainers.image.title="Compound Explorer" \
      org.opencontainers.image.description="Search and compare a compound collection (code only, no data)" \
      org.opencontainers.image.authors="Flavio Ballante <flavio.ballante@ki.se>" \
      org.opencontainers.image.vendor="Chemical Biology Consortium Sweden (CBCS-KI), Karolinska Institutet"

ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 \
    CHEM_DATA_SEARCH=/home/app/data
# System libraries RDKit's drawing module links against (X11 render libraries, and expat for its fonts;
# newer slim base images no longer include expat)
RUN apt-get update && apt-get install -y --no-install-recommends libxrender1 libxext6 libexpat1 \
    && rm -rf /var/lib/apt/lists/*

RUN useradd --create-home --uid 1000 --shell /bin/bash app
WORKDIR /home/app

COPY deploy/requirements.txt ./requirements.txt
RUN pip install --no-cache-dir -r requirements.txt
# Fail the build here, not at start-up, if a library RDKit needs is missing
RUN python -c "from rdkit import Chem; from rdkit.Chem.Draw import rdMolDraw2D; from rdkit.Chem import rdFMCS, rdDepictor, AllChem; print('RDKit OK')"

COPY --chown=1000:1000 chemsearch ./chemsearch
COPY --chown=1000:1000 deploy/start-script.sh ./start-script.sh
# Built on Windows, the script may have CRLF line endings or lose its executable bit: fix both
RUN sed -i 's/\r$//' ./start-script.sh && chmod 755 ./start-script.sh
# Empty mount point for the data folder
RUN mkdir -p /home/app/data && chown 1000:1000 /home/app/data

USER 1000
EXPOSE 8000
ENTRYPOINT ["./start-script.sh"]
