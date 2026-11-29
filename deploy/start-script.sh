#!/bin/sh
# Start script of the Docker image (sits in the image's WORKDIR). The app listens on port 8000.
set -e
exec uvicorn chemsearch.app:app --host 0.0.0.0 --port 8000 --proxy-headers --forwarded-allow-ips="*"
