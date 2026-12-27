#!/bin/sh
# Fetches the 404 raw photos (2.1 GB), five at a time, and resumes where it stopped.
cd "$(dirname "$0")" && mkdir -p raw && tail -n +2 photos.csv | tr -d '\r' | cut -d, -f3 | xargs -P 5 -n 1 sh -c 'f=raw/$(basename "$0"); [ -s "$f" ] || { curl -sfL --retry 3 -o "$f.part" "$0" && mv "$f.part" "$f"; }'
ls raw | grep -c 'tif$'
