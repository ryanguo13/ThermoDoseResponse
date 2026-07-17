#!/usr/bin/env sh
# Fetch the Kubota2012 insulin→AKT SBML model from BioModels and verify its checksum.
# The model is NOT redistributed in this repo (non-curated, license unconfirmed — see source.md);
# this script pulls it locally on demand. Run from anywhere.
set -eu
DIR=$(cd "$(dirname "$0")" && pwd)
URL="https://www.ebi.ac.uk/biomodels/model/download/MODEL1204060000?filename=MODEL1204060000_url.xml"
OUT="$DIR/MODEL1204060000_url.xml"

echo "Fetching Kubota2012 SBML from BioModels ..."
curl -sL --fail -o "$OUT" "$URL"

echo "Verifying SHA-256 ..."
( cd "$DIR" && shasum -a 256 -c SHA256SUMS )

echo "OK -> $OUT"
