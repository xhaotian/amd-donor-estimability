#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${GEO_DIR:?directory of public files}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for f in nuclei.tsv.gz retina.tsv source_link.tsv; do
    [[ -f reference/$f ]] || { echo "Extract Reference_Data.zip beside run.sh: missing reference/$f" >&2; exit 1; }
done
py=${PYTHON:-python};model=${MODEL_PYTHON:-python}
[[ ! -e rebuild ]] || { echo 'Use a fresh extraction.'; exit 1; }
"$py" scripts/rebuild.py retina
"$py" scripts/rebuild.py choroid
"$py" scripts/choroid_diagnostics.py
"$py" scripts/omission.py
for route in retina artery choriocapillaris vein pericyte; do "$model" scripts/models.py "$route"; done
"$py" scripts/results.py
