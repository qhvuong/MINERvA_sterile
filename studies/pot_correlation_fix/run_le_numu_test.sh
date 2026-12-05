#!/bin/bash
set -euo pipefail

# Run in a normal configured analysis shell on GPVM. No grid submission.
KIT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
: "${CCNUEROOT:?Source your normal analysis setup first}"
RF=/exp/minerva/app/users/rhowell/AL9_test/CC-NuE-XSec/flux_studies
QF=/exp/minerva/app/users/qvuong/FluxAna
OUT=${1:?Usage: bash run_le_numu_test.sh OUTPUT_DIRECTORY [LE1|LE13C] [NFILES|all]}
SAMPLE=${2:-LE1}
NFILES=${3:-1}
case "$SAMPLE" in
  LE1) FILELIST="$CCNUEROOT/file_option/playlist_mcle1p8.txt" ;;
  LE13C) FILELIST="$CCNUEROOT/file_option/playlist_mcle13Cp8.txt" ;;
  *) echo 'This launcher supports LE1 or LE13C numu only' >&2; exit 2 ;;
esac
mkdir -p "$OUT"
test -f "$FILELIST"
SUBSET="$OUT/playlist_mc${SAMPLE,,}p8_POTtest_${NFILES}.txt"
python "$KIT/prepare_test_filelist.py" \
  --input "$FILELIST" --output "$SUBSET" --count "$NFILES"
for name in "${SAMPLE}_numu_baseline.root" "${SAMPLE}_numu_POTfixed.root" "${SAMPLE}_validation.json"; do
  if [ -e "$OUT/$name" ]; then
    echo "Output exists: $OUT/$name; use a fresh output directory" >&2
    exit 2
  fi
done

COMMON=(
  --FHC --nu_flavor mu --nu_helicity -1 \
  --filelist "$SUBSET" --use_meta_tree --calc_errors \
  --n_universes 1000 --beam_universe_offset 509 \
  --source-pot-csv "$QF/LE_BeamFocus_dial_pulls_1000.csv" \
  --common-me-pot-csv "$RF/ME_BeamFocus_dial_pulls_1000.csv" \
  --source-pot-response 0.02 --target-pot-response 0.02
)

OPENBLAS_NUM_THREADS=1 python -u "$KIT/compute_flux_pot_fixed.py" \
  "${COMMON[@]}" --pot-test-baseline \
  --output_file "$OUT/${SAMPLE}_numu_baseline.root"

OPENBLAS_NUM_THREADS=1 python -u "$KIT/compute_flux_pot_fixed.py" \
  "${COMMON[@]}" \
  --output_file "$OUT/${SAMPLE}_numu_POTfixed.root"

OPENBLAS_NUM_THREADS=1 python -u "$KIT/validate_fixed_output.py" \
  --original "$OUT/${SAMPLE}_numu_baseline.root" \
  --fixed "$OUT/${SAMPLE}_numu_POTfixed.root" \
  --report "$OUT/${SAMPLE}_validation.json"
