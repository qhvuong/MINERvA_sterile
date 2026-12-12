#!/usr/bin/env bash
set -euo pipefail
cd "${CCNUEROOT:?Set CCNUEROOT}/oscillations"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
OUT="${1:-/exp/minerva/data/users/qvuong/studies/legacy_Nprof40_fits_$(date +%Y%m%d_%H%M%S)}"
mkdir -p "$OUT"
run_case() {
  local mode=$1 name=$2 exclude=$3 action=$4
  local extra=()
  if [[ "$action" == check ]]; then extra=(--check-only); fi
  python -u fitData.py \
    --hist-config-tag "p8_LEME_generalized_${mode}_v1" \
    --profile-flux --profile-n-universes 40 --lam 1 \
    --exclude "$exclude" --mask none --seed 19341 \
    --plots-dir "$OUT/$name" "${extra[@]}" \
    2>&1 | tee "$OUT/${name}_${action}.log"
}
# Test all ROOT inputs and old Statistics agreement before starting any fit.
run_case direct direct_all None check
run_case ratio ratio_all None check
run_case ratio ratio_not_profiled ratio check
run_case direct direct_all None fit
run_case ratio ratio_all None fit
run_case ratio ratio_not_profiled ratio fit
printf 'Outputs: %s\n' "$OUT"
