#!/usr/bin/env bash
set -euo pipefail
cd "${CCNUEROOT:?Set CCNUEROOT}/oscillations"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
BASE="${1:-/exp/minerva/data/users/qvuong/surfaces/lambda_scans/p8_LEME_legacy_$(date +%Y%m%d_%H%M%S)}"
mkdir -p "$BASE"
run_case() {
  local mode=$1 case_name=$2 n=$3
  shift 3
  local name="${mode}_${case_name}_Nprof${n}"
  python -u studies/lambda_scan.py \
    --hist-config-tag "p8_LEME_generalized_${mode}_v1" \
    --profile-n-universes "$n" --skip-bf \
    --out "$BASE/${name}.csv" "$@" \
    2>&1 | tee "$BASE/${name}.log"
}
# Check the actual ROOT loading, covariance, universe count and sample masks first.
for mode in ratio direct; do
  python -u studies/lambda_scan.py --check-only \
    --hist-config-tag "p8_LEME_generalized_${mode}_v1" \
    --profile-n-universes 1000 --exclude None --mask none \
    2>&1 | tee "$BASE/${mode}_check.log"
done
python -u studies/lambda_scan.py --check-only \
  --hist-config-tag p8_LEME_generalized_ratio_v1 \
  --profile-n-universes 1000 --exclude ratio --mask ratio \
  2>&1 | tee "$BASE/ratio_excluded_check.log"
python -u studies/lambda_scan.py --check-only \
  --hist-config-tag p8_LEME_generalized_ratio_v1 \
  --profile-n-universes 1000 --exclude nonratio --mask nonratio --profile-only ratio \
  2>&1 | tee "$BASE/ratio_only_check.log"
for N in 5 10 20 30 35 40 45 50 55 60 65 70 75 80 85 90 100 150 200 300 500 750 1000; do
  run_case ratio profileAll "$N" --exclude None --mask none
  run_case ratio excludeRatio_maskRatio "$N" --exclude ratio --mask ratio
  run_case direct profileAll "$N" --exclude None --mask none
  run_case ratio profileOnlyRatio "$N" --exclude nonratio --mask nonratio --profile-only ratio
done
printf 'Outputs: %s\n' "$BASE"
