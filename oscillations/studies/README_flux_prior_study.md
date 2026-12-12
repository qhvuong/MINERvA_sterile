# Normalized flux prior: K and scale studies

Study scripts and documentation live in `oscillations/studies/`; the shared
mathematical helper remains in `tools/FluxPriorStudy.py`.

This is an additive study. It does not alter stitching, prediction templates,
production fitting, existing plots, ROOT inputs, or histogram JSONs.

## Questions answered

1. At **s=1**, does scanning every retained K produce an L-like residual/pull
   trade-off? How much nominal covariance is removed by truncation?
2. With **all modes**, how do residual, pull penalty and goodness of fit vary
   with flux standard-deviation scale s?
3. Which scale is preferred by a properly normalized Gaussian marginal
   likelihood? Is it an interior solution or a scan-boundary limit?
4. Are conclusions different at the null and at the saved sterile best point?
5. Do optional oscillation refits move the best point or change Delta chi2?
6. Does leave-one-sample-out prediction favor a similar scale, keeping all
   recorded cross-sample correlations? Do conditional Gaussian toys recover
   injected scales?

The default performs fixed-prediction scans. It does not silently re-optimize
oscillation parameters, choose an analysis configuration, or report significance.

## Definitions

Let C be the nonflux **residual** covariance, including the production joint
statistics and externally supplied elastic measurement blocks. Let A contain
the residual Flux universe shifts, delta(data)-delta(MC), with all active bins.
Use B=(A-mean(A))^T/sqrt(N). Check B B^T against full ROOT covariance minus C.
No fitted overall normalization, covariance jitter, 1000-universe assumption,
elastic exclusion, ratio exclusion, or LE/ME/channel-name filter is applied.

With C=L L^T, form L^-1 B=U diag(sigma) V^T. The retained unscaled response
is B_K=L U_K diag(sigma_K). All K use the **same** basis and descending order.
The threshold is eps * max(matrix.shape) * sigma_max. We save eigenvalues and
threshold rather than assuming numerical rank equals physically constrained modes.

For r=data-prediction, minimize

    Q(a;K,s) = (r-B_K a)^T C^-1 (r-B_K a) + ||a||^2/s^2.

The standard-normal pull is z=a/s. The residual and ||z||^2 are saved separately.
At s=1, ||a||^2=||z||^2. The L-curve uses log sqrt(residual chi2) versus log ||a||,
so its vertical norm does not change definition while s changes. K=0 and s=0
are exact zero-response baselines and are omitted from logarithmic curves.

The analytically minimized quadratic equals r^T (C+s^2 B_K B_K^T)^-1 r.
The marginal objective adds log det(C+s^2 B_K B_K^T)-log det(C), computed stably
as sum log(1+s^2 sigma_k^2). This is minus twice the Gaussian log marginal
likelihood, omitting constants fixed within the same dataset. See Rasmussen
and Williams, Gaussian Processes for Machine Learning, ch. 5:
https://gaussianprocess.org/gpml/chapters/RW5.pdf

Optimizing the quadratic alone favors ever weaker constraints. Evidence adds
the covariance-volume term. It is a different criterion from an L-curve corner.
Evidence comparisons across different K are comparisons of different truncated
prior models. Absolute scores across direct/ratio datasets are not comparable.

At s=1 and full K, the quadratic must match the existing full ROOT-covariance
null chi2. If a matching saved normalized fit is supplied, its null, best-point
prediction and best chi2 must also close. All active ranges must exhaust the
stitched vector in the ROOT order. Hidden ratio numerator/denominator source
histograms are not counted as extra data. New ME electron/ratio samples enter
automatically once present in the new stitched ROOT file and its matching JSON.

## Install

Run in the usual oscillation analysis environment:

```bash
cd "$CCNUEROOT"
unzip flux_prior_study_v2.zip -d /tmp/flux_prior_study_v2
python /tmp/flux_prior_study_v2/flux_prior_study_update/install.py \
  --repo "$CCNUEROOT" --apply
```

The installer tests against your existing normalized-prior driver before copying
new files. It refuses to overwrite a different existing study. No Git or job
operations occur. Dependencies: numpy, scipy, matplotlib; ROOT/PlotUtils for
loading actual production files and optional oscillation refits.

## First run: both current combinations

```bash
cd "$CCNUEROOT/oscillations"
export OPENBLAS_NUM_THREADS=1
STUDY_OUT="/exp/minerva/data/users/qvuong/studies/flux_prior_K_scale_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$STUDY_OUT"

for MODE in direct ratio; do
  TAG="p8_LEME_generalized_${MODE}_v1"
  python -u studies/study_flux_prior.py \
    --hist-config-tag "$TAG" \
    --saved-fit "plots/${TAG}_all_bins_K116_s1_residual_fit.json" \
    --output-dir "$STUDY_OUT/$MODE" \
    --conditional-prediction --toys 200 \
    > "$STUDY_OUT/${MODE}.log" 2>&1 || break
done
```

The K116 text above identifies the existing saved files; the study itself
infers rank and sample count. For a new combination/tag use its actual saved
summary, or omit --saved-fit for null-only diagnostics. Explicit --root-file
and --hist-config override tag-derived inputs. We do not read the input-set
JSON as if every listed source were already in the stitched file: ROOT and its
histogram mapping are the authoritative test dataset.

Defaults: scale range 0.05--64 logarithmically, 161 positive-grid points plus
exact s=0 and s=1; every integer K=0..rank at s=1. The marginal scale search
checks all sampled local minima, refines them, and checks the interval near zero.
It is a numerical grid/refinement search, not a proof of a unique global optimum.
A maximum-range optimum requires extending --scale-max. The scale L-curve is
also evaluated at doubled grid density to reveal corner instability. Increase
--scale-points and compare if multiple peaks or grid dependence occur.

## Optional oscillation refits

First inspect the diagnostics; then rerun in a **new output directory**, adding
selected settings. For the current rank=116 combination, an illustrative grid is:

```bash
python -u studies/study_flux_prior.py \
  --hist-config-tag p8_LEME_generalized_direct_v1 \
  --saved-fit plots/p8_LEME_generalized_direct_v1_all_bins_K116_s1_residual_fit.json \
  --output-dir "$STUDY_OUT/direct_refits" \
  --refit-k 0,5,10,20,30,40,60,80,100,full \
  --refit-scales 0.5,1,2,4,8
```

Use --refit-k all for every integer K, including zero. This invokes the full
production multistart oscillation search per point and can take substantial time.
K above the actual rank is rejected. No scale is automatically declared nominal.
Repeat for the ratio tag and matching saved file in a separate output directory.
The driver evaluates the existing normalized-prior solver at both fixed points
before each refit and checks its agreement with the study equations. The same
production parameter bounds and physical-objective guard are used. The null and
saved best point are retained as candidate fallbacks if the optimizer does worse;
this is reported, never hidden. It does not prove global optimizer convergence.

A per-setting refit of the quadratic also minimizes the marginal objective in
the physics parameters because the determinant term is constant in those
parameters **under the fixed-response/fixed-covariance approximation used here**.
The minimum over the requested scale-refit grid is recorded as a grid result,
not a continuous joint optimum. K and scale scans are separate, not a full K*s
search. Results are checkpointed after each completed refit.

## Outputs in each mode directory

- `study_results.json`: input/code hashes, full sample inventory, rank, all scan
  values, scale-search candidates, nominal/corner/evidence snapshots, per-sample
  contributions, limitations, toys, and any refits.
- `study_inputs.npz`: exact data, null and saved best predictions, nonflux/full
  covariance, residual shifts and singular values for reproducibility.
- `null_K_scan.csv`, `null_scale_scan.csv`; matching `saved_best_fixed_*` files
  if supplied. Columns include total chi2, residual chi2, pull penalty,
  unscaled/standardized norms, logdet term and effective flux degrees of freedom.
- `k_scan.png/pdf`, `scale_scan.png/pdf`: total objective, residual/penalty,
  L-curve and marginal objective, explicitly labeled **fixed prediction**.
- `mode_eigenvalues.png/pdf`.
- Optional `*_conditional_prediction.json` and `conditional_prediction.png/pdf`.
- Optional `refit_summary.csv`, `refit_k.png/pdf`, `refit_scale.png/pdf`:
  reoptimized objectives, L-curve, Delta chi2 and oscillation parameters.

The per-sample chi2 terms sum to the global quadratic using the full inverse
covariance. They can be negative and are not independent chi-squares. Conditional
prediction uses log p(all)-log p(training) with full cross covariance, not
independent block fits. The summed leave-one-sample-out score is a predictive
diagnostic, not a replacement joint likelihood or independent repeated data.

## Interpretation and next decisions

- Retaining fewer K at s=1 removes nominal uncertainty directions; normalization
  is preserved for the retained modes, not for the complete published covariance.
- K is tied to this sample combination and whitened basis. Do not equate it to
  the historical raw-universe Nprof or interpret every numerical mode as a knob.
- A discrete K curve need not be L-shaped. Curvature candidates exclude endpoints
  and repeated points, but can still be noisy, ambiguous or physically irrelevant.
  Inspect competing peaks and the curve. No calibrated automatic K choice exists
  in this package; no elbow is forced.
- Scale fitting is conditional on the mean model, detector/interaction modeling,
  and the fixed recorded residual covariance and response. It is not a physical
  flux-uncertainty measurement. Compare null, saved sterile point and refits.
- Scale recovery toys generate both correlated nonflux and flux fluctuations
  using the recorded covariance. They fix the mean model/response and estimate
  scale recovery only. They are **not** oscillation significance or coverage toys.
- If K or scale is selected using these same data, the full selection and fitting
  algorithm must be repeated in the final significance toys. Avoid selecting a
  hyperparameter from the null and treating it as independently known afterward.
- Keep direct and ratio results separate: they reuse overlapping data. The
  differences in their preferred scales are diagnostics, not independent evidence.

## Validation

15 ROOT-free tests cover dense covariance inversion, explicit Gaussian density,
normal-equation pulls, N versus N-1 normalization, universe duplication and shift
invariance, nested K behavior, scale/lambda mapping, an analytic one-mode optimum
and both boundaries, conditional prediction with cross covariance, invalid
covariances, rank zero, changes of bin units, arbitrary/future sample names,
CLI/output protection, plot creation, existing-driver parity, and toy behavior.
Actual ROOT input loading and physical templates must pass the runtime closure
checks on GPVM; local tests do not claim to have run your production files.
