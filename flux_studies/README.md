# Flux production and studies

The production calculator is compute_flux.py with FluxCalculatorLoop.cxx/.h.
Build with `make -C "$CCNUEROOT/flux_studies" -B libFluxLoop.so`
in the configured ROOT/PlotUtils environment.

grid/ contains grid preparation, execution and validation.
assets/ contains the five inputs copied from the saved full-production bundle;
SHA256SUMS records their hashes. Grid preparation defaults to these inputs.
LE and ME pull-table paths can still be overridden explicitly.
See grid/README.md for packaging and submission instructions.

For the local launcher, set FLUX_OUTPUT_DIR explicitly, for example:
`FLUX_OUTPUT_DIR=/path/to/new/output bash flux_studies/run_compute_flux.sh LE1 e -1`

independent_studies/ contains ongoing analysis and diagnostic scripts.
Keep generated study results outside this source directory.
Generated dictionaries, compiled libraries, objects and caches are not tracked.

Syntax, packaging tests and compilation do not replace a grid pilot or
physics-output validation for a new production.
