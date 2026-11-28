"""Small tested policy helper; no change to production files or tune constants."""
import math

SCOPES=('none','all','qe_only','qe_only_legacy_threshold')

def scope_weight(universe,scope,legacy_weight=None):
    if scope not in SCOPES:raise ValueError(scope)
    baseline=float(universe.GetStandardWeightV4p3p0())
    if scope=='none' or (scope!='all' and int(universe.mc_intType)!=1):
        factor=1.
    elif scope=='qe_only_legacy_threshold':
        if legacy_weight is None:raise ValueError('Legacy-threshold getter required')
        factor=float(legacy_weight(universe))
    else:factor=float(universe.GetFSIWeight(1))
    if not math.isfinite(baseline) or not math.isfinite(factor):raise RuntimeError('Nonfinite scope-study weight')
    if factor<0:raise RuntimeError('Negative FSI factor')
    return baseline*factor
