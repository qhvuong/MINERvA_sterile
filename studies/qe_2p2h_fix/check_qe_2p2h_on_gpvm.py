#!/usr/bin/env python3
"""Check real-event full weights against MAT low-recoil component ratios."""
import argparse
import json
import math
from pathlib import Path
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo', type=Path, required=True)
    ap.add_argument('--playlist', default='me6A_p8')
    ap.add_argument('--max-events', type=int, default=100000)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    sys.argv = [sys.argv[0]]
    sys.path.insert(0, str(args.repo.resolve()))
    from tools import Utilities
    from tools import SystematicsUniverse as su
    assert su.USE_MNVTUNE_V4P3P1, 'Configure v4.3.1 before this test'
    assert hasattr(su.Universe2p2h, '_low_recoil_2p2h_applies'), 'Install fix first'
    chain = Utilities.fileChain(args.playlist, 'mc', 'MAD', None, 0, 1)
    groups = su.GetAllSystematicsUniverses(chain, False, exclude=['all'])
    cv = groups['cv'][0]
    varied = [su.Universe2p2h(chain, i) for i in (1, 2, 3)]
    counts = {1: 0, 8: 0}
    qe_nonunity = 0
    largest = 0.
    examples = []
    for entry in range(min(chain.GetEntries(), args.max_events)):
        cv.SetEntry(entry); cv.ResetWeight()
        interaction = int(cv.mc_intType)
        if interaction not in counts or counts[interaction] >= 20 or cv.mc_targetZ < 2:
            continue
        if not all(math.isfinite(float(x)) for x in (cv.Getq0True(), cv.Getq3True())):
            continue
        nominal_component = float(cv.GetLowRecoil2p2hWeight())
        if not math.isfinite(nominal_component) or nominal_component == 0:
            continue
        nominal = float(cv.GetWeight(False))
        if not math.isfinite(nominal): raise RuntimeError('Nonfinite nominal weight')
        if nominal == 0: continue  # zero FSI weights do not test a nonzero variation
        for variation, u in zip((1, 2, 3), varied):
            u.SetEntry(entry); u.ResetWeight()
            raw = float(u.GetLowRecoil2p2hWeight())
            actual = float(u.GetWeight(False))
            expected = nominal * raw / nominal_component
            if not all(math.isfinite(x) for x in (raw, actual, expected)):
                raise RuntimeError(f'Nonfinite variation at {entry}, variation {variation}')
            largest = max(largest, abs(actual - expected))
            if not math.isclose(actual, expected, rel_tol=1e-9, abs_tol=1e-12):
                raise RuntimeError(f'entry={entry} intType={interaction} variation={variation}: '
                                   f'actual={actual}, expected={expected}, raw_component={raw}')
            if interaction == 1 and variation == 3 and not math.isclose(raw, 1., rel_tol=1e-8):
                qe_nonunity += 1
                if len(examples) < 5:
                    examples.append(dict(entry=entry, cv=nominal, varied=actual,
                                         raw_component=raw, expected=expected))
        counts[interaction] += 1
        if all(n >= 20 for n in counts.values()): break
    if not all(n > 0 for n in counts.values()) or qe_nonunity == 0:
        raise RuntimeError(f'Insufficient coverage: {counts}, nonunity QE variation3={qe_nonunity}')
    result = dict(passed=True, playlist=args.playlist, files=1,
                  checked_events_by_intType=counts, nonunity_qe_variation3_events=qe_nonunity,
                  maximum_absolute_weight_difference=largest, examples=examples,
                  scope='Finite-kinematics nuclear QE/MEC events with nonzero nominal weights; all three variations. Nonfinite safeguards tested separately by installer.')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as f: json.dump(result, f, indent=2); f.write('\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__': main()
