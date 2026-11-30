#!/usr/bin/env python3
"""Read-only installed-universe test of shared reco state in eventSelection.

Install at studies/fsi/check_universe_order.py and run in the analysis shell.
All universes are constructed and traversed in production order. By default,
the first and last universe in each band are checked against fresh calculations.
Only CV/vertical universes are compared: random lateral resolutions are not
re-drawn and mistaken for an ordering effect. Production files are never edited.
"""
import argparse
import ast
import bisect
import csv
import hashlib
import inspect
import json
import math
import sys
from collections import Counter
from pathlib import Path


def reset(u, entry):
    u.SetEntry(entry)
    u.ResetWeight()
    u.__dict__.pop('_cached_new_true_l_over_e', None)


def close(a, b):
    if a is None or b is None:
        return a is b
    return math.isfinite(a) and math.isfinite(b) and math.isclose(
        a, b, rel_tol=1e-10, abs_tol=1e-12)


def safe_value(x):
    return x if x is None or math.isfinite(x) else str(x)


def cached_pass(order, entry, kin, classifier, tracked, capture):
    """The production shared-state rule; capture does not recalculate anything."""
    result = {}
    last_calculated = None
    last_calculation_ok = None
    for index, key, u in order:
        u.LoadTools(kin, classifier)
        reset(u, entry)
        if not u.IsVerticalOnly():
            last_calculation_ok = kin.CalculateKinematics(u)
            classifier.Classify(u)
            last_calculated = key
        if key in tracked:
            result[key] = capture(u, kin, classifier, last_calculated,
                                  last_calculation_ok)
    return result


def factory_for_test(SU, mode):
    source = inspect.getsource(SU.GetAllSystematicsUniverses)
    if mode == 'current':
        return SU.GetAllSystematicsUniverses, source, 0
    # Undo only the exact earlier suggested sort, in a private function copy.
    # Do not remove other sorts or alter the module / filesystem.
    tree = ast.parse(source)
    expected = ast.parse('universes.sort(key=lambda u: '
                         '(0 if u.ShortName() == "cv" else '
                         '1 if u.IsVerticalOnly() else 2))').body[0]
    removed = 0
    body = []
    for node in tree.body[0].body:
        if ast.dump(node, include_attributes=False) == ast.dump(
                expected, include_attributes=False):
            removed += 1
        else:
            body.append(node)
    if removed > 1:
        raise RuntimeError('Multiple matching sorts; inspect source')
    tree.body[0].body = body
    namespace = dict(vars(SU))
    exec(compile(ast.fix_missing_locations(tree), '<private-order-test>', 'exec'), namespace)
    return namespace['GetAllSystematicsUniverses'], source, removed


def main():
    p = argparse.ArgumentParser(add_help=False, description=__doc__)
    p.add_argument('--order-output', required=True)
    p.add_argument('--order-max-events', type=int, default=300)
    p.add_argument('--order-per-band', type=int, default=2,
                   help='Representative CV/vertical universes per band; 0 means all.')
    p.add_argument('--order-factory', choices=['current', 'before-suggested-sort'],
                   default='current')
    p.add_argument('--order-help', action='help')
    opts, remaining = p.parse_known_args()
    if opts.order_max_events < 1 or opts.order_per_band < 0:
        p.error('Invalid event limit or per-band count')
    sys.argv = [sys.argv[0]] + remaining
    repo = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(repo))
    import ROOT
    from config.AnalysisConfig import AnalysisConfig as AC
    from config import CutConfig, SystematicsConfig as SC
    from tools import SystematicsUniverse as SU, Utilities
    from tools.KinematicsCalculator import KinematicsCalculator
    from tools.EventClassification import EventClassifier
    from tools.PlotLibrary import PLOT_SETTINGS

    ROOT.gROOT.SetBatch(True)
    if AC.grid or AC.is_pc or SC.USE_SWAPPED or AC.skip_2p2h:
        raise RuntimeError('Use local ordinary unswapped MC, without skip_2p2h')
    if abs(int(SC.AnaNuPDG)) != 14 or AC.data_types != ['mc']:
        raise RuntimeError('Use CCNuMu/CCAntiNuMu and --mc_only')
    if AC.exclude_universes:
        raise RuntimeError('Omit --exclude-universes; this test needs all bands')
    out = Path(opts.order_output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    audit = dict(status='running', playlist=AC.playlist, argv=remaining,
                 analysis_PDG=int(SC.AnaNuPDG), file_range=list(AC.count),
                 factory_mode=opts.order_factory,
                 signal_cuts=list(CutConfig.SAMPLE_CUTS['Signal']),
                 kinematics_cuts=list(CutConfig.KINEMATICS_CUTS),
                 scope='CV and sampled vertical universes; reco Signal EN4; includes unselected events in state checks',
                 limitations='No conclusion about lateral stochastic reproducibility or historical production; no source files changed')

    def save():
        (out / 'audit.json').write_text(json.dumps(audit, indent=2, allow_nan=False) + '\n')

    save()
    try:
        audit['source_hashes'] = {}
        for label, module in [('SystematicsUniverse', SU), ('CutConfig', CutConfig),
                              ('SystematicsConfig', SC)]:
            data = Path(module.__file__).read_bytes()
            audit['source_hashes'][label] = dict(path=module.__file__, sha256=hashlib.sha256(data).hexdigest())
        chain = Utilities.fileChain(AC.playlist, 'mc', AC.ntuple_tag,
                                    None, AC.count[0], AC.count[1])
        n = min(int(chain.GetEntries()), opts.order_max_events)
        if n < 1:
            raise RuntimeError('No input entries')
        audit['input_files'] = [str(f.GetTitle()) for f in chain.GetChain().GetListOfFiles()]
        factory, source, removed = factory_for_test(SU, opts.order_factory)
        (out / 'factory_source.py.txt').write_text(source)
        audit['sort_removed_in_memory'] = removed
        bands = factory(chain, False, False, exclude=[])
        order = []
        inventory = []
        tracked = set()
        for band, universes in bands.items():
            candidates = []
            for j, u in enumerate(universes):
                key = f'{band}[{j}]'
                index = len(order)
                vertical = bool(u.IsVerticalOnly())
                order.append((index, key, u))
                inventory.append(dict(index=index, key=key, band=band,
                                      python_class=type(u).__name__, vertical=vertical))
                if band == 'cv' or vertical:
                    candidates.append(key)
            limit = opts.order_per_band
            if limit == 0 or len(candidates) <= limit:
                tracked.update(candidates)
            elif limit == 1:
                tracked.add(candidates[0])
            else:
                tracked.update(candidates[round(i * (len(candidates)-1) / (limit-1))]
                               for i in range(limit))
        if not order or order[0][2].ShortName() != 'cv':
            raise RuntimeError('Expected CV first; cannot seed reference truth state')
        cvs = [x for x in order if x[2].ShortName() == 'cv']
        if len(cvs) != 1 or cvs[0][2].IsVerticalOnly():
            raise RuntimeError('Need one nonvertical CV')
        by_key = {key: u for _, key, u in order}
        safe_order = sorted(order, key=lambda x: (
            0 if x[2].ShortName() == 'cv' else 1 if x[2].IsVerticalOnly() else 2))
        setting = PLOT_SETTINGS['Biased Neutrino Energy']
        edges = list(map(float, setting['binning'][0]))
        audit.update(entries_to_process=n, tracked_universes=sorted(tracked),
                     band_counts={k: len(v) for k, v in bands.items()},
                     EN4_edges_GeV=edges,
                     installed_order_has_lateral_before_vertical=any(
                         not earlier['vertical'] and earlier['band'] != 'cv'
                         for i, item in enumerate(inventory) if item['vertical']
                         for earlier in inventory[:i]))
        (out / 'universe_order.json').write_text(json.dumps(inventory, indent=2) + '\n')
        save()

        def tools():
            return (KinematicsCalculator(correct_beam_angle=True,
                        correct_MC_energy_scale=False, calc_true=True, is_pc=False),
                    EventClassifier(classifiers=['Reco', 'Truth'],
                        use_kin_cuts=True, use_sideband=[]))

        prodkin, prodcl = tools()
        safekin, safecl = tools()
        refkin, refcl = tools()

        def capture(u, kin, cl, last, ok):
            # Unselected events can legitimately have incomplete reco objects.
            # Production does not fill their Signal histogram. Keep the missing
            # value explicit rather than failing before testing selected events.
            try:
                value = setting['value_getter'][0](u)
                energy = None if value is None else float(value)
            except (TypeError, ValueError, AttributeError, OverflowError):
                energy = None
            selected = cl.side_band == 'Signal'
            weight = float(u.GetWeight(False)) if selected else 0.
            if not math.isfinite(weight):
                raise RuntimeError(f'Nonfinite weight for {u.ShortName()} at {entry}')
            # Histograms include underflow and overflow, as ROOT does.
            slot = None if energy is None or not math.isfinite(energy) else bisect.bisect_right(edges, energy)
            return dict(energy=energy, selected=selected, weight=weight, slot=slot,
                        cut_results={str(k): bool(v) for k,v in cl.reco_cuts_passed.items()},
                        last_calculated=last, calculation_ok=None if ok is None else bool(ok))

        summary = {k: dict(events_checked=0, production_selected=0, reference_selected=0,
                          ordered_selected=0, energy_mismatches=0, selection_mismatches=0,
                          selected_bin_mismatches=0, ordered_energy_mismatches=0,
                          ordered_selection_mismatches=0, weight_mismatches=0,
                          ordered_weight_mismatches=0, nonfinite_or_missing_energy=0)
                   for k in tracked}
        contents = {k: {mode: [0.] * (len(edges)+1)
                        for mode in ('production', 'reference', 'ordered')}
                    for k in tracked}
        examples = []
        issue_counts = Counter()
        for entry in range(n):
            if entry % 25 == 0:
                print(f'[order check] {entry}/{n}; tracked={len(tracked)}', flush=True)
            production = cached_pass(order, entry, prodkin, prodcl, tracked, capture)
            ordered = cached_pass(safe_order, entry, safekin, safecl, tracked, capture)
            # Independent calculator/classifier, seeded with this event's CV truth.
            cv = cvs[0][2]
            cv.LoadTools(refkin, refcl)
            reset(cv, entry)
            refkin.CalculateKinematics(cv)
            refcl.Classify(cv)
            for _, key, u in order:
                if key not in tracked:
                    continue
                u.LoadTools(refkin, refcl)
                reset(u, entry)
                ok = refkin.CalculateKinematics(u)
                refcl.Classify(u)
                reference = capture(u, refkin, refcl, key, ok)
                a, b, c = production[key], reference, ordered[key]
                t = summary[key]
                t['events_checked'] += 1
                mismatch = not close(a['energy'], b['energy'])
                selection = a['selected'] != b['selected']
                selected_bin = a['selected'] and b['selected'] and a['slot'] != b['slot']
                t['energy_mismatches'] += int(mismatch)
                t['selection_mismatches'] += int(selection)
                t['selected_bin_mismatches'] += int(selected_bin)
                t['ordered_energy_mismatches'] += int(not close(c['energy'], b['energy']))
                t['ordered_selection_mismatches'] += int(c['selected'] != b['selected'])
                t['weight_mismatches'] += int(a['selected'] and b['selected'] and
                                             not close(a['weight'], b['weight']))
                t['ordered_weight_mismatches'] += int(c['selected'] and b['selected'] and
                                             not close(c['weight'], b['weight']))
                t['nonfinite_or_missing_energy'] += int(any(x['slot'] is None for x in (a,b,c)))
                for mode, state in [('production', a), ('reference', b), ('ordered', c)]:
                    t[mode + '_selected'] += int(state['selected'])
                    if state['selected']:
                        if state['slot'] is None:
                            raise RuntimeError(f'Selected event has invalid EN4: {entry} {key} {mode}')
                        contents[key][mode][state['slot']] += state['weight']
                if mismatch or selection or selected_bin:
                    issue_counts[key] += 1
                    if len(examples) < 120:
                        def readable(state):
                            return dict(state, energy=safe_value(state['energy']))
                        examples.append(dict(entry=entry, universe=key,
                            previous_in_production=order[next(i for i,x in enumerate(order) if x[1]==key)-1][1]
                                if key != order[0][1] else None,
                            production=readable(a), reference=readable(b), ordered=readable(c)))
        rows = []
        binrows = []
        for key in sorted(tracked):
            t = summary[key]
            for mode in ('production', 'reference', 'ordered'):
                t[mode + '_yield_with_flows'] = math.fsum(contents[key][mode])
            t['production_reference_bin_L1'] = math.fsum(abs(x-y) for x,y in
                zip(contents[key]['production'], contents[key]['reference']))
            t['ordered_reference_bin_L1'] = math.fsum(abs(x-y) for x,y in
                zip(contents[key]['ordered'], contents[key]['reference']))
            rows.append(dict(universe=key, **t))
            for slot in range(len(edges)+1):
                binrows.append(dict(universe=key, root_bin=slot,
                    low='underflow' if slot==0 else edges[slot-1],
                    high='overflow' if slot==len(edges) else edges[slot],
                    **{mode: contents[key][mode][slot] for mode in contents[key]}))
        for name, records in [('summary', rows), ('histogram_bins', binrows)]:
            with (out / (name + '.csv')).open('w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=list(records[0])); w.writeheader(); w.writerows(records)
        (out / 'summary.json').write_text(json.dumps(rows, indent=2, allow_nan=False) + '\n')
        (out / 'examples.json').write_text(json.dumps(examples, indent=2, allow_nan=False) + '\n')
        audit.update(status='complete', entries_processed=n,
                     affected_universes=dict(issue_counts),
                     conclusion='Inspect state mismatches and bin differences; this is a finite sampled-event test')
        save()
        for row in rows:
            if row['energy_mismatches'] or row['selection_mismatches'] or row['ordered_energy_mismatches']:
                print('[RESULT]', json.dumps(row), flush=True)
        print('Complete:', out, flush=True)
    except Exception as exc:
        audit.update(status='failed', error=str(exc))
        save()
        raise


if __name__ == '__main__':
    main()
