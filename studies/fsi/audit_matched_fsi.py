#!/usr/bin/env python3
"""Apply today's reco Signal cuts once; compare four FSI scopes on those events.

Run from an analysis shell configured for CCNuMu or CCAntiNuMu. This script
changes tune flags only inside its own process, never in configuration files.
The all-FSI case is a counterfactual using today's calculator, not a replay of
historical production. The four output ROOT files share exactly one event set.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
from array import array
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__, add_help=False)
    parser.add_argument('--audit-output', required=True)
    parser.add_argument('--audit-max-events', type=int)
    parser.add_argument('--audit-help', action='help')
    opt, remaining = parser.parse_known_args()
    if opt.audit_max_events is not None and opt.audit_max_events < 1:
        parser.error('--audit-max-events must be positive')
    sys.argv = [sys.argv[0]] + remaining
    # Expected installation: studies/fsi/audit_matched_fsi.py.
    repo = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(repo))
    import ROOT
    from config.AnalysisConfig import AnalysisConfig as AC
    from config import SystematicsConfig as SC, CutConfig, SignalDef
    from tools import Utilities, SystematicsUniverse as SU
    from tools.EventClassification import EventClassifier
    from tools.KinematicsCalculator import KinematicsCalculator
    from tools.PlotLibrary import PLOT_SETTINGS

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    if AC.grid or AC.is_pc or SC.USE_SWAPPED or AC.skip_2p2h:
        raise RuntimeError('Use local unswapped MC, without skip_2p2h or PC mode')
    if abs(int(SC.AnaNuPDG)) != 14 or AC.data_types != ['mc']:
        raise RuntimeError('Use CCNuMu/CCAntiNuMu configuration and --mc_only')
    # Set the static GENIE initialization consistently before creating universes.
    for key in ('USE_MNVTUNE_V1', 'USE_MNVTUNE_V4P3P0', 'USE_MNVTUNE_V4P4P1'):
        setattr(SU, key, False)
    SU.USE_MNVTUNE_V4P3P1 = True

    out = Path(opt.audit_output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    audit = dict(status='running', playlist=AC.playlist, argv=remaining,
                 file_range=list(AC.count), analysis_PDG=int(SC.AnaNuPDG),
                 selection='Current reco Signal, including current kinematic cuts; no extra truth cuts',
                 signal_cuts=list(CutConfig.SAMPLE_CUTS['Signal']),
                 kinematics_cuts=list(CutConfig.KINEMATICS_CUTS),
                 warning='All-FSI uses current code; historical cuts/settings are not reproduced.',
                 event_key='chain_entry within the recorded ordered input files',
                 POT_normalized=False, production_scope='intType in (1, 2, 8)')

    def save_audit():
        (out / 'audit.json').write_text(json.dumps(audit, indent=2, allow_nan=False) + '\n')

    save_audit()
    try:
        sources = {}
        snapshot = out / 'source_snapshot'
        snapshot.mkdir()
        for label, module in [('SystematicsUniverse', SU), ('SystematicsConfig', SC),
                              ('CutConfig', CutConfig), ('SignalDef', SignalDef)]:
            path = Path(module.__file__)
            data = path.read_bytes()
            sources[label] = dict(path=str(path), sha256=hashlib.sha256(data).hexdigest())
            (snapshot / (label + '.py')).write_bytes(data)
        audit['sources'] = sources
        audit['tune_flags'] = {k: v for k, v in vars(SU).items()
                               if k.startswith(('USE_MNVTUNE_', 'V4P3P0_'))
                               and isinstance(v, (str, bool, int, float, type(None)))}
        setting = PLOT_SETTINGS['Biased Neutrino Energy']
        if setting['name'] != 'EN4' or setting.get('cuts') or setting.get('weight_function'):
            raise RuntimeError('Changed EN4 definition needs inspection')
        edges = list(map(float, setting['binning'][0]))
        audit['EN4_edges_GeV'] = edges
        chain = Utilities.fileChain(AC.playlist, 'mc', AC.ntuple_tag,
                                    None, AC.count[0], AC.count[1])
        audit['input_files'] = [str(f.GetTitle()) for f in chain.GetChain().GetListOfFiles()]
        n = int(chain.GetEntries())
        if n < 1:
            raise RuntimeError('No input events')
        if AC.testing:
            n = min(n, 2000)
        if opt.audit_max_events is not None:
            n = min(n, opt.audit_max_events)
        audit['entries_to_process'] = n
        universes = SU.GetAllSystematicsUniverses(chain, False, False, exclude=['all'])
        if set(universes) != {'cv'} or len(universes['cv']) != 1:
            raise RuntimeError('Expected exactly one CV universe')
        u = universes['cv'][0]
        kin = KinematicsCalculator(correct_beam_angle=True,
                                   correct_MC_energy_scale=False, calc_true=True, is_pc=False)
        classifier = EventClassifier(classifiers=['Reco', 'Truth'],
                                     use_kin_cuts=True, use_sideband=[])
        u.LoadTools(kin, classifier)
        cases = ('v430', 'allfsi', 'qeonly', 'nodis')
        histograms = {case: {} for case in cases}
        totals = defaultdict(lambda: dict(events=0, sum_v430=0., sum_allfsi=0.,
                                         sum_qeonly=0., sum_nodis=0., fsi_zero=0, fsi_up=0,
                                         fsi_down=0, fsi_unity=0))
        selected = qe_selected = 0
        max_production_difference = 0.
        save_audit()
        fields = ['chain_entry', 'truth_class', 'mc_incoming', 'mc_current',
                  'mc_intType', 'mc_targetA', 'true_Enu_GeV', 'EN4_GeV',
                  'region', 'elastic_factor', 'v430', 'allfsi', 'qeonly', 'nodis',
                  'production_v431', 'qeonly_over_v430']
        with gzip.open(out / 'events.csv.gz', 'wt', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            for entry in range(n):
                if entry % 10000 == 0:
                    print(f'[matched FSI] {entry}/{n}; selected={selected}', flush=True)
                u.SetEntry(entry)
                u.ResetWeight()
                u.__dict__.pop('_cached_new_true_l_over_e', None)
                kin.CalculateKinematics(u)
                classifier.Classify(u)
                if classifier.side_band != 'Signal':
                    continue
                energy = float(setting['value_getter'][0](u))
                interaction = int(u.mc_intType)
                base = float(u.GetStandardWeightV4p3p0())
                elastic = float(u.GetFSIWeight(1))
                weights = dict(v430=base, allfsi=base * elastic,
                               qeonly=base * (elastic if interaction == 1 else 1.),
                               nodis=base * (elastic if interaction in (1, 2, 8) else 1.))
                # Independent check against the actual installed Python caller.
                production = float(u.GetWeight(False))
                if not all(math.isfinite(x) for x in
                           [energy, elastic, production] + list(weights.values())):
                    raise RuntimeError(f'Nonfinite result at entry {entry}')
                difference = abs(production - weights['nodis'])
                max_production_difference = max(max_production_difference, difference)
                if not math.isclose(production, weights['nodis'], rel_tol=1e-10, abs_tol=1e-10):
                    raise RuntimeError(f'Production V431 is not no-DIS at entry {entry}: '
                                       f'{production} vs {weights["nodis"]}')
                selected += 1
                qe_selected += int(interaction == 1)
                category = str(classifier.truth_class)
                region = ('underflow' if energy < edges[0] else
                          'overflow' if energy >= edges[-1] else 'regular')
                row = dict(chain_entry=entry, truth_class=category,
                           mc_incoming=int(u.mc_incoming), mc_current=int(u.mc_current),
                           mc_intType=interaction, mc_targetA=int(u.mc_targetA),
                           true_Enu_GeV=float(u.mc_incomingE) * 1e-3, EN4_GeV=energy,
                           region=region, elastic_factor=elastic, production_v431=production,
                           qeonly_over_v430=weights['qeonly'] / base if base else '', **weights)
                writer.writerow(row)
                for histname in ('EN4', 'EN4_' + category):
                    for case in cases:
                        if histname not in histograms[case]:
                            histograms[case][histname] = ROOT.TH1D(
                                histname, ';Neutrino Energy Estimator (GeV);Events',
                                len(edges) - 1, array('d', edges))
                            histograms[case][histname].Sumw2()
                        histograms[case][histname].Fill(energy, weights[case])
                groups = ('Total', 'truth:' + category,
                          f'intType:{interaction};PDG:{int(u.mc_incoming)};current:{int(u.mc_current)}')
                for group in groups:
                    t = totals[(region, group)]
                    t['events'] += 1
                    for case in cases:
                        t['sum_' + case] += weights[case]
                    state = ('zero' if elastic == 0 else 'unity' if
                             math.isclose(elastic, 1., rel_tol=0, abs_tol=1e-12)
                             else 'up' if elastic > 1 else 'down')
                    t['fsi_' + state] += 1
        for case in cases:
            f = ROOT.TFile.Open(str(out / (case + '.root')), 'RECREATE')
            if not f or f.IsZombie():
                raise RuntimeError('Cannot create output ROOT file')
            for h in histograms[case].values():
                h.Write()
            f.Close()
        rows = []
        for (region, group), values in sorted(totals.items()):
            b = values['sum_v430']
            rows.append(dict(region=region, group=group, **values,
                             allfsi_over_v430=values['sum_allfsi'] / b if b else None,
                             qeonly_over_v430=values['sum_qeonly'] / b if b else None,
                             nodis_over_v430=values['sum_nodis'] / b if b else None))
        if rows:
            with (out / 'summary.csv').open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
        (out / 'summary.json').write_text(json.dumps(rows, indent=2, allow_nan=False) + '\n')
        audit.update(status='complete', selected_events=selected, selected_QE_events=qe_selected,
                     max_production_weight_difference=max_production_difference,
                     output_exposure='Identical event set; use --same-pot with comparison plotter')
        save_audit()
        for row in rows:
            if row['region'] == 'regular':
                print('[matched FSI]', row, flush=True)
        if not selected or not qe_selected:
            print('WARNING: too few selected/QE events to validate this cohort; use more files.')
        print('Complete:', out, flush=True)
    except Exception as exc:
        audit.update(status='failed', error=str(exc))
        save_audit()
        raise


if __name__ == '__main__':
    main()
