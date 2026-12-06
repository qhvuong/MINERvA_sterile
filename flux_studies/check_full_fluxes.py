#!/usr/bin/env python3
"""Read-only full-stat flux audit. No flux production or input modification."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

BANDS = ('ppfx1_Total', 'Flux_BeamFocus', 'Flux')
FLAVORS = ('numu', 'numubar', 'nue', 'nuebar')


def pulls(path, column, n):
    rows = list(csv.DictReader(path.open()))
    values = np.full(n, np.nan)
    seen = set()
    for row in rows:
        u = int(row['universe'])
        if u in seen or not 0 <= u < n:
            raise ValueError('Duplicate or invalid universe in ' + str(path))
        seen.add(u)
        values[u] = float(row[column])
    if len(seen) != n or not np.isfinite(values).all():
        raise ValueError('Incomplete/nonfinite pull table: ' + str(path))
    return values


def matrices(residuals):
    # Covariance about CV, not the sample mean. Pair universe u with u.
    cov = residuals @ residuals.T / residuals.shape[1]
    scale = np.sqrt(np.diag(cov))
    den = np.outer(scale, scale)
    corr = np.divide(cov, den, out=np.zeros_like(cov), where=den > 0)
    return cov, corr


def read_root(ROOT, path, n):
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie():
        raise RuntimeError('Cannot open ' + str(path))
    try:
        h = f.Get('flux_E_cvweighted')
        if not h:
            raise RuntimeError('Missing flux_E_cvweighted: ' + str(path))
        nb = h.GetNbinsX()
        edges = np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1, nb + 2)])
        cv = np.array([h.GetBinContent(i) for i in range(1, nb + 1)])
        err = np.array([h.GetBinError(i) for i in range(1, nb + 1)])
        arrays = {}
        for name in BANDS:
            band = h.GetVertErrorBand(name)
            if not band or band.GetNHists() != n:
                raise RuntimeError('Missing/mismatched ' + name + ': ' + str(path))
            arrays[name] = np.array([
                [band.GetHist(u).GetBinContent(i) for i in range(1, nb + 1)]
                for u in range(n)])
        if not all(np.isfinite(x).all() for x in [edges, cv, err] + list(arrays.values())):
            raise RuntimeError('Nonfinite histogram: ' + str(path))
        return edges, cv, err, arrays
    finally:
        f.Close()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--manifest', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True, help='New report directory')
    ap.add_argument('--max-energy', type=float, default=30.)
    a = ap.parse_args()
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ROOT.TH1.AddDirectory(False)
    manifest = json.loads(a.manifest.read_text())
    bundle = a.manifest.resolve().parent
    inputs = Path(manifest['output_dir'])
    tasks = manifest['tasks']
    if len({(t['playlist'], t['species']) for t in tasks}) != len(tasks):
        raise ValueError('Duplicate sample labels')
    # The staged CSVs survive on GPVM; worker metadata paths do not.
    for task in tasks:
        label = task['playlist'] + '_' + task['species']
        if not (inputs / (label + '_task.json')).is_file():
            raise RuntimeError('Missing completion record: ' + label)
    a.output.mkdir(parents=True, exist_ok=False)
    labels, rows, pot_vectors = [], [], []
    residuals = {version: {band: [] for band in BANDS} for version in ('baseline', 'fixed')}
    plotted = {}
    max_factor_error = 0.
    for task in tasks:
        label = task['playlist'] + '_' + task['species']
        print('Checking', label, flush=True)
        report = json.loads((inputs / (label + '_validation.json')).read_text())
        if report['passed'] is not True:
            raise RuntimeError('Failed production validation: ' + label)
        meta = report['metadata']
        n = meta['n_universes']
        factors = []
        for key, task_key in (('source', 'source_csv'), ('target', 'target_csv')):
            spec = meta[key]
            path = bundle / task[task_key]
            if hashlib.sha256(path.read_bytes()).hexdigest() != spec['sha256']:
                raise RuntimeError('CSV hash mismatch: ' + label + '/' + key)
            factor = 1. + spec['response'] * pulls(path, spec['column'], n)
            if np.any(factor <= 0):
                raise RuntimeError('Nonpositive POT factor')
            factors.append(factor)
        source, target = factors
        if meta['offset'] != task['offset']:
            raise RuntimeError('Offset mismatch: ' + label)
        shifted_source = np.roll(source, -int(task['offset']))
        expected = target / shifted_source
        np.testing.assert_allclose(meta['corrections'], expected, rtol=1e-12, atol=1e-14)
        if pot_vectors:
            np.testing.assert_array_equal(target, pot_vectors[0])
        pot_vectors.append(target)
        old = read_root(ROOT, inputs / (label + '_baseline.root'), n)
        new = read_root(ROOT, inputs / (label + '.root'), n)
        for x, y in zip(old[:3], new[:3]):
            np.testing.assert_array_equal(x, y)
        edges, cv = new[:2]
        widths = np.diff(edges)
        integral = float(cv @ widths)
        if integral <= 0:
            raise RuntimeError('Nonpositive CV integral: ' + label)
        for band in BANDS:
            correction = np.ones(n) if band == 'ppfx1_Total' else expected
            np.testing.assert_allclose(new[3][band], old[3][band] * correction[:, None],
                                       rtol=1e-9, atol=1e-22)
            for version, data in (('baseline', old), ('fixed', new)):
                residuals[version][band].append((data[3][band] @ widths - integral) / integral)
        # Recover the applied target from stored BF universes, where division is stable.
        before, after = old[3]['Flux_BeamFocus'], new[3]['Flux_BeamFocus']
        mask = np.abs(before) > max(np.max(np.abs(before)) * 1e-14, 1e-30)
        recovered = np.divide(after, before, out=np.zeros_like(after), where=mask)
        recovered *= shifted_source[:, None]
        error = float(np.max(np.abs((recovered - target[:, None])[mask])))
        max_factor_error = max(max_factor_error, error)
        if error > 1e-8:
            raise RuntimeError('POT recovery failed: ' + label)
        row = dict(sample=label, cv_integral=integral, recovered_pot_max_abs_error=error)
        for version in ('baseline', 'fixed'):
            for band in BANDS:
                r = residuals[version][band][-1]
                row[version + '_' + band + '_sigma_percent'] = float(100 * np.sqrt(np.mean(r*r)))
        rows.append(row)
        labels.append(label)
        plotted.setdefault(task['playlist'], {})[task['species']] = (old, new)
    with (a.output / 'integrated_summary.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    saved = dict(labels=np.array(labels), common_pot_factor=pot_vectors[0])
    for band in BANDS:
        fig, axes = plt.subplots(1, 2, figsize=(19, 9), constrained_layout=True)
        for ax, version in zip(axes, ('baseline', 'fixed')):
            r = np.array(residuals[version][band])
            cov, corr = matrices(r)
            saved[version + '_' + band + '_residuals'] = r
            saved[version + '_' + band + '_covariance'] = cov
            saved[version + '_' + band + '_correlation'] = corr
            im = ax.imshow(corr, vmin=-1, vmax=1, cmap='RdBu_r')
            ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, rotation=90, fontsize=7)
            ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=7)
            ax.set_title(version + ': ' + band)
        fig.colorbar(im, ax=axes, shrink=.8, label='CV-referenced integrated correlation')
        fig.savefig(a.output / (band + '_correlations.png'), dpi=160); plt.close(fig)
    np.savez_compressed(a.output / 'integrated_covariance.npz', **saved)
    for playlist, species_data in plotted.items():
        for kind in ('spectra', 'uncertainty'):
            fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
            for ax, flavor in zip(axes.flat, FLAVORS):
                if flavor not in species_data:
                    ax.set_visible(False); continue
                old, new = species_data[flavor]
                for data, name, style in ((old, 'baseline', '-'), (new, 'POT fixed', '--')):
                    edges, cv, _, bands = data
                    if kind == 'spectra':
                        values = cv
                    else:
                        sigma = np.sqrt(np.mean((bands['Flux'] - cv)**2, axis=0))
                        values = np.divide(100*sigma, cv, out=np.full_like(cv, np.nan), where=cv>0)
                    ax.stairs(values, edges, label=name, linestyle=style)
                ax.set_xlim(0, a.max_energy); ax.set_ylim(bottom=0)
                ax.set_title(playlist + ' ' + flavor); ax.set_xlabel('Neutrino energy (GeV)')
                ax.set_ylabel('Flux density (input units)' if kind == 'spectra' else 'Flux RMS / CV (%)')
                ax.legend(); ax.grid(alpha=.2)
            fig.savefig(a.output / (playlist + '_' + kind + '.png'), dpi=160); plt.close(fig)
    result = dict(passed=True, samples=len(labels), common_pot_factor_identical=True,
                  recovered_pot_max_abs_error=max_factor_error,
                  common_pot_fractional_rms=float(np.sqrt(np.mean((pot_vectors[0]-1)**2))),
                  covariance_definition='Universe residual outer product about CV, divided by N; density integrated with bin widths; regular bins only.',
                  limitations=['POT factor recovery verifies the implemented replacement under the recorded linear source response; it does not independently establish the native ME response model.',
                               'A common POT factor does not imply fully correlated total Flux. Non-POT finite-throw correlations may remain.',
                               'Plots use regular bins; all-bin production checks are in the original validation reports.',
                               'Energy-dependent flux uncertainties here use RMS about CV; no spread-error convention is applied.'])
    (a.output / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    print('Reports:', a.output)


if __name__ == '__main__':
    main()
