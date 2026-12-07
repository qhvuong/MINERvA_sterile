"""Check installed MAT mapped-flavor CV and Flux-universe factors using real chains."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo', type=Path, required=True)
    ap.add_argument('--playlist', action='append', help='Default exercises all five ME source groups')
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--single-playlist-worker', action='store_true', help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.output.exists():
        ap.error('Use a new output JSON path')
    # MAT keeps process-global playlist/reweighter state. Test each playlist in
    # a fresh process, so the first playlist cannot contaminate later checks.
    if not a.single_playlist_worker:
        playlists = a.playlist or ['le1_p8', 'le5_p8', 'me1A_p8', 'me1G_p8',
                                   'me1N_p8', 'me5A_p8', 'me6B_p8']
        rows = []
        a.output.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='swapped-flux-check-') as td:
            for i, playlist in enumerate(playlists):
                report = Path(td)/('playlist_{}.json'.format(i))
                subprocess.run([sys.executable, '-u', str(Path(__file__).resolve()),
                                '--repo', str(a.repo.resolve()), '--playlist', playlist,
                                '--output', str(report), '--single-playlist-worker'], check=True)
                child = json.loads(report.read_text())
                if child.get('passed') is not True:
                    raise RuntimeError('Failed playlist: '+playlist)
                rows.extend(child['rows'])
        with a.output.open('x') as f:
            json.dump(dict(passed=True, rows=rows, playlists=playlists,
                           helper_sha256=hashlib.sha256((a.repo/'tools/SwappedFlux.py').read_bytes()).hexdigest(),
                           limitation='Flux-factor and source-mapping checks using ordinary generated-flavor MC. Not an end-to-end selection or dedicated pre-swapped tuple validation.'),
                      f, indent=2, allow_nan=False)
            f.write('\n')
        print('PASS all requested LE/ME playlists. Report:', a.output)
        return
    if not a.playlist or len(a.playlist) != 1:
        ap.error('Worker requires exactly one playlist')
    # PlotConfig now chooses LE/ME energy edges at import time.
    sys.argv = [sys.argv[0], '--playlist', a.playlist[0]]
    sys.path.insert(0, str(a.repo.resolve()))
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    from config import SystematicsConfig
    from tools import Utilities
    from tools import SystematicsUniverse as su
    from tools import SwappedFlux as sf
    assert SystematicsConfig.USE_SWAPPED, 'Use a CCNuESwap or CCAntiNuESwap analysis shell'
    assert not SystematicsConfig.USE_NUE_CONSTRAINT, 'This validator assumes no nu+e flux constraint'
    assert SystematicsConfig.NUM_FLUX_UNIVERSE == 1000
    ROOT.TH1.AddDirectory(False)
    playlists = a.playlist
    rows = []
    opened = {}
    def weighted(tag, pdg):
        key = (tag,pdg)
        if key not in opened:
            path = sf._DEFAULT_FLUX_DIR/f'flux-gen2thin-pdg{pdg}-{tag}.root'
            f = ROOT.TFile.Open(str(path),'READ')
            if not f or f.IsZombie(): raise RuntimeError('Cannot open '+str(path))
            h = f.Get('flux_E_cvweighted')
            if not h: raise RuntimeError('Missing flux_E_cvweighted')
            band = h.GetVertErrorBand('Flux')
            if not band or band.GetNHists()!=1000: raise RuntimeError('Require 1000 Flux universes')
            opened[key] = (f,h)
        return opened[key][1]
    def assert_close(actual, expected, context):
        if not math.isfinite(actual) or not math.isclose(actual,expected,rel_tol=1e-9,abs_tol=1e-12):
            raise RuntimeError(f'{context}: actual={actual}, expected={expected}')
    class Event:
        def GetPlaylist(self): return self.playlist
    for playlist in playlists:
        print('Checking',playlist,flush=True)
        chain = Utilities.fileChain(playlist,'mc','MAD',None,0,1)
        groups = su.GetAllSystematicsUniverses(chain,False,exclude=['all'])
        cv = groups['cv'][0]; cv.SetEntry(0)
        mat_playlist = str(cv.GetPlaylist())
        tag = sf.resolve_flux_tag(mat_playlist)
        universes = su.FluxUniverse.GetSystematicsUniverses(chain)
        assert len(universes)==1000
        for u in universes: u.SetEntry(0)
        # Verify helper's generated source groups against MAT's loaded histograms.
        for source in (12,-12,14,-14):
            target = sf._SWAP_PDG[source]
            generated_source, generated_target = sf._get_flux_pair(str(sf._DEFAULT_FLUX_DIR),tag,source)
            hcv = weighted(tag,target)
            band = hcv.GetVertErrorBand('Flux')
            frw = ROOT.PlotUtils.flux_reweighter(mat_playlist,target,False,1000)
            loaded_generated = frw.GetFluxGenerated(target)
            if loaded_generated.GetNbinsX()!=generated_target.GetNbinsX():
                raise RuntimeError('MAT/helper generated binning mismatch')
            for b in range(generated_target.GetNbinsX()+2):
                if loaded_generated.GetBinContent(b)!=generated_target.GetBinContent(b):
                    raise RuntimeError('MAT/helper generated source mismatch: '+tag)
            checked = skipped = 0
            max_cv_rel = max_univ_rel = 0.
            for energy in (1.,3.,5.,10.,20.,40.,80.):
                gs = sf._flux_value(generated_source,energy)
                gt = sf._flux_value(generated_target,energy)
                wt = sf._flux_value(hcv,energy)
                if not (gs>0 and gt>0 and wt>0):
                    skipped += 1; continue
                event = Event();event.playlist=mat_playlist;event.mc_incoming=source
                event.mc_incomingE=1000*energy
                conversion = sf.get_swapped_flux_ratio(event)
                assert_close(conversion,gt/gs,'generated conversion')
                nominal = float(cv.GetFluxAndCVWeight(energy,target))*conversion
                expected = wt/gs
                assert_close(nominal,expected,f'{playlist}/{source}/{energy} CV')
                max_cv_rel=max(max_cv_rel,abs(nominal/expected-1))
                for index,u in enumerate(universes):
                    val = sf._flux_value(band.GetHist(index),energy)
                    # MAT returns unity for zero flux numerators. Record these
                    # exceptional points instead of claiming direct ratio closure.
                    if val==0:
                        skipped+=1;continue
                    expected = val/gs
                    actual = float(u.GetFluxAndCVWeight(energy,target))*conversion
                    assert_close(actual,expected,f'{playlist}/{source}/{energy}/Flux{index}')
                    max_univ_rel=max(max_univ_rel,abs(actual/expected-1))
                    checked+=1
            if checked==0: raise RuntimeError('No supported test points: '+playlist)
            rows.append(dict(playlist=playlist,mat_playlist=mat_playlist,flux_tag=tag,
                             source_pdg=source,parent_pdg=target,checked_universe_points=checked,
                             skipped_points=skipped,max_cv_relative_error=max_cv_rel,
                             max_universe_relative_error=max_univ_rel))
    result=dict(passed=True,rows=rows,
                helper_sha256=hashlib.sha256(Path(sf.__file__).read_bytes()).hexdigest(),
                limitation='Checks flux factors and mapping only; one chain file per requested playlist. Assumes ordinary generated source-flavor events, not dedicated pre-swapped tuples. No end-to-end selection or fit test.')
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print('PASS mapped-flavor CV and all 1000 Flux universes at supported energy points')
    print('Report:',a.output)

if __name__=='__main__':main()
