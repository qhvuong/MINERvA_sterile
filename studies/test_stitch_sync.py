"""Regression: a single configured sample must synchronize its own bands."""
import ast
from pathlib import Path
import types
import unittest

class Histogram:
    def __init__(self,bands=()): self.bands=set(bands)
    def AddMissingErrorBandsAndFillWithCV(self,other): self.bands.update(other.bands)

class Tests(unittest.TestCase):
    def test_single_sample_band_sync(self):
        source=ast.parse((Path(__file__).resolve().parents[1]/'tools/StitchedHistogram.py').read_text())
        cls=next(n for n in source.body if isinstance(n,ast.ClassDef) and n.name=='StitchedHistogram')
        method=next(n for n in cls.body if isinstance(n,ast.FunctionDef) and n.name=='SyncErrorBands')
        node=ast.ClassDef(name='Harness',bases=[],keywords=[],decorator_list=[],body=[method])
        env=dict(PlotUtils=types.SimpleNamespace(MnvH1D=Histogram))
        exec(compile(ast.fix_missing_locations(ast.Module(body=[node],type_ignores=[])),'<production SyncErrorBands>','exec'),env)
        h=env['Harness']();h.keys=['fhc_numu_selection_me'];h.dirty=False
        for name,bands in [('mc_hists',['Flux','MCDetector']),('data_hists',['DataDetector']),
                           ('nue_hists',[]),('numu_hists',[]),('swap_hists',[])]:
            setattr(h,name,{h.keys[0]:Histogram(bands)})
        h.mc_hist=None
        h.FillOutFlux=lambda hist:self.assertIn('Flux',hist.bands)
        h.SyncErrorBands(rename_bands=False)
        for mapping in (h.data_hists,h.mc_hists,h.nue_hists,h.numu_hists,h.swap_hists):
            self.assertEqual(mapping[h.keys[0]].bands,{'Flux','MCDetector','DataDetector'})
if __name__=='__main__': unittest.main()
