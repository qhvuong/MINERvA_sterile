"""Execute the production Load method with an in-memory ROOT boundary."""
import ast
import copy
import json
from pathlib import Path
import types
import unittest
BASE=Path(__file__).resolve().parents[1]

class H:
    def Clone(self): return H()
    def SetDirectory(self,*args): pass
    def AddMissingErrorBandsAndFillWithCV(self,*args): pass
class String:
    def __init__(self,d): self.d=d
    def GetString(self): return self
    def Data(self): return json.dumps(self.d)
class File:
    def __init__(self,objects): self.objects=objects
    def Get(self,k): return self.objects.get(k)
    def IsZombie(self): return False
    def Close(self): pass


def loader(objects):
    tree=ast.parse((BASE/'tools/StitchedHistogram.py').read_text())
    cls=next(n for n in tree.body if isinstance(n,ast.ClassDef) and n.name=='StitchedHistogram')
    method=next(n for n in cls.body if isinstance(n,ast.FunctionDef) and n.name=='Load')
    env=dict(json=json,PlotUtils=types.SimpleNamespace(MnvH1D=H),
        ROOT=types.SimpleNamespace(TFile=types.SimpleNamespace(Open=lambda _:File(objects))))
    node=ast.ClassDef(name='Harness',bases=[],keywords=[],decorator_list=[],body=[method])
    exec(compile(ast.fix_missing_locations(ast.Module(body=[node],type_ignores=[])),'<production Load>','exec'),env)
    obj=env['Harness']();obj.keys=['legacy_default'];obj.titles={}
    for k in ('mc_hists','data_hists','nue_hists','numu_hists','swap_hists','nue_templates','numu_templates','swap_templates'):
        setattr(obj,k,{})
    obj.SetMCHistogram=lambda h:setattr(obj,'mc_hist',h.Clone())
    obj.SetDataHistogram=lambda h:setattr(obj,'data_hist',h.Clone())
    obj.SetNFluxUniverses=lambda n:setattr(obj,'n_flux_universes',n)
    obj.LoadExternalCovariances=lambda f:None
    obj.LoadJointStatistics=lambda f:None
    obj.LoadElasticFluxModels=lambda f:None
    obj.SetCovarianceMatrices=lambda:None
    return obj


def objects():
    keys=['fhc_nue_selection','fhc_numu_selection','fhc_nue_selection_me',
          'fhc_numu_selection_me','fhc_ratio','fhc_ratio_me']
    active=['fhc_ratio','fhc_numu_selection','fhc_ratio_me','fhc_numu_selection_me']
    d={};d['stitch_samples_json']=String(dict(version=1,keys=keys,stitch_keys=active,
         titles={k:k for k in keys},n_flux_universes=1000))
    for k in ['mc','data','pseudo','nue','numu','swap','beamID','nueelID','ratioID','nue_template','numu_template','swap_template']:
        d['sample_'+k]=H()
    for key in keys:
        for prefix in ('data','mc','nue','numu','swap','nue_temp','numu_temp','swap_temp'):
            d[prefix+'_'+key]=H()
    return d

class Tests(unittest.TestCase):
    def test_fit_loader_restores_dynamic_keys_and_order(self):
        d=objects();h=loader(d);h.Load('unused.root')
        self.assertEqual(h.keys,d['stitch_samples_json'].d['keys'])
        self.assertEqual(h.stitchKeys,d['stitch_samples_json'].d['stitch_keys'])
        self.assertEqual(h.n_flux_universes,1000)
        self.assertIn('fhc_ratio_me',h.nue_hists)
    def test_missing_sample_component_or_template_fails(self):
        for key in ('mc_fhc_numu_selection_me','nue_fhc_ratio_me','swap_temp_fhc_ratio_me'):
            d=objects();del d[key]
            with self.assertRaises(RuntimeError): loader(d).Load('unused.root')
    def test_invalid_order_or_duplicates_fails(self):
        for field,value in [('keys',['duplicate','duplicate']),('stitch_keys',['unknown']),('n_flux_universes',0)]:
            d=objects();d['stitch_samples_json'].d[field]=value
            with self.assertRaises(ValueError): loader(d).Load('unused.root')
if __name__=='__main__': unittest.main()
