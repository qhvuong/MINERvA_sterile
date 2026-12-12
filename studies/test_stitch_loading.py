"""Execute the production generic CC loader with controlled file/POT inputs."""
import ast
from pathlib import Path
import types
import unittest
import numpy as np

class H:
    def __init__(self,value): self.value=value
class F:
    def __init__(self,path): self.path=path;self.closed=False
    def Close(self): self.closed=True
class Holder:
    def __init__(self,plot,f,region,mc,pot,target):
        assert region=='Signal'
        self.value={'data':120.,'mc':100.,'swap_mc':30.}[f.path]
        self.scale=target/pot if mc else 1.
    def POTScale(self,binwidth):
        assert binwidth is False
        self.value*=self.scale

class Tests(unittest.TestCase):
    def test_original_pot_counter_tuned_and_swapped_scaling(self):
        source=ast.parse((Path(__file__).resolve().parents[1]/'oscillations/stitch.py').read_text())
        fn=next(n for n in source.body if isinstance(n,ast.FunctionDef) and n.name=='load_cc_sample')
        for kind in ('muon','electron'):
            files=[];calls=[]
            def opened(path):
                f=F(path);files.append(f);return f
            def pot(path):
                calls.append(path);return {'data':2.,'mc':4.,'swap_mc':10.}[path]
            def get(f,names,name):
                return H(80. if names[0]=='EN4_predicted_Signal' else 110.)
            env=dict(np=np,open_root_checked=opened,HistHolder=Holder,
                Utilities=types.SimpleNamespace(getPOTFromFile=pot),
                clone_total=lambda h,name:H(h.value),
                clone_category_sum=lambda h,categories,name:H(h.value),
                get_hist_checked=get,load_cc_electron_joint_statistics=lambda *a:{'joint':'preserved'},
                SIGNAL_DEFINITION=['signal'])
            exec(compile(ast.Module(body=[fn],type_ignores=[]),'<production CC loader>','exec'),env)
            spec=dict(kind=kind,name='fhc_'+kind+'_me',config={k:k for k in ('data','mc','bkgfit','swap_mc')})
            p=env['load_cc_sample'](spec)
            self.assertTrue(all(f.closed for f in files))
            if kind=='muon':
                self.assertEqual(p['mc'].value,50.);self.assertEqual(p['data'].value,120.)
                self.assertEqual(p['template_numu'].value,50.)
                self.assertEqual(calls,['data','mc'])
            else:
                self.assertEqual(p['mc'].value,80.);self.assertEqual(p['data'].value,110.)
                self.assertEqual(p['template_nue'].value,50.)
                self.assertEqual(p['swap'].value,6.);self.assertEqual(p['template_swap'].value,6.)
                self.assertEqual(p['joint_stats'],{'joint':'preserved'})
                self.assertEqual(calls,['data','mc','swap_mc'])
if __name__=='__main__': unittest.main()
