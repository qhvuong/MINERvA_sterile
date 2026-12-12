"""ROOT-free checks for retained-bin axes, display widths and saved-fit replotting."""
import copy
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest import mock
import numpy as np
BASE=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
layout_module=module('_review_layout',BASE/'tools/StitchedPlotLayout.py')
plot_module=module('_review_plot',BASE/'tools/PlotNormalizedFluxPrior.py')
class H:
    def __init__(self,edges,contents):self.edges=list(edges);self.contents=list(contents)
    def GetNbinsX(self):return len(self.contents)
    def GetBinContent(self,i):return self.contents[i-1]
    def GetBinLowEdge(self,i):return self.edges[i-1]

def fixture():
    names=['fhc_elastic','fhc_elastic_me','rhc_elastic_me','fhc_nue_selection',
        'rhc_nue_selection','fhc_numu_selection','rhc_numu_selection',
        'fhc_numu_selection_me','rhc_numu_selection_me']
    le=[.8,2,2.5,3,3.8,4.6,5.5,6.5,8,10,12.5,16,20]
    me=[0,.25,.5,.75,1,1.25,1.5,1.75,2,2.25,2.5,2.75,3,3.25,3.5,3.75,4,4.5,5,5.5,6,6.5,7,7.5,8,9,10,12.5,15,17.5,20]
    elastic=[.8,2,3,5,7,9,100]
    cfg={};hist={};start=0
    for name in names:
        edges=elastic if 'elastic' in name else (me if name.endswith('_me') else le)
        values=[10.]*(len(edges)-1)
        if name.endswith('_me') and 'elastic' not in name:values[:5]=[0.]*5
        n=sum(v>1 for v in values);cfg[name]=dict(start=start,end=start+n-1);start+=n
        hist[name]=H(edges,values)
    return cfg,hist,start

def report():
    snap=lambda pred,shift:dict(prediction=pred,flux_correction=shift,
        profiled=(np.array(pred)+shift).tolist(),chi2=5.,residual_chi2=3.,pull_penalty=2.)
    return dict(data=[12.,22.],data_bin_errors=[1.,2.],
        nonflux_residual_covariance=[[4.,.5],[.5,9.]],
        null=snap([10.,20.],[1.,-1.]),best=snap([11.,21.],[.5,-.5]))

class Tests(unittest.TestCase):
    def test_nine_samples_me_above_le_six_columns(self):
        cfg,h,n=fixture();before=copy.deepcopy(cfg)
        samples=layout_module.physical_samples(cfg,h,n)
        self.assertEqual(n,116);self.assertEqual(len(samples),9)
        by_cell={(s['row'],s['col']):s for s in samples}
        self.assertNotIn((0,2),by_cell);self.assertNotIn((0,3),by_cell)
        self.assertNotIn((1,1),by_cell)  # LE nueel is FHC only.
        self.assertEqual(by_cell[0,0]['name'],'fhc_elastic_me')
        self.assertEqual(by_cell[1,0]['name'],'fhc_elastic')
        self.assertEqual(by_cell[0,4]['name'],'fhc_numu_selection_me')
        self.assertEqual(cfg,before)
    def test_me_axes_use_actual_25_selected_from_30(self):
        cfg,h,n=fixture();samples=layout_module.physical_samples(cfg,h,n)
        for sample in samples[-2:]:
            self.assertEqual(sample['source_bins'],list(range(6,31)))
            self.assertEqual(sample['energy_bins'][0],(1.25,1.5))
            self.assertEqual(sample['edges'][-1],20.)
        self.assertEqual(samples[0]['edges'],[.8,2.,3.,5.,7.,9.,100.])
    def test_nonconsecutive_retained_bins_are_preserved(self):
        h=H([0,1,2,3,4,5.5],[5.,0.,5.,0.,5.])
        samples=layout_module.physical_samples({'fhc_numu_selection_me':dict(start=0,end=2)},
                    {'fhc_numu_selection_me':h},3)
        self.assertEqual(samples[0]['source_bins'],[1,3,5])
        self.assertEqual(samples[0]['energy_bins'],[(0.,1.),(2.,3.),(4.,5.5)])
    def test_zero_length_blocks_and_subset(self):
        cfg={'empty':dict(start=0,end=-1),'fhc_numu_selection_me':dict(start=0,end=1)}
        samples=layout_module.physical_samples(cfg,{'fhc_numu_selection_me':H([0,3,20],[2,3])},2)
        self.assertEqual(len(samples),1);self.assertEqual(samples[0]['source_bins'],[1,2])
    def test_malformed_mapping_fails(self):
        cfg,h,n=fixture()
        for bad in ('count','gap','missing'):
            c=copy.deepcopy(cfg);hh=dict(h)
            if bad=='count':hh['fhc_elastic']=H([0,1],[2])
            if bad=='gap':c['fhc_elastic']['start']=1
            if bad=='missing':del hh['fhc_elastic']
            with self.assertRaises(ValueError):layout_module.physical_samples(c,hh,n)
    def test_read_config_path_and_ratio_slot(self):
        cfg,h,n=fixture();cfg['fhc_ratio']=cfg.pop('fhc_nue_selection');h['fhc_ratio']=h.pop('fhc_nue_selection')
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'cfg.json';p.write_text(json.dumps(cfg))
            samples=layout_module.physical_samples(p,h,n)
        sample=[s for s in samples if s['name']=='fhc_ratio'][0]
        self.assertEqual((sample['row'],sample['col'],sample['kind']),(1,2,'ratio'))
    def test_saved_results_recover_exact_fitted_curves(self):
        r=report();before=copy.deepcopy(r)
        d,errors,null,best,values=plot_module.saved_fit_plot_values(r)
        np.testing.assert_array_equal(values['null_profiled'],[11,19])
        np.testing.assert_array_equal(values['best_profiled'],[11.5,20.5])
        np.testing.assert_array_equal(values['nonflux_sigma'],[2,3])
        self.assertEqual(r,before)
    def test_invalid_saved_results_fail(self):
        for bad in ('shape','profiled','chi2','nan'):
            r=report()
            if bad=='shape':r['data_bin_errors']=[1.]
            if bad=='profiled':r['best']['profiled'][0]+=1
            if bad=='chi2':r['best']['chi2']+=1
            if bad=='nan':r['data'][0]=float('nan')
            with self.assertRaises((ValueError,AssertionError)):plot_module.saved_fit_plot_values(r)
    def test_null_only_saved_result(self):
        r=report();del r['best']
        _,_,null,best,values=plot_module.saved_fit_plot_values(r)
        np.testing.assert_array_equal(null,best)
        np.testing.assert_array_equal(values['null_profiled'],values['best_profiled'])
    def test_fit_plot_values_unchanged(self):
        class Prior:
            L=np.array([[2.,0.],[.25,3.]])
            def evaluate(self,residual):return 5.,3.,2.,np.asarray(residual)*.1
        d=np.array([12.,22.]);null=np.array([10.,20.]);best=np.array([11.,21.])
        result=plot_module.fit_plot_values(Prior(),d,null,best)
        np.testing.assert_array_equal(result['null_profiled'],[10.2,20.2])
        np.testing.assert_array_equal(result['best_profiled'],[11.1,21.1])
    def test_replot_dispatch_never_imports_fitter_or_root(self):
        driver=BASE/'oscillations/fitData_normalizedFluxPrior.py'
        # A child process injects a spy plotting module; ROOT is unavailable
        # locally, so reaching the normal fit path would fail this test.
        child='''import sys,types,runpy
m=types.ModuleType("tools.PlotNormalizedFluxPrior")
def spy(*args,**kwargs):
    assert str(args[0])=="saved.json"
    assert kwargs["expected_tag"]=="test"
    print("REPlot dispatched without fitting")
m.ReplotNormalizedFluxPrior=spy
sys.modules["tools.PlotNormalizedFluxPrior"]=m
sys.argv=[sys.argv[1],"--hist-config-tag","test","--replot","saved.json"]
runpy.run_path(sys.argv[0],run_name="__main__")
'''
        proc=subprocess.run([sys.executable,'-c',child,str(driver)],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        self.assertIn('REPlot dispatched',proc.stdout)

class Dummy:
    def __init__(self,*args):self.args=args;self.settings={}
    def __getattr__(self,name):
        if name.startswith('Set'):
            return lambda *args:self.settings.__setitem__(name,args)
        raise AttributeError(name)
    def Draw(self,*args):pass
    def cd(self):pass
    def Update(self):pass
    def Close(self):pass
    def AddEntry(self,*args):pass
    def AddText(self,*args):pass
    texts=[]
    text_calls=[]
    def DrawLatex(self,*args):
        self.texts.append(args[-1]);self.text_calls.append((args,self.settings.copy()));return self
class Line(Dummy):
    instances=[]
    def __init__(self,*args):super().__init__(*args);self.instances.append(self)
class Axis(Dummy):pass
class Hist(Dummy):
    instances=[]
    def __init__(self,name,title,n,*args):
        super().__init__(name,title,n,*args)
        self.name=name;self.values=np.zeros(n+2);self.errors=np.zeros(n+2)
        self.x=Axis();self.y=Axis();self.instances.append(self)
    def SetBinContent(self,i,value):self.values[i]=value
    def SetBinError(self,i,value):self.errors[i]=value
    def GetXaxis(self):return self.x
    def GetYaxis(self):return self.y
class Pad(Dummy):
    instances=[]
    def __init__(self,*args):super().__init__(*args);self.instances.append(self)
    def GetLeftMargin(self):return self.settings['SetLeftMargin'][0]
    def GetRightMargin(self):return self.settings['SetRightMargin'][0]
    def GetBottomMargin(self):return self.settings['SetBottomMargin'][0]
    def GetTopMargin(self):return self.settings['SetTopMargin'][0]
class Canvas(Dummy):
    def SaveAs(self,path):Path(path).write_text('ROOT boundary mock; not an actual rendered image')
class Graph(Dummy):
    def SetPoint(self,*args):pass
    def SetPointError(self,*args):pass

def fake_root():
    return types.SimpleNamespace(TCanvas=Canvas,TPad=Pad,TH1D=Hist,TGraphErrors=Graph,
        TLatex=Dummy,TPaveText=Dummy,TLine=Line,TLegend=Dummy,
        kRed=2,kGreen=3,kBlue=4,kBlack=1,kGray=920,kWhite=0)

class RenderTests(unittest.TestCase):
    def test_two_shared_root_rows_preserve_counts_and_old_axes(self):
        cfg,h,n=fixture()
        raw=np.arange(n,dtype=float)+10.;data=raw*1.05
        class Parent:
            def GetBinError(self,i):return 1.
        histogram=types.SimpleNamespace(mc_hists=h,GetDataHistogram=lambda:Parent())
        class Prior:
            K=116;L=np.eye(n)
            def evaluate(self,residual):return 5.,3.,2.,np.asarray(residual)*.1
        package=types.ModuleType('tools');package.__path__=[]
        modules={'tools':package,'tools.StitchedPlotLayout':layout_module,'ROOT':fake_root()}
        Hist.instances=[];Pad.instances=[];Dummy.texts=[];Dummy.text_calls=[];Line.instances=[]
        with tempfile.TemporaryDirectory() as td,mock.patch.dict(sys.modules,modules):
            path=plot_module.PlotNormalizedFluxPrior(histogram,Prior(),data,raw,raw*.99,
                dict(m=45.23,ue4=0.,umu4=.079,utau4=0.),cfg,td,'test','MAD','residual',1.)
            self.assertTrue(path.is_file());self.assertTrue(path.with_suffix('.pdf').is_file())
        self.assertEqual(len(Pad.instances),4)  # two main axes and two ratio axes
        self.assertEqual(Dummy.texts.count('Energy (GeV)'),1)
        for pad in Pad.instances:
            if '_spectrum' in pad.args[0]:self.assertEqual(pad.GetBottomMargin(),0.)
            else:self.assertEqual(pad.GetTopMargin(),0.)
        pads={p.args[0]:p for p in Pad.instances}
        me_ratio=pads['normalized_prior_ME_ratio']
        le_main=pads['normalized_prior_LE_spectrum']
        self.assertEqual(me_ratio.args[3],le_main.args[5])
        self.assertEqual(me_ratio.GetBottomMargin(),0.)
        self.assertEqual(le_main.GetTopMargin(),0.)
        headings=[t for t in Dummy.texts if t.startswith('#splitline{')]
        self.assertEqual(len(headings),6)
        self.assertEqual(Dummy.texts.count('0.8'),2)
        # White missing-slot masks may not erase any full-width frame edge.
        for pad in Pad.instances:
            left,right=pad.GetLeftMargin(),1-pad.GetRightMargin()
            for y in (pad.GetBottomMargin(),1-pad.GetTopMargin()):
                self.assertTrue(any(np.allclose(line.args,(left,y,right,y)) for line in Line.instances))
        # Both spectrum tops have ticks at actual retained-bin edges, not labels.
        _,_,row_samples=layout_module.stitched_era_rows(layout_module.physical_samples(cfg,h,n))
        for row,era in enumerate(('ME','LE')):
            pad=pads['normalized_prior_'+era+'_spectrum'];high=1-pad.GetTopMargin()
            height=pad.args[5]-pad.args[3]
            expected=set(float(x) for sample in row_samples[row] for x in sample['xedges'])
            for x in expected:
                xx=.075+x/60.*.9
                self.assertTrue(any(np.allclose(line.args,(xx,high,xx,high-.004/height)) for line in Line.instances))
        header=[(args,settings) for args,settings in Dummy.text_calls
                if args[-1].startswith(('MAD:','#chi^{2}_{null}','#Delta m','Null: residual'))]
        self.assertEqual(len(header),4)
        self.assertTrue(all(settings['SetTextFont']==(62,) for _,settings in header))
        self.assertTrue(all(settings['SetTextSize'][0]>=.0195 for _,settings in header))
        self.assertTrue(all('SetLogx' not in p.settings for p in Pad.instances))
        for sample in layout_module.physical_samples(cfg,h,n):
            era='ME' if sample['row']==0 else 'LE'
            hist=next(x for x in Hist.instances if x.name==era+'_'+sample['name']+'_raw')
            np.testing.assert_array_equal(hist.values[1:-1],raw[sample['start']:sample['end']+1])
            self.assertEqual(hist.settings['SetLineColor'],(3,))  # red+1
        self.assertFalse(any(x.name.startswith('LE_rhc_elastic_') for x in Hist.instances))
        self.assertFalse(any(x.name.startswith('ME_fhc_nue_selection_') for x in Hist.instances))
        frames=[h for h in Hist.instances if h.name.endswith('_frame')]
        self.assertEqual(len(frames),4)
        for frame in frames:
            if 'ratio_frame' not in frame.name:
                self.assertEqual(frame.x.settings['SetLabelSize'],(0.,))
                self.assertEqual(frame.x.settings['SetTickLength'],(0.,))
        self.assertTrue(all(h.y.settings['SetTitle']==('Stitched-bin content',)
                            for h in frames if 'ratio_frame' not in h.name))
    def test_aligned_channel_slots_and_source_edge_labels(self):
        cfg,h,n=fixture();samples=layout_module.physical_samples(cfg,h,n)
        span,slots,rows=layout_module.stitched_era_rows(samples)
        self.assertEqual(span,60.)
        self.assertEqual(len(rows[0]),4);self.assertEqual(len(rows[1]),5)
        self.assertEqual([s['col'] for s in rows[0]],[0,1,4,5])
        self.assertEqual([s['col'] for s in rows[1]],[0,2,3,4,5])
        for col in (0,4,5):
            me=next(s for s in rows[0] if s['col']==col)
            le=next(s for s in rows[1] if s['col']==col)
            self.assertEqual((me['xedges'][0],me['xedges'][-1]),(le['xedges'][0],le['xedges'][-1]))
        mu=next(s for s in rows[0] if s['col']==4)
        self.assertEqual(len(mu['xedges']),26)
        self.assertEqual([label for x,label in mu['energy_ticks']],['3','5.5','10','20'])
        self.assertEqual(mu['energy_ticks'][0][0],mu['xedges'][7])
    def test_balanced_widths_and_nueel_ticks(self):
        cfg,h,n=fixture()
        span,slots,rows=layout_module.stitched_era_rows(layout_module.physical_samples(cfg,h,n))
        self.assertEqual([s['xhigh']-s['xlow'] for s in slots],[6.,6.,12.,12.,12.,12.])
        for sample in rows[0]+rows[1]:
            if sample['kind']=='elastic':
                self.assertEqual([label for x,label in sample['energy_ticks']],['0.8','3.0','6.0','9.0'])
                expected=np.array([0.,2.,3.5,5.])+slots[sample['col']]['xlow']
                np.testing.assert_allclose([x for x,label in sample['energy_ticks']],expected)

    def test_native_root_render_when_available(self):
        try:
            import ROOT
        except ImportError:
            self.skipTest('Native ROOT rendering is tested when installing on GPVM')
        ROOT.gROOT.SetBatch(True)
        cfg,h,n=fixture();raw=np.arange(n,dtype=float)+10.
        histogram=types.SimpleNamespace(mc_hists=h,GetDataHistogram=lambda:types.SimpleNamespace(GetBinError=lambda i:1.))
        class Prior:
            K=116;L=np.eye(n)
            def evaluate(self,r):return 5.,3.,2.,np.asarray(r)*.1
        package=types.ModuleType('tools');package.__path__=[]
        with tempfile.TemporaryDirectory() as td,mock.patch.dict(sys.modules,
            {'tools':package,'tools.StitchedPlotLayout':layout_module}):
            path=plot_module.PlotNormalizedFluxPrior(histogram,Prior(),raw,raw,raw*.99,
                dict(m=45.23,ue4=0.,umu4=.079,utau4=0.),cfg,td,'native_test','TEST','residual',1.)
            self.assertEqual(path.read_bytes()[:8],b'\x89PNG\r\n\x1a\n')
            self.assertEqual(path.with_suffix('.pdf').read_bytes()[:4],b'%PDF')

    def test_saved_plot_bypasses_prior_solve(self):
        cfg,h,n=fixture();raw=np.arange(n,dtype=float)+10.
        values=dict(null=raw,null_profiled=raw+1,best_profiled=raw+2,
            null_result=(5.,3.,2.,np.ones(n)),best_result=(4.,3.,1.,np.ones(n)*2))
        histogram=types.SimpleNamespace(mc_hists=h,GetDataHistogram=lambda:types.SimpleNamespace(GetBinError=lambda i:1.))
        # A prior without evaluate proves that saved plotting does not solve pulls.
        prior=types.SimpleNamespace(K=116)
        package=types.ModuleType('tools');package.__path__=[]
        with tempfile.TemporaryDirectory() as td,mock.patch.dict(sys.modules,
            {'tools':package,'tools.StitchedPlotLayout':layout_module,'ROOT':fake_root()}):
            plot_module.PlotNormalizedFluxPrior(histogram,prior,raw,raw,raw,
                dict(m=45.23,ue4=0.,umu4=.079,utau4=0.),cfg,td,'test','MAD',
                'residual',1.,saved_values=values)

if __name__=='__main__':unittest.main()
