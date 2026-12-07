"""ROOT-free numerical and metadata regressions for the unified driver."""
import contextlib
import io
import json
import math
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
import make_nue_elastic_prediction as prediction
import nueel_cross_sections as xs
from nueel_prediction_math import integration_kernel
import prepare_nueel_flux_templates as templates


class AxisHist:
    def __init__(self,edges,values=None):
        self.edges=np.asarray(edges,float)
        self.values=np.zeros(len(edges)-1) if values is None else np.asarray(values,float).copy()
    def GetNbinsX(self):return len(self.values)
    def GetBinLowEdge(self,i):return self.edges[i-1]
    def GetBinWidth(self,i):return self.edges[i]-self.edges[i-1]
    def GetBinContent(self,i):return self.values[i-1]
    def SetBinContent(self,i,value):self.values[i-1]=value


def scalar_reference(flux,out,flavor,pot,targets,area,dsigma):
    """Independent scalar loops in the original LE operation order."""
    total=0.
    for j in range(1,flux.GetNbinsX()+1):
        width=flux.GetBinWidth(j)
        enu=flux.GetBinLowEdge(j)+.5*width
        value=flux.GetBinContent(j)
        if enu<=0 or width<=0 or value==0:continue
        flux_bin=value*width
        flux_bin*=pot
        flux_bin*=1.e-4 if area=='m2' else 1.
        for i in range(1,out.GetNbinsX()+1):
            low=out.GetBinLowEdge(i);high=low+out.GetBinWidth(i)
            n=max(20,int((high-low)/.05));step=(high-low)/n
            amount=0.
            for k in range(n):
                te=low+(k+.5)*step-xs.ME
                if te<=0 or te>xs.te_max(enu):continue
                amount+=flux_bin*dsigma(enu,te)*step*targets
            out.SetBinContent(i,out.GetBinContent(i)+amount)
            total+=amount
    return total


class Rad:
    def get(self,e,y):return .01*(1.+.1*math.log(e))*y


class Tests(unittest.TestCase):
    def test_bin_center_matches_original_scalar_order_all_flavors_and_models(self):
        fe=np.array([.1,1.,4.,12.]);ee=np.array([.8,2.,3.,5.,9.,100.])
        for flavor in xs.FLAVORS:
            for model in ('lo','tomalak'):
                ds=(lambda e,t:xs.dsigma_dTe_lo(e,t,flavor)) if model=='lo' else (
                    lambda e,t:xs.dsigma_dTe_tomalak(e,t,flavor,Rad()))
                k=integration_kernel(fe,ee,ds,xs.ME,'bin-center',np=np)
                for flux in (np.array([1.,.8,.3]),np.array([-.2,.4,.1]),np.array([0.,0.,0.])):
                    for area in ('m2','cm2'):
                        h=AxisHist(ee)
                        scalar_reference(AxisHist(fe,flux),h,flavor,2.e20,1.98e30,area,ds)
                        value=k@flux*2.e20*1.98e30*(1.e-4 if area=='m2' else 1.)
                        np.testing.assert_allclose(value,h.values,rtol=3.e-13,atol=1.e-13)

    def test_bin_center_signed_1000_universes_and_exposure_linearity(self):
        fe=np.array([.1,1.,4.,12.]);ee=np.array([.8,2.,3.])
        ds=lambda e,t:xs.dsigma_dTe_lo(e,t,'numu')
        k=integration_kernel(fe,ee,ds,xs.ME,'bin-center',np=np)
        u=np.random.default_rng(719).normal(.4,.8,(1000,3))
        expected=[]
        for flux in u:
            out=AxisHist(ee)
            scalar_reference(AxisHist(fe,flux),out,'numu',2.e20,1.98e30,'m2',ds)
            expected.append(out.values)
        actual=(u@k.T)*2.e20*1.98e30*1.e-4
        np.testing.assert_allclose(actual,expected,rtol=2.e-12,atol=2.e-13)
        np.testing.assert_allclose((3*u+5*u)@k.T,3*(u@k.T)+5*(u@k.T),rtol=1.e-12,atol=1.e-50)

    def test_gauss_analytic_thresholds_and_flux_bin_subdivision(self):
        edges=np.array([1.,2.]);ee=np.array([0.,.5,1.,3.])
        k=integration_kernel(edges,ee,lambda e,t:1.,0.,'gauss',8,16,np)
        np.testing.assert_allclose(k[:,0],[.5,.5,.5],rtol=1.e-13,atol=1.e-13)
        fine=integration_kernel(np.array([1.,1.5,2.]),ee,lambda e,t:1.,0.,'gauss',8,16,np)
        np.testing.assert_allclose(fine@np.ones(2),k[:,0],rtol=1.e-13,atol=1.e-13)
        ds=lambda e,t:xs.dsigma_dTe_lo(e,t,'nue')
        a=integration_kernel(np.array([1.,2.,8.]),np.array([.8,2.,3.,9.]),ds,xs.ME,'gauss',8,32,np)
        b=integration_kernel(np.array([1.,2.,8.]),np.array([.8,2.,3.,9.]),ds,xs.ME,'gauss',16,64,np)
        np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-52)

    def test_cross_section_choices_and_temporary_factors(self):
        self.assertEqual(xs.xsec_scales('tomalak'),dict(nue=1.,nuebar=1.,numu=1.018,numubar=.982))
        self.assertEqual(xs.xsec_scales('lo'),{f:1. for f in xs.FLAVORS})
        # LO needs no correction CSV directory and never fits ROOT graphs.
        for flavor in xs.FLAVORS:
            self.assertGreater(xs.cross_section(flavor,'lo')(5.,1.),0.)
        with self.assertRaises(ValueError):xs.cross_section('nue','lo',sin2thetaW=2.)

    def test_template_settings_from_le_and_lo_references(self):
        meta=dict(era='LE',beam='FHC',target_electrons=1.98e30,xsec_model='lo',
                  sin2thetaW=.23,integration_method='gauss',
                  inputs=[dict(flavor=f,path=f+'.root',data_POT=2.,playlist='LE1') for f in xs.FLAVORS])
        rows=templates.sources_from_metadata(meta)
        self.assertEqual({r['integration_method'] for r in rows},{'gauss'})
        self.assertEqual({r['xsec_model'] for r in rows},{'lo'})
        self.assertEqual({r['sin2thetaW'] for r in rows},{.23})
        self.assertEqual({r['era'] for r in rows},{'LE'})
        meta['integration_method']='bin-center'
        self.assertEqual(templates.sources_from_metadata(meta)[0]['integration_method'],'bin-center')

    def test_driver_all_eras_modes_and_cross_sections(self):
        # Exercise real CLI routing, flavor sums, metadata and matrix propagation.
        # Only ROOT I/O and CSV graph fits are doubled; integration is real.
        class Hist:
            def GetXaxis(self):return self
            def SetTitle(self,*a):pass
            def SetBinContent(self,*a):pass
            def SetBinError(self,*a):pass
            def SetDirectory(self,*a):pass
            def Write(self,*a):pass
        class File:
            def __init__(self,*a):pass
            def IsZombie(self):return False
            def cd(self):pass
            def Close(self):pass
        root=types.ModuleType('ROOT')
        root.gROOT=types.SimpleNamespace(SetBatch=lambda *a:None)
        root.TH1=types.SimpleNamespace(AddDirectory=lambda *a:None)
        root.TFile=File;root.TH1D=lambda *a:Hist();root.TObjString=lambda *a:Hist()
        pu=types.ModuleType('PlotUtils');pu.__path__=[]
        loader=types.ModuleType('PlotUtils.LoadPlotUtilsLib')
        fake_modules={'ROOT':root,'PlotUtils':pu,'PlotUtils.LoadPlotUtilsLib':loader}
        fe=np.array([.1,1.,4.,12.]);cv=np.array([1.,.8,.3])
        u=np.array([[1.,.8,.3],[-.1,.7,.2],[1.2,.9,.4]])
        out_hists={}
        def store_hist(ROOT,name,edges,central,universes,band):
            out_hists[name]=(central.copy(),universes.copy());return Hist()
        def factory(flavor,model,*a):
            return lambda e,t:xs.dsigma_dTe_lo(e,t,flavor)*(1.01 if model=='tomalak' else 1.)
        with tempfile.TemporaryDirectory() as td:
            for era,beam,playlist in (('LE','FHC','LE1'),('ME','FHC','ME1D'),('ME','RHC','ME5A')):
                for mode in ('bin-center','gauss'):
                    for model in ('tomalak','lo'):
                        output=Path(td)/(era+'_'+beam+'_'+mode+'_'+model+'.root')
                        args=['--era',era,'--beam',beam,'--playlist',playlist,'--pot','2e20',
                              '--integration',mode,'--xsec',model,'--n-universes','3','--output',str(output)]
                        with patch.dict('sys.modules',fake_modules),patch.object(prediction,'read_flux',return_value=(fe,cv,u)),\
                             patch.object(prediction,'mnv_hist',side_effect=store_hist),\
                             patch.object(prediction,'write_matrix'),patch.object(prediction.xs,'cross_section',side_effect=factory),\
                             patch.object(prediction,'load_paper',return_value=(dict(numerical_edges_GeV=xs.PAPER_LEPTON_ENERGY_EDGES,source={},normalization={}),np.zeros(13),np.eye(13))),\
                             contextlib.redirect_stdout(io.StringIO()):
                            self.assertEqual(prediction.main(args),0)
                        meta=json.loads(output.with_suffix('.json').read_text())
                        self.assertEqual((meta['era'],meta['integration_method'],meta['xsec_model']),(era,mode,model))
                        self.assertEqual(meta['target_electrons'],1.98e30 if era=='LE' else 1.99e30)
                        self.assertTrue(all('gen2thin' in r['path'] for r in meta['inputs']))
                        for i in (0,1):
                            np.testing.assert_allclose(out_hists['h_nue_elastic_total'][i],
                                sum(out_hists['h_nue_elastic_'+f][i] for f in xs.FLAVORS),rtol=1.e-13)
                        if era=='LE':self.assertIsNone(meta['paper_source'])


if __name__=='__main__':unittest.main(verbosity=2)
