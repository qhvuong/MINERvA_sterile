#!/usr/bin/env python3
"""Numerical and adapter checks; no ROOT installation required."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import nueel_flux_model as core
import prepare_nueel_flux_templates as builder


class Axis:
    def __init__(self,edges):self.edges=edges
    def GetBinLowEdge(self,i):return self.edges[i-1]


class Hist:
    def __init__(self,a):self.a=np.asarray(a,float)
    def GetDimension(self):return 2
    def GetNbinsX(self):return self.a.shape[1]-2
    def GetNbinsY(self):return self.a.shape[0]-2
    def GetXaxis(self):return Axis([0.,.2,.6])
    def GetYaxis(self):return Axis([0.,1.,2.])
    def GetNcells(self):return self.a.size
    def GetBinContent(self,i):return float(self.a.ravel()[i])
    def GetBinError(self,i):return float(np.sqrt(self.a.ravel()[i]))


class Key:
    def __init__(self,name):self.name=name
    def GetName(self):return self.name


class File:
    def __init__(self,family):
        a=np.zeros((4,4));a[1,1]=7;a[2,2]=3
        b=np.zeros((4,4));b[1,2]=2;b[2,1]=8
        self.h={builder.PREFIX+'_'+family:Hist(a),
                builder.PREFIX+'_'+family+'WrongSign':Hist(b)}
    def GetListOfKeys(self):return [Key(k) for k in self.h]
    def Get(self,name):return self.h[name]
    def Close(self):pass


class Tests(unittest.TestCase):
    def test_core(self):core.self_test()

    def test_metadata_keeps_source_exposures(self):
        def leaf(pl,pot):
            return dict(beam='FHC',target_electrons=1.99e30,xsec_model='tomalak',
                        inputs=[dict(flavor=f,path=pl+'_'+f+'.root',data_POT=pot,playlist=pl) for f in core.FLAVORS])
        meta=dict(beam='FHC',inputs=[dict(metadata=leaf('ME1D',3)),dict(metadata=leaf('ME1M',5))])
        rows=builder.sources_from_metadata(meta)
        self.assertEqual(len(rows),8)
        self.assertEqual(sum(r['pot'] for r in rows if r['initial_flavor']=='nue'),8)
        meta['inputs'][0]['metadata']['xsec_model']='lo'
        with self.assertRaises(ValueError):builder.sources_from_metadata(meta)

    def test_rhc_and_fhc_flavor_mapping(self):
        def fake(ROOT,path):return File('CCNuE' if '/antinu_e/' in str(path) or '/nu_e/' in str(path) else 'CCNuMu')
        with patch.object(builder,'open_root',fake):
            _,fhc=builder.read_templates('ME_FHC',Path('/base'),None,np,'error')
            _,rhc=builder.read_templates('ME_RHC',Path('/base'),None,np,'error')
        np.testing.assert_allclose(fhc['nue']['pdf'],rhc['nuebar']['pdf'])
        np.testing.assert_allclose(fhc['numu']['pdf'],rhc['numubar']['pdf'])
        self.assertNotEqual(fhc['nue']['pdf'].tolist(),rhc['nue']['pdf'].tolist())

    def test_legacy_quadrature(self):
        # On this domain all electron bins lie below Tmax at the Enu midpoint.
        k=builder.legacy_kernel(np.array([2.,4.]),np.array([.1,.4,.9]),lambda e,t:1.,0.,np)
        np.testing.assert_allclose(k[:,0],[.6,1.],atol=1e-13)
        self.assertTrue(np.all(np.isfinite(k)))

    def test_model_roundtrip(self):
        a=dict(electron_edges=np.array([0.,1.]),loe_edges=np.array([0.,.4]),
               b0_pdf=np.array([[1.]]),b0_flux_cv=np.array([2.]),
               b0_flux_u=np.array([[2.],[3.]]),b0_kernel_e=np.array([[5.]]),
               b0_kernel_mu=np.array([[1.]]))
        meta=dict(schema='nueel-flux-model-v1',n_universes=2,blocks=[dict(key='b0',initial_flavor='numu')])
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'model.npz';np.savez_compressed(p,metadata_json=json.dumps(meta),**a)
            m=core.FluxModel.load(p)
            np.testing.assert_allclose(m.predict()[0],[2.])
            _,parts=m.predict(5,.1,.1,0)
            self.assertGreater(parts['numu_to_e'][0],0)
            self.assertEqual(parts['numu_to_tau'][0],0)
            with self.assertRaises(ValueError):m.predict(5,.6,.6,0)

    def test_empty_shapes_are_not_silently_filled(self):
        p,donor,counts,neff=core.normalize_shapes([[2,0],[0,0]],[[4,0],[0,0]],'error')
        self.assertEqual(p[1].sum(),0)
        self.assertEqual(neff[0],1)
        p,donor,_,_=core.normalize_shapes([[2,0],[0,0]],[[4,0],[0,0]],'nearest')
        self.assertEqual(donor[1],0)
        self.assertEqual(p[1].sum(),1)


if __name__=='__main__':unittest.main()
