#!/usr/bin/env python3
"""Independent numerical checks; no ROOT required."""
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.stats import multivariate_normal

BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE))
spec=importlib.util.spec_from_file_location('tools.FluxPriorStudy',BASE/'tools/FluxPriorStudy.py')
core=importlib.util.module_from_spec(spec);sys.modules[spec.name]=core;spec.loader.exec_module(core)
FluxStudy,sample_ranges,lcurve,conditional_sample_scan=(getattr(core,k) for k in ('FluxStudy','sample_ranges','lcurve','conditional_sample_scan'))

def fixture(n=12,universes=73):
    rng=np.random.default_rng(821)
    a=rng.normal(size=(n,n));C=a@a.T+np.eye(n)*.7
    shifts=rng.normal(size=(universes,n))@rng.normal(size=(n,n))
    r=rng.normal(size=n)*5
    return C,shifts,r


def direct(study,r,k,s):
    B=study.modes[:,:k];V=study.C+s*s*B@B.T
    return float(r@np.linalg.solve(V,r)),float(np.linalg.slogdet(V)[1]-np.linalg.slogdet(study.C)[1])


class MathTests(unittest.TestCase):
    def test_covariance_inversion_and_gaussian_density(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        for k in (0,1,5,e.rank):
            for s in (0.,.01,1.,3.,64.):
                row=e.evaluate(r,k,s,details=True);q,ld=direct(e,r,k,s)
                np.testing.assert_allclose(row['chi2'],q,rtol=1e-9,atol=1e-8)
                np.testing.assert_allclose(row['logdet_ratio'],ld,rtol=1e-9,atol=1e-8)
                V=C+s*s*e.modes[:,:k]@e.modes[:,:k].T
                nll=-2*multivariate_normal.logpdf(r,mean=np.zeros(len(r)),cov=V)
                self.assertAlmostEqual(row['marginal_objective']+e.logdetC+len(r)*np.log(2*np.pi),nll,places=7)
                self.assertAlmostEqual(sum(row['bin_chi2_contributions']),q,places=7)

    def test_direct_normal_equation_pulls(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        for k in (0,4,e.rank):
            for s in (.1,1.,10.):
                B=e.modes[:,:k]
                a=np.linalg.solve(B.T@np.linalg.solve(C,B)+np.eye(k)/s**2,B.T@np.linalg.solve(C,r))
                row=e.evaluate(r,k,s,details=True)
                np.testing.assert_allclose(row['base_pulls'],a,rtol=1e-8,atol=1e-9)
                np.testing.assert_allclose(row['correction'],B@a,rtol=1e-8,atol=1e-9)
                self.assertAlmostEqual(row['pull_penalty'],a@a/s**2,places=7)

    def test_mean_centering_and_duplicate_universe_invariance(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        np.testing.assert_allclose(e.F,np.cov(A,rowvar=False,bias=True),rtol=1e-12,atol=1e-12)
        e2=FluxStudy(C,np.tile(A,(3,1))+4)
        np.testing.assert_allclose(e.F,e2.F,rtol=1e-12,atol=1e-12)
        for s in (.3,1.,8.):self.assertAlmostEqual(e.evaluate(r,scale=s)['chi2'],e2.evaluate(r,scale=s)['chi2'],places=9)
        self.assertLess(e.check_closure(e.F),1e-12)
        with self.assertRaises(ValueError):e.check_closure(1.1*e.F)

    def test_nested_K_has_fixed_unit_scale_and_expected_tradeoff(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        rows=[e.evaluate(r,k,1.) for k in range(e.rank+1)]
        self.assertTrue(np.all(np.diff([v['chi2'] for v in rows])<=1e-10))
        self.assertTrue(np.all(np.diff([v['residual_chi2'] for v in rows])<=1e-10))
        self.assertTrue(np.all(np.diff([v['pull_penalty'] for v in rows])>=-1e-10))
        self.assertTrue(all(v['scale']==1 for v in rows))
        for v in rows:self.assertAlmostEqual(v['base_pull_norm'],v['standardized_pull_norm'])

    def test_scale_changes_variance_and_lambda_and_monotone_chi2(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        scales=np.geomspace(.01,64,50);rows=[e.evaluate(r,scale=float(s)) for s in scales]
        self.assertTrue(np.all(np.diff([v['chi2'] for v in rows])<=1e-9))
        for v in rows:self.assertAlmostEqual(v['lambda_effective'],1/v['scale']**2)
        # Covariance factor four for standard-deviation scale two.
        q,_=direct(e,r,e.rank,2.)
        self.assertAlmostEqual(q,r@np.linalg.solve(C+4*e.F,r),places=8)

    def test_known_one_mode_scale_optimum_and_boundary(self):
        C=np.eye(3);A=np.array([[2.,0,0],[-2.,0,0]])
        e=FluxStudy(C,A);r=np.array([3.,2.,1.])
        optimum=e.select_scale(r,np.geomspace(.01,10,100))
        self.assertAlmostEqual(optimum['scale'],np.sqrt(2),places=6)
        self.assertFalse(optimum['upper_boundary'])
        tiny=e.select_scale(np.array([np.sqrt(1+4*.01**2),0.,0.]),np.geomspace(.05,10,21))
        self.assertAlmostEqual(tiny['scale'],.01,places=5)
        self.assertEqual(e.select_scale(np.zeros(3),[0.,.1,1.,10.])['scale'],0.)
        self.assertTrue(e.select_scale(np.array([1000.,0,0]),[0.,.1,1.,2.])['upper_boundary'])

    def test_conditional_prediction_equals_direct_gaussian_conditioning(self):
        C,A,r=fixture(n=6);e=FluxStudy(C,A)
        groups=sample_ranges({'ME_future_e':dict(start=0,end=2),'LE_ratio':dict(start=3,end=5)},6)
        rows=conditional_sample_scan(e,r,groups,[0.,1.,3.])
        for row in rows:
            V=C+row['scale']**2*e.F
            for g in groups:
                hold=np.arange(g['start'],g['end']+1);train=np.setdiff1d(np.arange(6),hold)
                Vtt=V[np.ix_(train,train)];Vht=V[np.ix_(hold,train)]
                conditional_mean=Vht@np.linalg.solve(Vtt,r[train])
                conditional_cov=V[np.ix_(hold,hold)]-Vht@np.linalg.solve(Vtt,Vht.T)
                delta=r[hold]-conditional_mean
                expected=delta@np.linalg.solve(conditional_cov,delta)+np.linalg.slogdet(conditional_cov)[1]
                self.assertAlmostEqual(row['samples'][g['name']],expected,places=7)

    def test_rank_zero_and_singular_covariance_failures(self):
        e=FluxStudy(np.eye(3),np.zeros((10,3)))
        self.assertEqual(e.rank,0)
        self.assertFalse(e.select_scale(np.ones(3),[0,1,10])['identified'])
        self.assertEqual(e.evaluate(np.ones(3))['chi2'],3)
        for C,A in ((np.zeros((3,3)),np.ones((10,3))),(np.eye(3),np.ones((1,3))),(np.eye(3),np.ones((10,2)))):
            with self.assertRaises((ValueError,np.linalg.LinAlgError)):FluxStudy(C,A)
        C,A,r=fixture();A[0,0]=np.nan
        with self.assertRaises(ValueError):FluxStudy(C,A)

    def test_rotation_and_bin_unit_invariance(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        units=np.diag(np.geomspace(.01,100,len(r)))
        transformed=FluxStudy(units@C@units,A@units)
        for k in (2,e.rank):
            a=e.evaluate(r,k,2.);b=transformed.evaluate(units@r,k,2.)
            self.assertAlmostEqual(a['chi2'],b['chi2'],places=7)
            self.assertAlmostEqual(a['marginal_objective'],b['marginal_objective'],places=7)

    def test_generalized_sample_mapping_includes_future_channels(self):
        cfg={name:dict(start=i*2,end=i*2+1) for i,name in enumerate(['fhc_elastic','rhc_elastic_me','fhc_nue_selection_me','rhc_nue_selection_me','future_channel'])}
        self.assertEqual(len(sample_ranges(cfg,10,list(cfg))),5)
        for invalid in ({'a':dict(start=1,end=2)},{'a':dict(start=0,end=1),'b':dict(start=1,end=3)}):
            with self.assertRaises(ValueError):sample_ranges(invalid,4)
        with self.assertRaises(ValueError):sample_ranges(cfg,10,list(reversed(cfg)))

    def test_Lcurve_no_assumed_elbow_and_finite_serialization(self):
        C,A,r=fixture();e=FluxStudy(C,A)
        rows=[e.evaluate(r,k) for k in range(e.rank+1)]
        result=lcurve(rows);json.dumps(result,allow_nan=False)
        self.assertIsNone(lcurve(rows[:3])['candidate'])
        json.dumps(e.evaluate(r,0,0),allow_nan=False)

    def test_existing_normalized_driver_parity(self):
        # Compare against the installed driver when supplied by the installer.
        p=Path(os.environ.get('FLUX_PRIOR_BASELINE_DRIVER',str(BASE/'oscillations/fitData_normalizedFluxPrior.py')))
        if not p.exists():self.skipTest('Existing normalized fit driver not in test tree')
        spec=importlib.util.spec_from_file_location('_baseline_normalized',p)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        C,A,r=fixture();e=FluxStudy(C,A)
        for k in (0,2,e.rank):
            for s in (.1,1.,32.):
                old=module.RetainedModeFluxPrior(C,A,k=k,scale=s).evaluate(r)
                new=e.evaluate(r,k,s,details=True)
                np.testing.assert_allclose(old[:3],[new[v] for v in ('chi2','residual_chi2','pull_penalty')],rtol=1e-8,atol=1e-8)
                np.testing.assert_allclose(old[3],new['correction'],rtol=1e-8,atol=1e-8)


class DriverTests(unittest.TestCase):
    def test_end_to_end_dynamic_samples_and_output_protection(self):
        spec=importlib.util.spec_from_file_location('_study_driver',BASE/'oscillations/studies/study_flux_prior.py')
        driver=importlib.util.module_from_spec(spec);spec.loader.exec_module(driver)
        C,A,r=fixture(n=12);e=FluxStudy(C,A)
        names=['fhc_elastic','fhc_ratio','rhc_numu_selection','fhc_nue_selection_me','rhc_nue_selection_me','new_unknown_sample']
        cfg={name:dict(start=i*2,end=i*2+1) for i,name in enumerate(names)}
        groups=sample_ranges(cfg,12,names);mc=np.ones(12)*100;data=mc+r
        loader=lambda *a:(object(),data,mc,C,C+e.F,A,groups,{'stitch_keys':names},lambda p:mc)
        with tempfile.TemporaryDirectory() as td:
            td=Path(td);config=td/'config.json';config.write_text(json.dumps(cfg));root=td/'dummy.root';root.write_bytes(b'fixture')
            argv=['study','--hist-config-tag','synthetic','--hist-config',str(config),'--root-file',str(root),'--output-dir',str(td/'out'),'--scale-points','21','--no-plots']
            with mock.patch.object(driver,'load_root',loader),mock.patch.object(sys,'argv',argv):driver.main()
            report=json.loads((td/'out/study_results.json').read_text())
            self.assertEqual(report['status'],'completed');self.assertEqual([s['name'] for s in report['samples']],names)
            self.assertEqual(len(report['scans']['null']['k_scan']),e.rank+1)
            row=report['scans']['null']['selected_snapshots']['nominal']
            self.assertAlmostEqual(sum(row['sample_chi2_contributions'].values()),row['chi2'],places=7)
            self.assertTrue((td/'out/study_inputs.npz').is_file())
            with mock.patch.object(sys,'argv',argv),self.assertRaises(SystemExit):driver.main()

    def test_diagnostic_plots_created_without_ROOT(self):
        spec=importlib.util.spec_from_file_location('_study_plot_test',BASE/'oscillations/studies/study_flux_prior.py')
        driver=importlib.util.module_from_spec(spec);spec.loader.exec_module(driver)
        C,A,r=fixture();e=FluxStudy(C,A)
        ks=e.scan(r,range(e.rank+1),np.ones(e.rank+1))
        scales=np.unique(np.r_[0.,1.,np.geomspace(.05,64,31)])
        ss=e.scan(r,[e.rank]*len(scales),scales)
        scans={'synthetic null':dict(k_scan=ks,scale_scan=ss,k_scan_lcurve=lcurve(ks),scale_scan_lcurve=lcurve(ss),nominal=e.evaluate(r))}
        with tempfile.TemporaryDirectory() as td:
            td=Path(td);driver.plot_scan(td,scans,e,{})
            for stem in ('k_scan','scale_scan','mode_eigenvalues'):
                for ext in ('png','pdf'):self.assertGreater((td/(stem+'.'+ext)).stat().st_size,1000)

    def test_toys_use_full_covariance_and_known_truth(self):
        spec=importlib.util.spec_from_file_location('_study_toys',BASE/'oscillations/studies/study_flux_prior.py')
        driver=importlib.util.module_from_spec(spec);spec.loader.exec_module(driver)
        C,A,r=fixture(n=6);e=FluxStudy(C,A)
        result=driver.toy_scan(e,np.geomspace(.05,16,21),120,[1.],311)['1.0']
        self.assertLess(abs(result['mean_chi2_at_true_scale']-6),.9)
        self.assertEqual(len(result['estimates']),120)

if __name__=='__main__':unittest.main(verbosity=2)
