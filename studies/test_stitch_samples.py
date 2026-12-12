"""ROOT-free tests of sample discovery and production statistical algebra."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import importlib.util
_helper_spec = importlib.util.spec_from_file_location(
    '_review_stitch_samples', Path(__file__).resolve().parents[1] / 'tools/StitchSamples.py')
_helper = importlib.util.module_from_spec(_helper_spec)
_helper_spec.loader.exec_module(_helper)
discover_samples = _helper.discover_samples
planned_order = _helper.planned_order
ratio_sources = _helper.ratio_sources
from test_stitch_joint_statistics import fixture


def entry(kind='muon'):
    if kind=='elastic':
        return dict(prediction='prediction.root', flux_oscillation_model='model.npz')
    out=dict(data='data.root', mc='mc.root')
    if kind=='electron': out.update(bkgfit='fit.root', swap_mc='swap.root')
    return out


def inputs():
    return dict(elastic_era='BOTH', fhc_elastic=entry('elastic'),
        fhc_ccnue=entry('electron'), rhc_ccnuebar=entry('electron'),
        fhc_ccnumu=entry(), rhc_ccnumubar=entry(),
        fhc_elastic_me=entry('elastic'), rhc_elastic_me=entry('elastic'),
        fhc_ccnumu_me=entry(), rhc_ccnumubar_me=entry())


class Tests(unittest.TestCase):
    def test_existing_seven_sample_order(self):
        cfg=inputs(); del cfg['fhc_ccnumu_me']; del cfg['rhc_ccnumubar_me']
        specs=discover_samples(cfg)
        direct=['fhc_elastic','fhc_elastic_me','rhc_elastic_me',
                'fhc_nue_selection','rhc_nue_selection','fhc_numu_selection','rhc_numu_selection']
        self.assertEqual(planned_order(specs)[0],direct)
        ratio=planned_order(specs,True)[0]
        self.assertEqual(ratio,[n.replace('nue_selection','ratio') for n in direct])

    def test_all_current_nine_and_future_eleven(self):
        cfg=inputs(); specs=discover_samples(cfg)
        self.assertEqual(len(specs),9)
        order,pairs=planned_order(specs,True)
        self.assertEqual(len(pairs),2)
        self.assertIn('fhc_numu_selection_me',order)
        cfg['fhc_ccnue_me']=entry('electron');cfg['rhc_ccnuebar_me']=entry('electron')
        order,pairs=planned_order(discover_samples(cfg),True)
        self.assertEqual(len(order),11);self.assertEqual(len(pairs),4)
        for p in pairs:
            self.assertEqual(p['numerator'].endswith('_me'),p['denominator'].endswith('_me'))

    def test_no_cross_beam_or_era_pair(self):
        cfg=dict(fhc_ccnue=entry('electron'), fhc_ccnumu_me=entry(), rhc_ccnumubar=entry())
        order,pairs=planned_order(discover_samples(cfg),True)
        self.assertEqual(pairs,[]);self.assertEqual(len(order),3)

    def test_disabled_pending_jobs(self):
        cfg=inputs();cfg['fhc_ccnue_me']=dict(enabled=False)
        self.assertEqual(len(discover_samples(cfg)),9)
        cfg['fhc_ccnue_me']['enabled']=True
        with self.assertRaisesRegex(ValueError,'requires data'): discover_samples(cfg)

    def test_unknown_and_duplicate_rejected(self):
        for extra in ({'fhc_ccnmuu':entry()}, {'fhc_ccnumu_le':entry()}):
            cfg=inputs();cfg.update(extra)
            with self.assertRaises(ValueError): discover_samples(cfg)
        with self.assertRaises(ValueError): discover_samples(dict(rhc_elastic=entry('elastic')))
        with self.assertRaises(ValueError): discover_samples(dict(fhc_ccnumu_me=dict(entry(),era='LE')))

    def test_subsets_explicit_era_and_order(self):
        cfg=dict(fhc_ccnumu=dict(entry(),era='ME'))
        specs=discover_samples(cfg);self.assertEqual(specs[0]['name'],'fhc_numu_selection_me')
        order,_=planned_order(discover_samples(inputs()))
        self.assertEqual(planned_order(discover_samples(inputs()),requested=order[::-1])[0],order[::-1])
        with self.assertRaises(ValueError): planned_order(discover_samples(inputs()),requested=['missing'])

    def test_legacy_me_only_elastic_names_canonicalized(self):
        specs=discover_samples(dict(elastic_era='ME',fhc_elastic=entry('elastic'),rhc_elastic=entry('elastic')))
        self.assertEqual([s['name'] for s in specs],['fhc_elastic_me','rhc_elastic_me'])

    def test_staged_tests_ignore_external_tools_package(self):
        import os
        with tempfile.TemporaryDirectory() as td:
            package=Path(td)/'tools';package.mkdir()
            (package/'__init__.py').write_text('raise RuntimeError("External tools package imported")\n')
            env=dict(os.environ, PYTHONPATH=td)
            result=subprocess.run([sys.executable,'-m','unittest','discover','-s',
                str(Path(__file__).resolve().parent),'-p','test_stitch_joint_statistics.py'],
                env=env,cwd=td,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)

    def test_plan_runs_without_root_or_config(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'inputs.json';p.write_text(json.dumps({'pilot':inputs()}))
            driver=Path(__file__).resolve().parents[1]/'oscillations/stitch.py'
            import os
            package=Path(td)/'tools';package.mkdir()
            (package/'__init__.py').write_text('raise RuntimeError("External tools package imported")\n')
            env=dict(os.environ, PYTHONPATH=td)
            result=subprocess.run([sys.executable,str(driver),'--plan','--ratio',
                '--stitch-input-config',str(p),'--stitch-input-set','pilot'],capture_output=True,text=True,check=True,env=env)
            d=json.loads(result.stdout);self.assertEqual(len(d['samples']),9)
            self.assertIn('rhc_numu_selection_me',d['stitch_keys'])

    def test_dynamic_ratio_jacobian_all_eras_and_beams(self):
        old,_=fixture('ratio'); expected=old.StatisticalResidualCovariance()
        for beam in ('fhc','rhc'):
            for suffix in ('','_me'):
                obj=copy.deepcopy(old)
                def rename(k):
                    if k=='fhc_elastic': return k
                    return k.replace('fhc_',beam+'_')+suffix
                for field in ('data_hists','mc_hists','joint_stat_inputs','hist_config'):
                    setattr(obj,field,{rename(k):v for k,v in getattr(obj,field).items()})
                obj.stitchKeys=[rename(k) for k in obj.stitchKeys]
                np.testing.assert_allclose(obj.StatisticalResidualCovariance(),expected)
                self.assertEqual(ratio_sources(beam+'_ratio'+suffix),
                    (beam+'_numu_selection'+suffix,beam+'_nue_selection'+suffix))

    def test_independent_era_statistics(self):
        le,_=fixture('ratio'); me=copy.deepcopy(le)
        cov=le.StatisticalResidualCovariance()
        le.hist_config={k:v for k,v in le.hist_config.items() if k!='fhc_elastic'}
        for field in ('mc_hists','data_hists','joint_stat_inputs'):
            dest=getattr(le,field)
            for k,v in getattr(me,field).items():
                if k!='fhc_elastic': dest[k+'_me']=v
        # Two independent ratio+muon pairs and one elastic bin.
        le.hist_config={'fhc_ratio':[0],'fhc_numu_selection':[1],
                        'fhc_ratio_me':[2],'fhc_numu_selection_me':[3],'fhc_elastic':[4]}
        Hist=type(le.mc_hist)
        order=['fhc_ratio','fhc_numu_selection','fhc_ratio_me','fhc_numu_selection_me','fhc_elastic']
        le.mc_hist=Hist([le.mc_hists[k].values[0] for k in order])
        le.data_hist=Hist([le.data_hists[k].values[0] for k in order])
        result=le.StatisticalResidualCovariance()
        np.testing.assert_allclose(result[:2,:2],cov[:2,:2])
        np.testing.assert_allclose(result[2:4,2:4],cov[:2,:2])
        np.testing.assert_array_equal(result[:2,2:4],0)

if __name__=='__main__': unittest.main()
