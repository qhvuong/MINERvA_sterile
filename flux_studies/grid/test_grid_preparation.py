import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest

from grid_plan import sample_config
from prepare_grid import choose_files
from stage_plotutils_python import locate_plotutils


class GridTests(unittest.TestCase):
    def test_plotutils_package_is_required_and_can_be_located(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            with self.assertRaises(FileNotFoundError): locate_plotutils(root)
            package=root/'PlotUtils';package.mkdir()
            (package/'__init__.py').write_text('')
            with self.assertRaises(FileNotFoundError): locate_plotutils(root)
            (package/'LoadPlotUtilsLib.py').write_text('')
            self.assertEqual(locate_plotutils(root), package)
            self.assertEqual(locate_plotutils(package), package)

    def test_offsets_and_source_modes(self):
        for label,offset in [('LE1:nue',509), ('LE5:numubar',811),
                             ('ME1D:numu',0), ('ME5A:numubar',677)]:
            t = sample_config(label)
            self.assertEqual(t['offset'], offset)
        self.assertTrue(sample_config('LE5:nuebar')['response_file'])
        self.assertIsNone(sample_config('ME1D:nue')['response_file'])
        for label in ['ME13D:numu', 'LE13A:nue', 'ME1D:nutau']:
            with self.assertRaises(ValueError): sample_config(label)
        for label in ['LE1:numubar', 'LE1:nuebar', 'LE5:numu', 'LE5:nue']:
            t = sample_config(label)
            self.assertEqual(t['source_csv'], 'assets/ME_pulls.csv')
            self.assertEqual(t['target_csv'], 'assets/ME_pulls.csv')
            self.assertTrue(t['flat_file'])
            self.assertIsNone(t['response_file'])

    def test_file_selection(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'files.txt'
            p.write_text('# skip\n\nroot://one\nroot://two\n')
            self.assertEqual(choose_files(p,'1'), ['root://one'])
            self.assertEqual(len(choose_files(p,'all')),2)
            p.write_text('root://BigGenie/file.root\n')
            with self.assertRaises(ValueError): choose_files(p,'1')

    def test_bundle_and_worker_are_portable_and_no_submission_occurs(self):
        here=Path(__file__).resolve().parent
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);repo=root/'repo';prefix=root/'opt';kit=repo/'flux_studies'
            repo.mkdir();prefix.mkdir();kit.mkdir();(repo/'file_option').mkdir()
            package=root/'PlotUtils';package.mkdir()
            (package/'__init__.py').write_text('import LoadPlotUtilsLib\n')
            (package/'LoadPlotUtilsLib.py').write_text('LOADER="fixture"\n')
            (repo/'setup.sh').write_text('# fake setup\n')
            for name in ['bin/setup_MAT.sh','bin/setup_MAT-MINERvA.sh',
                         'bin/setup_UnfoldUtils.sh','lib/libMAT.so','include/test.h',
                         'etc/MParamFiles/data/GENIE/spline_files/gxspl-nuclear-MINERVA_Full_v284.root',
                         'etc/MParamFiles/data/GENIE/spline_files/gxspl-nuclear-MINERVA_Full_v2126.root']:
                p=prefix/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('fixture')
            (prefix/'lib/link.so').symlink_to(prefix/'lib/libMAT.so')
            for name in ['compute_flux.py', 'FluxCalculatorLoop.cxx', 'FluxCalculatorLoop.h',
                         'Makefile', 'LinkDef.h']:
                (kit/name).write_text('# ROOT.TH1.AddDirectory(False)\n# FLAT_SOURCE_NATIVE_ME\n# POTCorrectionVersion potCorrections\n# def replacement_factors(\n')
            for pl in ['le1','le5','me1D','me5A']:
                (repo/'file_option'/('playlist_mc'+pl+'p8.txt')).write_text('root://one\nroot://two\n')
            for f in ['le.csv','me.csv','response.root']:(root/f).write_text('fixture')
            for f in ['fhc.csv', 'rhc.csv']:(root/f).write_text('fixture')
            command=[sys.executable,str(here/'prepare_grid.py'), '--repo',str(repo),
                     '--prefix',str(prefix),
                     '--plotutils-python-dir',str(package),
                     '--work-dir',str(root/'prepared'),'--stage-dir',str(root/'stage'),
                     '--output-dir',str(root/'hists'),'--log-dir',str(root/'logs'),
                     '--le-pulls',str(root/'le.csv'),'--me-pulls',str(root/'me.csv'),
                     '--le-response',str(root/'response.root')]
            command+=['--fhc-flat',str(root/'fhc.csv'), '--rhc-flat',str(root/'rhc.csv')]
            for s in ['LE1:nue','LE5:numubar','ME1D:numu','ME5A:numubar', 'LE1:nuebar', 'LE5:nue']:
                command+=['--sample',s]
            result=subprocess.run(command,check=True,capture_output=True,text=True)
            self.assertIn('Nothing was submitted',result.stdout)
            manifest=json.loads((root/'prepared/POTflux/manifest.json').read_text())
            self.assertEqual(len(manifest['tasks']),6)
            self.assertEqual(manifest['resources']['hours'],3)
            self.assertIn('code/compute_flux.py',manifest['sha256'])
            self.assertTrue(all(t['input_files']==1 for t in manifest['tasks']))
            with tarfile.open(next((root/'stage').glob('*.tar.gz'))) as tar:
                self.assertIn('POTflux/code/compute_flux.py',tar.getnames())
                self.assertIn('POTflux/code/FluxCalculatorLoop.cxx',tar.getnames())
                self.assertIn('POTflux/code/FluxCalculatorLoop.h',tar.getnames())
                self.assertIn('POTflux/code/Makefile',tar.getnames())
                self.assertNotIn('POTflux/code/compute_flux_pot_fixed.py',tar.getnames())
                self.assertNotIn('POTflux/code/libFluxLoop.so',tar.getnames())
                self.assertIn('POTflux/python/PlotUtils/LoadPlotUtilsLib.py',tar.getnames())
                self.assertIn('POTflux/assets/flat_beamfocus_FHC.csv',tar.getnames())
                self.assertIn('POTflux/assets/flat_beamfocus_RHC.csv',tar.getnames())
                self.assertEqual(tar.getmember('opt/lib/link.so').linkname,'libMAT.so')
                self.assertNotIn('repo',tar.getnames())
                self.assertTrue(all(m.mtime == 0 for m in tar.getmembers()))
                unpacked=root/'unpacked';tar.extractall(unpacked)
            env=dict(os.environ, PYTHONPATH=str(unpacked/'POTflux/python')+os.pathsep+
                     str(unpacked/'POTflux/python/PlotUtils'))
            imported=subprocess.run([sys.executable,'-S','-c',
                'import PlotUtils.LoadPlotUtilsLib as m; print(m.LOADER)'],
                cwd=root,env=env,check=True,capture_output=True,text=True)
            self.assertEqual(imported.stdout.strip(),'fixture')
            wrapper=(root/'prepared/worker.sh').read_text()
            self.assertIn('set -eo pipefail',wrapper)
            self.assertIn('make -C',wrapper)
            self.assertIn('root-config --cflags',wrapper)
            self.assertIn('-I$MINERVA_PREFIX/include',wrapper)
            runner=(unpacked/'POTflux/run_grid_task.py').read_text()
            self.assertIn("root/'code/compute_flux.py'",runner)
            self.assertNotIn('compute_flux_pot_fixed.py',runner)
            self.assertIn('--task-index "$PROCESS"',wrapper)
            self.assertIn('$MINERVA_PREFIX/lib/python:',wrapper)
            self.assertIn('$CONDOR_DIR_INPUT/POTflux/python/PlotUtils:',wrapper)
            self.assertIn('PASS ROOT/PlotUtils import preflight',wrapper)
            self.assertIn('MATFLUXANDWEIGHTFILES="$MINERVA_PREFIX/lib/data"',wrapper)
            submit=(root/'prepared/submit.sh').read_text()
            self.assertIn('-N 6',submit)
            subprocess.run(['bash','-n',str(root/'prepared/worker.sh')],check=True)
            subprocess.run(['bash','-n',str(root/'prepared/submit.sh')],check=True)


if __name__=='__main__':unittest.main()
