import csv
import math
import shutil
import subprocess
from pathlib import Path
import tempfile
import unittest

from pot_correlation import read_pulls, replacement_factors
from prepare_test_filelist import select_files


class POTTests(unittest.TestCase):
    def test_branch_binding_enables_reads_and_resets_addresses(self):
        compiler = shutil.which('c++')
        if not compiler:
            self.skipTest('C++ compiler unavailable')
        source = Path(__file__).with_name('test_branch_io.cpp')
        with tempfile.TemporaryDirectory() as td:
            binary = Path(td)/'test_branch_io'
            subprocess.run([compiler, '-std=c++11', '-Wall', '-Wextra', '-Werror',
                            str(source), '-o', str(binary)], check=True,
                           capture_output=True, text=True)
            subprocess.run([str(binary)], check=True, capture_output=True, text=True)

    def test_subset_skips_comments_and_defaults_to_requested_count(self):
        text = '# comment\n\nroot://one\n  # another\nroot://two\n'
        self.assertEqual(select_files(text, '1'), ['root://one'])
        self.assertEqual(select_files(text, 'all'), ['root://one', 'root://two'])
        with self.assertRaises(ValueError): select_files(text, '0')
        with self.assertRaises(ValueError): select_files(text, '3')

    def test_shifted_product_retains_nonpot_and_replaces_pot(self):
        le = [.49702113168314099, 1.9563940509082931, -.75459418911486864,
              -.72897102020552729, -.73335357125453537]
        me = [.64065684124596645, -.49456147756427526, -.38980606803670526,
              -.50750966146790155, -.059609336778521538]
        # Distinct event/energy responses and signed PPFX values: the scalar
        # factor must work for every event, then commute with histogram sums.
        offset = 3
        c = replacement_factors(le, me, offset, .02, .02)
        for u in range(len(le)):
            s = (u + offset) % len(le)
            original = expected = 0.
            for nonpot, ppfx, cv in [(1.3, .9, 2.), (.7, 1.2, .4),
                                    (1.1, -.03, 3.)]:
                original += cv * ppfx * nonpot * (1 + .02 * le[s])
                expected += cv * ppfx * nonpot * (1 + .02 * me[u])
            self.assertTrue(math.isclose(original*c[u], expected, rel_tol=1.e-14))

    def test_me_zero_is_exact_identity(self):
        z = [.64, -.49, 0., 1.2]
        self.assertEqual(replacement_factors(z, z, 0, .02, .02), [1.]*4)

    def test_native_me_pot_survives_weighted_flat_average(self):
        z = [.64, -.49, 0., 1.2]
        cv = [2., 7., .5]
        nonpot = [[.9, 1.1, .8, 1.2], [1.2, .95, 1.3, .7], [.8, .9, 1., 1.1]]
        flat = [sum(cv[i]*nonpot[i][u]*(1+.02*z[u]) for i in range(3))/sum(cv)
                for u in range(4)]
        for offset in (509, 811):
            factors = replacement_factors(z, z, offset, .02, .02)
            for u in range(4):
                s = (u+offset)%4
                expected = sum(cv[i]*nonpot[i][s] for i in range(3))/sum(cv)*(1+.02*z[u])
                self.assertAlmostEqual(flat[s]*factors[u], expected, places=14)

    def test_le_zero_still_needs_common_me_sequence(self):
        self.assertNotEqual(replacement_factors([.5, -.7], [-.2, .3], 0,
                                               .02, .02), [1., 1.])

    def test_same_output_target_across_eras_and_modes(self):
        le, me = [.5, -.7, .3], [-.2, .3, .8]
        for pulls, offset in [(le, 509), (le, 811), (me, 0), (me, 677)]:
            c = replacement_factors(pulls, me, offset, .02, .02)
            for u in range(3):
                restored = (1+.02*pulls[(u+offset)%3])*c[u]
                self.assertAlmostEqual(restored, 1+.02*me[u], places=14)

    def test_invalid_factor_is_rejected(self):
        with self.assertRaises(ValueError):
            replacement_factors([-50.], [0.], 0, .02, .02)
        with self.assertRaises(ValueError):
            replacement_factors([float('nan')], [0.], 0, .02, .02)

    def test_csv_ids_and_exact_column(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)/'pulls.csv'
            p.write_text('universe,POT,POTcounting\n1,.3,.9\n0,.5,.8\n')
            self.assertEqual(read_pulls(p, 'POT', 2), [.5, .3])
            self.assertEqual(read_pulls(p, 'POTcounting', 2), [.8, .9])
            with self.assertRaises(ValueError): read_pulls(p, 'pot', 2)
            p.write_text('universe,POT\n0,.5\n0,.7\n')
            with self.assertRaises(ValueError): read_pulls(p, 'POT', 2)
            p.write_text('universe,POT\n0,.5\n')
            with self.assertRaises(ValueError): read_pulls(p, 'POT', 2)


if __name__ == '__main__':
    unittest.main()
