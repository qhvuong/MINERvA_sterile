#!/usr/bin/env python3
"""Restore the QE low-recoil systematic without changing nominal MEC safeguards."""
import argparse
import ast
import math
from pathlib import Path
import shutil
import tempfile

BASE_HELPER = '''    def _low_recoil_2p2h_applies(self):
        # Nominal low-recoil correction: MEC on nuclear targets only.
        return self.mc_intType == 8 and self.mc_targetZ >= 2

'''
VAR_HELPER = '''    def _low_recoil_2p2h_applies(self):
        # MAT variation 3 enhances QE instead of MEC. Variations 1/2
        # enhance selected MEC pairs. Keep hydrogen excluded in both.
        if self.mc_targetZ < 2:
            return False
        if self.universe_number == 3:
            return self.mc_intType == 1
        return self.universe_number in (0, 1, 2) and self.mc_intType == 8

'''
OLD = 'if self.mc_intType == 8 and self.mc_targetZ >= 2:'
NEW = 'if self._low_recoil_2p2h_applies():'


def prepare(source):
    tree = ast.parse(source)
    classes = {n.name: n for n in tree.body if isinstance(n, ast.ClassDef)}
    if '_low_recoil_2p2h_applies' in source:
        raise RuntimeError('Applicability helper already exists; inspect the current version')
    base, varied = classes['CVPythonUniverse'], classes['Universe2p2h']
    methods = {n.name: n for n in base.body if isinstance(n, ast.FunctionDef)}
    names = ('GetStandardWeight', 'GetStandardWeightV4p3p0',
             'GetStandardWeightV4p3p1', 'GetStandardWeightV4p4p1', 'GetStandardWeightV1')
    expected = sum(ast.get_source_segment(source, methods[n]).count(OLD) for n in names)
    if source.count(OLD) != 4 or expected != 4:
        raise RuntimeError('Expected four documented MEC safeguards; source differs')
    lines = source.splitlines(keepends=True)
    # Insert before existing methods; reverse order keeps AST line locations valid.
    insertions = [(methods['GetStandardWeightV4p3p0'].lineno - 1, BASE_HELPER),
                  (next(n.lineno for n in varied.body if isinstance(n, ast.FunctionDef)) - 1,
                   VAR_HELPER)]
    for position, code in sorted(insertions, reverse=True):
        lines.insert(position, code)
    result = ''.join(lines).replace(OLD, NEW)
    ast.parse(result)
    return result


def harness(source):
    tree = ast.parse(source)
    classes = {n.name: n for n in tree.body if isinstance(n, ast.ClassDef)}
    env = {'math': math, 'SystematicsConfig': type('Config', (), {'USE_SWAPPED': False})}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            try:
                value = ast.literal_eval(node.value)
            except (ValueError, TypeError):
                continue
            for target in node.targets:
                if isinstance(target, ast.Name):
                    env[target.id] = value
    base_names = ('GetStandardWeightV4p3p0', '_low_recoil_2p2h_applies')
    methods = [n for n in classes['CVPythonUniverse'].body
               if isinstance(n, ast.FunctionDef) and n.name in base_names]
    exec(compile(ast.Module(body=methods, type_ignores=[]), '<reviewed methods>', 'exec'), env)
    class Event:
        mc_incoming = 14
        mc_incomingE = 4000.
        mc_Q2 = 1.
        mc_w = 1.
        mc_targetZ = 6
        mc_intType = 8
        q0 = 200.
        q3 = 400.
        variation = None
        def __init__(self): self.calls = 0
        def GetGenieWeight(self): return 1.
        def GetFluxAndCVWeight(self, *args): return 1.
        def Getq0True(self): return self.q0
        def Getq3True(self): return self.q3
        def GetLowRecoil2p2hWeight(self):
            self.calls += 1
            if self.variation == 3:
                return 1.7 if self.mc_intType == 1 else 1.
            return 1.5 if self.mc_intType == 8 else 1.
        def GetRPAWeight(self): return 1.
        def GetMyLowQ2PiWeight(self, *args): return 1.
        def GetCOHPionWeight(self): return 1.
        def GetLECOHPionWeight(self): return 1.
        def GetGeantHadronWeight(self): return 1.
        def GetMyMinosEfficiencyWeight(self): return 1.
    for name in base_names:
        if name in env: setattr(Event, name, env[name])
    env['CVPythonUniverse'] = Event
    class Varied(Event): pass
    helper = next((n for n in classes['Universe2p2h'].body
                   if isinstance(n, ast.FunctionDef) and n.name == '_low_recoil_2p2h_applies'), None)
    if helper:
        var_env = {}
        exec(compile(ast.Module(body=[helper], type_ignores=[]), '<varied helper>', 'exec'), var_env)
        Varied._low_recoil_2p2h_applies = var_env['_low_recoil_2p2h_applies']
    return Event, Varied


def test(original, candidate):
    before, old_varied = harness(original)
    after, varied = harness(candidate)
    checks = 0
    # Verify nominal weight and calls stay identical across types, targets,
    # and both valid and invalid kinematics.
    for interaction in (1, 2, 3, 4, 8):
        for target in (1, 6):
            for q3 in (400., float('nan')):
                a, b = before(), after()
                for event in (a, b):
                    event.mc_intType, event.mc_targetZ, event.q3 = interaction, target, q3
                assert a.GetStandardWeightV4p3p0() == b.GetStandardWeightV4p3p0()
                assert a.calls == b.calls
                checks += 1
    for variation in (1, 2, 3):
        for interaction in (1, 8):
            for target in (1, 6):
                for q3 in (400., float('nan')):
                    b = varied()
                    b.variation = b.universe_number = variation
                    b.mc_intType, b.mc_targetZ, b.q3 = interaction, target, q3
                    eligible = target >= 2 and ((variation == 3 and interaction == 1)
                                                 or (variation in (1, 2) and interaction == 8))
                    active = eligible and math.isfinite(q3)
                    weight = b.GetStandardWeightV4p3p0()
                    expected = (1.7 if variation == 3 else 1.5) if active else 1.
                    assert weight == expected, (variation, interaction, target, q3, weight)
                    assert b.calls == int(active)
                    checks += 1
    # The motivating regression must fail before and pass after.
    a, b = old_varied(), varied()
    for event in (a, b):
        event.mc_intType = 1
        event.universe_number = event.variation = 3
    assert a.GetStandardWeightV4p3p0() == 1.
    assert b.GetStandardWeightV4p3p0() == 1.7
    # Finite inputs returning a nonfinite MAT result must still raise.
    for interaction, variation in ((8, 1), (1, 3)):
        b = varied(); b.mc_intType = interaction
        b.variation = b.universe_number = variation
        b.GetLowRecoil2p2hWeight = lambda: float('nan')
        try: b.GetStandardWeightV4p3p0()
        except RuntimeError: pass
        else: raise AssertionError('Nonfinite-result rejection disappeared')
        checks += 1
    print(f'PASS {checks} controlled checks: nominal weights/call scope, QE variation 3, MEC variations, hydrogen, nonfinite guards')
    print('These are Python control-flow tests; installed MAT/event validation still follows on GPVM.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo', type=Path, required=True)
    ap.add_argument('--apply', action='store_true')
    args = ap.parse_args()
    path = args.repo.resolve() / 'tools/SystematicsUniverse.py'
    original = path.read_text()
    candidate = prepare(original)
    test(original, candidate)
    if not args.apply:
        print('Check passed. Repeat with --apply to install locally.')
        return
    backup = Path(tempfile.mkdtemp(prefix='qe-2p2h-backup-', dir=str(args.repo.resolve().parent)))
    shutil.copy2(path, backup / path.name)
    path.write_text(candidate)
    print('Updated:', path)
    print('Backup:', backup / path.name)
    print('No git operations, configuration changes, or selection jobs performed.')


if __name__ == '__main__':
    main()
