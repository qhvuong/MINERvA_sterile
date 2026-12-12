#!/usr/bin/env python3
"""Run an already-instrumented selection with Python allocation snapshots.

No source files are written. Run in the same configured analysis environment
as eventSelection.py. All arguments after -- are passed to that driver.
"""
import argparse
import ast
import gc
import hashlib
import json
from pathlib import Path
import sys
import tracemalloc
import ctypes
import inspect
import textwrap
import importlib.abc
import importlib.machinery


def vector_factory_tree(source, filename):
    """Replace XYZVector construction/factory references in one module only."""
    tree = ast.parse(source, filename=filename)
    locations = []
    class FactoryCalls(ast.NodeTransformer):
        def visit_Attribute(self, node):
            if ast.unparse(node) == 'ROOT.Math.XYZVector':
                locations.append(node.lineno)
                return ast.copy_location(ast.Name(id='_selection_xyzvector_factory',
                                                   ctx=ast.Load()), node)
            return self.generic_visit(node)
    tree = FactoryCalls().visit(tree)
    if not locations:
        raise RuntimeError('No XYZVector references found in target module')
    ast.fix_missing_locations(tree)
    return compile(tree, filename, 'exec'), locations


class VectorFactoryFinder(importlib.abc.MetaPathFinder):
    """Candidate patch applied at import, never written to the source file."""
    def __init__(self, factory):
        self.factory = factory
        self.originals = {}
        self.loaded = False

    def find_spec(self, fullname, path=None, target=None):
        if fullname != 'tools.SystematicsUniverse':
            return None
        spec = importlib.machinery.PathFinder.find_spec(fullname, path)
        if spec is None or spec.origin is None or not spec.origin.endswith('.py'):
            raise RuntimeError('Cannot find analysis SystematicsUniverse.py')
        filename = Path(spec.origin)
        raw = filename.read_bytes()
        code, locations = vector_factory_tree(raw.decode(), str(filename))
        self.originals[filename] = raw
        finder = self
        class Loader(importlib.abc.Loader):
            def create_module(self, spec): return None
            def exec_module(self, module):
                module.__dict__['_selection_xyzvector_factory'] = finder.factory
                exec(code, module.__dict__)
                finder.loaded = True
                print('[VECTOR_FACTORY] ' + json.dumps(dict(
                    module=fullname, source=str(filename), lines=locations,
                    original_sha256=hashlib.sha256(raw).hexdigest(),
                    note='Candidate substitution in memory only')), flush=True)
        spec.loader = Loader()
        return spec


def prepare_vector_factory():
    import ROOT
    ok = ROOT.gInterpreter.Declare('''
    #include "Math/Vector3D.h"
    namespace MinervaSelectionMemoryStudyV1 {
        ROOT::Math::XYZVector MakeXYZVector(double x, double y, double z) {
            return ROOT::Math::XYZVector(x, y, z);
        }
    }
    ''')
    if not ok:
        raise RuntimeError('Failed to compile candidate XYZVector factory')
    factory = ROOT.MinervaSelectionMemoryStudyV1.MakeXYZVector
    # Compare type, components and ownership before importing analysis code.
    for xyz in ((0.,0.,0.), (100.,200.,3000.), (-500.,1e-9,-800.)):
        old, new = ROOT.Math.XYZVector(*xyz), factory(*xyz)
        if type(old) is not type(new) or not new.__python_owns__:
            raise RuntimeError('Factory changed vector type or ownership')
        for name in ('X','Y','Z','R','Theta'):
            if float(getattr(old,name)()) != float(getattr(new,name)()):
                raise RuntimeError('Factory vector mismatch: ' + name)
    print('[VECTOR_FACTORY] PASS original/factory vector type, components, magnitude, angle and ownership', flush=True)
    return VectorFactoryFinder(factory)


class Mallinfo2(ctypes.Structure):
    _fields_ = [(k, ctypes.c_size_t) for k in
                ('arena', 'ordblks', 'smblks', 'hblks', 'hblkhd', 'usmblks',
                 'fsmblks', 'uordblks', 'fordblks', 'keepcost')]


class NativeTrace:
    """glibc heap accounting; phase deltas locate growth, not proof of a leak."""
    def __init__(self):
        self.libc = ctypes.CDLL(None)
        self.libc.mallinfo2.argtypes = []
        self.libc.mallinfo2.restype = Mallinfo2
        self.libc.malloc_trim.argtypes = [ctypes.c_size_t]
        self.libc.malloc_trim.restype = ctypes.c_int
        self.active = False
        self.rows = {}
        self.labels = {}
        self.pending = []

    def usage(self):
        m = self.libc.mallinfo2()
        return m.uordblks + m.hblkhd

    def snapshot(self):
        m = self.libc.mallinfo2()
        rss = next(int(l.split()[1]) / 1024. for l in
                   Path('/proc/self/status').read_text().splitlines()
                   if l.startswith('VmRSS:'))
        return dict(RSS_MiB=rss, used_plus_mmap_MiB=(m.uordblks+m.hblkhd)/1048576.,
                    malloc_used_MiB=m.uordblks/1048576.,
                    malloc_free_MiB=m.fordblks/1048576.,
                    malloc_mmap_MiB=m.hblkhd/1048576.)

    def boundary(self, phase, universe, before):
        if not self.active:
            return
        if before:
            key_id = id(universe)
            if key_id not in self.labels:
                self.labels[key_id] = str(universe.ShortName())
            key = (phase, self.labels[key_id])
            self.rows.setdefault(key, [0, 0])
            self.pending.append((key, self.usage()))
        else:
            used = self.usage()
            key, old = self.pending.pop()
            self.rows[key][0] += 1
            self.rows[key][1] += used-old

    def hook(self, stage):
        if stage == 'plotRecoKin after plots' or stage.startswith('plotRecoKin event '):
            print('[NATIVE_TRACE] ' + json.dumps(dict(stage=stage, **self.snapshot())), flush=True)
        if stage == 'plotRecoKin event 1000':
            self.active = True
        elif stage == 'plotRecoKin event 1999':
            self.active = False
            rows = [dict(phase=p, universe=u, calls=n, net_MiB=b/1048576.)
                    for (p, u), (n, b) in self.rows.items()]
            rows.sort(key=lambda r: abs(r['net_MiB']), reverse=True)
            print('[NATIVE_PHASES] ' + json.dumps([r for r in rows if abs(r['net_MiB']) > 0.001]), flush=True)
            print('[NATIVE_TRACE] ' + json.dumps(dict(stage='before GC and trim', **self.snapshot())), flush=True)
            collected = gc.collect()
            print('[NATIVE_TRACE] ' + json.dumps(dict(stage='after GC', collected=collected,
                                                      **self.snapshot())), flush=True)
            result = self.libc.malloc_trim(0)
            print('[NATIVE_TRACE] ' + json.dumps(dict(stage='after malloc_trim', result=result,
                                                      **self.snapshot())), flush=True)


class AllocationTrace:
    def __init__(self):
        self.previous = None
        self.previous_stage = None

    def emit(self, stage, **values):
        print('[ALLOCATION_TRACE] ' + json.dumps(dict(stage=stage, **values)), flush=True)

    def hook(self, stage):
        if stage == 'plotRecoKin after plots':
            tracemalloc.start(1)
            self.emit(stage, note='Started Python allocation tracing after booking')
            self.previous = tracemalloc.take_snapshot()
            self.previous_stage = stage
        elif stage in ('plotRecoKin event 1000', 'plotRecoKin event 1999'):
            if not tracemalloc.is_tracing():
                raise RuntimeError('Missing after-plots checkpoint')
            current, peak = tracemalloc.get_traced_memory()
            snapshot = tracemalloc.take_snapshot()
            stats = snapshot.compare_to(self.previous, 'lineno')
            self.emit(stage, python_current_MiB=current / 1048576.,
                      python_peak_MiB=peak / 1048576.,
                      tracer_overhead_MiB=tracemalloc.get_tracemalloc_memory() / 1048576.,
                      allocated_blocks=sys.getallocatedblocks(),
                      comparison_from=self.previous_stage,
                      net_change_MiB=sum(s.size_diff for s in stats) / 1048576.,
                      top_changes=[dict(location=str(s.traceback),
                                        KiB=s.size_diff / 1024.,
                                        blocks=s.count_diff) for s in stats[:20]])
            self.previous = snapshot
            self.previous_stage = stage
            if stage.endswith('1999'):
                # The normal pilot stops at 2,000 events. Collect only here,
                # after the measurements, to distinguish cyclic garbage.
                before = tracemalloc.get_traced_memory()[0]
                collected = gc.collect()
                after = tracemalloc.get_traced_memory()[0]
                self.emit(stage + ' garbage collection', collected=collected,
                          python_released_MiB=(before - after) / 1048576.)


def install_kinematics_probe(cls, audit):
    """Wrap individual reco-kinematics statements in memory, keeping globals.

    Detail deltas are nested inside the CalculateKinematics totals and must
    not be added to those parent totals.
    """
    original = cls.CalculateRecoKinematics
    source_lines, first_line = inspect.getsourcelines(original)
    source = textwrap.dedent(''.join(source_lines))
    tree = ast.parse(source)
    function = tree.body[0]
    if (not isinstance(function, ast.FunctionDef)
            or function.name != 'CalculateRecoKinematics'
            or function.decorator_list
            or original.__code__.co_freevars):
        raise RuntimeError('Unrecognized reco-kinematics method; refusing to instrument')
    filename = inspect.getsourcefile(original)
    hook_name = '_selection_native_kin_boundary'
    function_globals = original.__globals__
    if hook_name in function_globals:
        raise RuntimeError('Kinematics detail hook already installed')

    class Details(ast.NodeTransformer):
        def wrap(self, node):
            # Assignments include vector construction, branch reads, recoil
            # and available-energy evaluation. Expression statements may
            # mutate a vector; retain the original operation exactly once.
            label = 'kin:%d %s' % (first_line + node.lineno - 1,
                                   ast.get_source_segment(source, node).splitlines()[0].strip())
            def call(before):
                return ast.Expr(value=ast.Call(func=ast.Name(id=hook_name, ctx=ast.Load()),
                    args=[ast.Constant(label), ast.Attribute(value=ast.Name(id='self', ctx=ast.Load()),
                    attr='event', ctx=ast.Load()), ast.Constant(before)], keywords=[]))
            before = ast.copy_location(call(True), node)
            after = ast.copy_location(call(False), node)
            protected = ast.copy_location(ast.Try(body=[node], handlers=[], orelse=[],
                                                  finalbody=[after]), node)
            return [before, protected]
        def visit_Assign(self, node):
            return self.wrap(node)
        def visit_Expr(self, node):
            return node if isinstance(node.value, ast.Constant) else self.wrap(node)

    Details().visit(function)
    ast.fix_missing_locations(tree)
    ast.increment_lineno(tree, first_line - 1)
    function_globals[hook_name] = audit.boundary
    result = {}
    exec(compile(tree, filename, 'exec'), function_globals, result)
    cls.CalculateRecoKinematics = result['CalculateRecoKinematics']
    print('[NATIVE_TRACE] Reco-kinematics statement probe installed in memory; SHA256 ' +
          hashlib.sha256(source.encode()).hexdigest(), flush=True)


def instrument_in_memory(source, filename, native=False, details=False):
    tree = ast.parse(source, filename=filename)
    helpers = [n for n in tree.body if isinstance(n, ast.FunctionDef)
               and n.name == '_selection_memory']
    if len(helpers) != 1 or 'SELECTION MEMORY AUDIT V1' not in source:
        raise RuntimeError('This launcher needs the installed memory-audit V1 driver')
    hook = ast.Expr(value=ast.Call(func=ast.Name(id='_allocation_audit_hook', ctx=ast.Load()),
                                   args=[ast.Name(id='stage', ctx=ast.Load())], keywords=[]))
    helpers[0].body.append(hook)
    if details:
        imports = [n for n in tree.body if isinstance(n, ast.ImportFrom)
                   and n.module == 'tools.KinematicsCalculator'
                   and any(a.name == 'KinematicsCalculator' and a.asname is None for a in n.names)]
        if len(imports) != 1:
            raise RuntimeError('Unexpected kinematics import')
        at = tree.body.index(imports[0]) + 1
        tree.body.insert(at, ast.copy_location(
            ast.parse('_install_kinematics_probe(KinematicsCalculator)').body[0], imports[0]))
    if native:
        methods = {'SetEntry', 'ResetWeight', 'CalculateKinematics', 'Classify', 'Process'}

        class PhaseTransformer(ast.NodeTransformer):
            def visit_Expr(self, node):
                call = node.value
                if (isinstance(call, ast.Call) and isinstance(call.func, ast.Attribute)
                        and call.func.attr in methods):
                    method = call.func.attr
                    before = ast.parse('_native_boundary(%r, universe, True)' % method).body[0]
                    after = ast.parse('_native_boundary(%r, universe, False)' % method).body[0]
                    return [ast.copy_location(before, node), node, ast.copy_location(after, node)]
                return node

        functions = [n for n in tree.body if isinstance(n, ast.FunctionDef)
                     and n.name == 'plotRecoKin']
        if len(functions) != 1:
            raise RuntimeError('Missing reco event loop')
        loops = [n for n in ast.walk(functions[0]) if isinstance(n, ast.For)
                 and isinstance(n.target, ast.Name) and n.target.id == 'counter']
        if len(loops) != 1:
            raise RuntimeError('Unexpected reco loop structure')
        PhaseTransformer().visit(loops[0])
    ast.fix_missing_locations(tree)
    return compile(tree, filename, 'exec')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, required=True)
    parser.add_argument('--native', action='store_true', help='Measure glibc heap and event-loop phase deltas')
    parser.add_argument('--native-details', action='store_true', help='Also measure individual reco-kinematics statements; implies --native')
    parser.add_argument('--vector-factory', action='store_true', help='Test C++ XYZVector factory in SystematicsUniverse in memory only')
    parser.add_argument('driver_args', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    driver = args.repo.resolve() / 'selection/eventSelection.py'
    source = driver.read_bytes()
    native = args.native or args.native_details
    code = instrument_in_memory(source.decode(), str(driver), native=native, details=args.native_details)
    forwarded = args.driver_args
    if forwarded[:1] == ['--']:
        forwarded = forwarded[1:]
    if '--testing' not in forwarded:
        parser.error('Pass --testing for this short diagnostic; full production is not intended')
    audit = NativeTrace() if native else AllocationTrace()
    sys.argv = [str(driver)] + forwarded
    sys.path.insert(0, str(driver.parent))
    print('[ALLOCATION_TRACE] driver SHA256 ' + hashlib.sha256(source).hexdigest(), flush=True)
    namespace = dict(__name__='__main__', __file__=str(driver), __package__=None,
                     _allocation_audit_hook=audit.hook)
    if native:
        namespace['_native_boundary'] = audit.boundary
    if args.native_details:
        namespace['_install_kinematics_probe'] = lambda cls: install_kinematics_probe(cls, audit)
    finder = None
    if args.vector_factory:
        if 'tools.SystematicsUniverse' in sys.modules:
            raise RuntimeError('Analysis universes already imported; use a fresh Python process')
        finder = prepare_vector_factory()
        sys.meta_path.insert(0, finder)
    try:
        exec(code, namespace)
    finally:
        if finder is not None:
            sys.meta_path.remove(finder)
            for path, original in finder.originals.items():
                if path.read_bytes() != original:
                    raise RuntimeError('Universe source changed externally during diagnostic')
            print('[VECTOR_FACTORY] Source files unchanged; candidate was process-local', flush=True)
            if not finder.loaded:
                print('[VECTOR_FACTORY] ERROR: candidate module did not finish loading', flush=True)
        if driver.read_bytes() != source:
            raise RuntimeError('Driver changed externally during the diagnostic')
        print('[ALLOCATION_TRACE] Driver source unchanged', flush=True)


if __name__ == '__main__':
    main()
