"""Acceptance transport checks; synthetic data is never Apple hardware evidence."""
import copy
import importlib.util
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('apple_diagnostic',ROOT/'test/standalone_wheels/apple_diagnostic.py')
module = importlib.util.module_from_spec(spec)
with patch.object(sys, "path", sys.path.copy()):
    spec.loader.exec_module(module)


def fixture():
    rows=[dict(threads=t,seconds=.1,thread_relative_error=1e-14,cross_build_relative_error=1e-14) for t in (1,2,4)]
    lever=dict(correct=True,relative_error=1e-14,max_thread_relative_error=1e-14,max_cross_build_relative_error=1e-14,
               portable_threads=rows,native_threads=copy.deepcopy(rows))
    modal = {f'modal_t{t}': dict(kind='modal', threads=t, threaded_enabled=t > 1,
                                points=65, exact=True, elapsed_seconds=.2) for t in (1, 2, 4)}
    scan = dict(kind='scan', elapsed_seconds=.4, exact_once=True,
                worker_threads_ok=True, cleanup_ok=True)
    topology = dict(correct=True, modal_by_threads=modal, scan=scan,
                    modal_seconds=.2, scan_seconds=.4)
    return dict(dry_run=False, host=dict(system='Darwin', machine='arm64'),
                lto_recommendation='candidate only',
                levers=dict(neon_raman=lever, configured_blas_qdht=copy.deepcopy(lever),
                            process_thread_topology=topology))


class AppleAcceptance(unittest.TestCase):
    def test_complete_schema_preserves_diagnostic_scope(self):
        result=module.validate(fixture())
        self.assertEqual(result['status'],'passed');self.assertIn('no LTO promotion',result['scope'])

    def test_native_hardware_and_real_run_required(self):
        for change in ({'dry_run':True},{'host':{'system':'Linux','machine':'aarch64'}},{'host':{'system':'Darwin','machine':'x86_64'}}):
            with self.subTest(change=change),self.assertRaises(ValueError):module.validate(fixture()|change)

    def test_false_missing_or_nonfinite_correctness_rejected(self):
        for lever in ('neon_raman', 'configured_blas_qdht'):
            for key, value in [('correct', False), ('relative_error', 2e-6),
                               ('relative_error', float('nan')), ('relative_error', False),
                               ('max_thread_relative_error', -1), ('max_cross_build_relative_error', 2e-6)]:
                data = fixture()
                data['levers'][lever][key] = value
                with self.subTest(lever=lever, key=key, value=value), self.assertRaises(ValueError):
                    module.validate(data)
        data=fixture();del data['levers']['neon_raman']
        with self.assertRaises(ValueError):module.validate(data)

    def test_every_thread_and_topology_required(self):
        for change in ('missing','time','field','topology','modal','boolean time','boolean threads'):
            data=fixture();lever=data['levers']['neon_raman']
            if change=='missing':lever['native_threads'].pop()
            elif change=='time':lever['native_threads'][0]['seconds']=float('inf')
            elif change=='field':lever['native_threads'][0]['thread_relative_error']=1e-3
            elif change=='topology':data['levers']['process_thread_topology']['correct']=False
            elif change=='boolean time':lever['portable_threads'][0]['seconds']=True
            elif change=='boolean threads':lever['portable_threads'][0]['threads']=True
            else:data['levers']['process_thread_topology']['modal_by_threads']['modal_t1']['exact']=False
            with self.subTest(change=change),self.assertRaises(ValueError):module.validate(data)

    def test_worker_records_must_support_the_summary(self):
        for section, updates in (
                ('modal_t1', dict(threaded_enabled=True)),
                ('modal_t1', dict(threads=True)),
                ('modal_t2', dict(threads=4)),
                ('modal_t2', dict(elapsed_seconds=float('nan'))),
                ('modal_t4', dict(points=64)),
                ('modal_t4', dict(threaded_enabled=False)),
                ('modal_t4', dict(elapsed_seconds=.3)),
                ('scan', dict(exact_once=False)),
                ('scan', dict(cleanup_ok=False)),
                ('scan', dict(worker_threads_ok=1)),
                ('scan', dict(elapsed_seconds=0)),
                ('scan', dict(elapsed_seconds=.5))):
            data = fixture()
            topology = data['levers']['process_thread_topology']
            records = topology if section == 'scan' else topology['modal_by_threads']
            records[section].update(updates)
            with self.subTest(section=section, updates=updates), self.assertRaises(ValueError):
                module.validate(data)
        data = fixture()
        del data['levers']['process_thread_topology']['scan']
        with self.assertRaises(ValueError):
            module.validate(data)

    def test_per_build_maxima_and_paired_fields_cannot_disagree(self):
        for key in ('max_cross_build_relative_error', 'max_thread_relative_error', 'relative_error'):
            data = fixture()
            data['levers']['configured_blas_qdht'][key] = 0.
            with self.subTest(key=key), self.assertRaises(ValueError):
                module.validate(data)
        data = fixture()
        data['levers']['neon_raman']['native_threads'][0]['cross_build_relative_error'] = 0.
        with self.assertRaises(ValueError):
            module.validate(data)

    @unittest.skipIf(platform.system()=='Darwin' and platform.machine()=='arm64','failure-path check runs on non-Apple hosts')
    def test_real_non_apple_invocation_records_failure(self):
        # Keep the real child, argument parser and host check. The revision is
        # incidental to this failure path, and source archives have no .git.
        child = r"""
import runpy
import subprocess
import sys
from unittest.mock import patch

original = subprocess.check_output

def revision(command, *args, **kwargs):
    if command == ['git', 'rev-parse', 'HEAD']:
        return 'a' * 40 + '\n'
    return original(command, *args, **kwargs)

with patch.object(subprocess, 'check_output', revision):
    runpy.run_path(sys.argv.pop(1), run_name='__main__')
"""
        script = ROOT / 'test/standalone_wheels/apple_diagnostic.py'
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / 'result'
            result = subprocess.run(
                [sys.executable, '-I', '-c', child, str(script), '--output', str(output)],
                cwd=temporary, capture_output=True, text=True, timeout=30,
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn('run on native Apple Silicon', result.stderr)
            data = json.loads((output / 'validation.json').read_text(encoding='utf-8'))
            self.assertEqual(data['status'], 'failed')
            self.assertIn('run on native Apple Silicon', data['error'])
            self.assertEqual(data['revision'], 'a' * 40)
            self.assertEqual(data['host'], {'system': platform.system(), 'machine': platform.machine()})
            self.assertEqual(data['sources'][str(script.relative_to(ROOT))], module.digest(script))
            self.assertIn('finished', data)
            self.assertFalse((output / 'runner.log').exists())
            self.assertFalse((output / 'apple-quick.json').exists())


if __name__=='__main__':unittest.main()
