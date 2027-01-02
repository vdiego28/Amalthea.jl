"""Guard evidence gates in the separate performance runner; no synthetic physics."""
import copy
import importlib.util
import sys
from pathlib import Path
import tempfile
import unittest
import zipfile
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('python_performance',HERE/'python_performance/run.py')
runner=importlib.util.module_from_spec(spec)
with patch.object(sys, "path", sys.path.copy()):
    spec.loader.exec_module(runner)


class EvidenceGates(unittest.TestCase):
    def test_stability_requires_samples_and_precision(self):
        self.assertFalse(runner.statistics([1.]*9)['stable'])
        self.assertTrue(runner.statistics([1.]*10)['stable'])
        self.assertTrue(runner.statistics(np.ones(10, dtype=np.float32))['stable'])
        self.assertFalse(runner.statistics([1.,2.]*15)['stable'])
        for values in ([],[0.],[-1.],[float('nan')],[float('inf')],[[1.,1.]],[True],[1.,True],['0.5']):
            with self.subTest(values=values),self.assertRaises(ValueError):runner.statistics(values)

    def test_relative_requires_same_shape_and_finite(self):
        self.assertEqual(runner.relative(np.ones(3),np.ones(3)),0.)
        self.assertAlmostEqual(runner.relative(np.array([3+4j]), np.array([3+0j])), 4/3)
        for scale in (1e-270, 1e270):
            with self.subTest(scale=scale):
                self.assertAlmostEqual(runner.relative(np.array([3+4j])*scale,
                                                        np.array([3+0j])*scale), 4/3)
        for array in (np.array([]), np.zeros(2)):
            with self.subTest(array=array), self.assertRaises(ValueError):
                runner.relative(array, array)
        for left in (np.ones((1,3)),np.array([np.nan,1.,1.])):
            with self.assertRaises(ValueError):runner.relative(left,np.ones(3))
            with self.assertRaises(ValueError):runner.relative(np.ones(3),left)

    def test_field_hash_and_fortran_axes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);value=np.arange(6).reshape(2,3)+1j
            (root/'field.bin').write_bytes(value.astype('<c16').tobytes(order='F'))
            record={'arrays':{'field':{'shape':[2,3],'dtype':'<c16','sha256':runner.digest(root/'field.bin')}}}
            np.testing.assert_array_equal(runner.read_array(root,record,'field'),value)
            with (root/'field.bin').open('ab') as stream:stream.write(b'changed')
            with self.assertRaises(ValueError):runner.read_array(root,record,'field')
            # Re-hash so that malformed transport is caught independently.
            path = root/'field.bin'
            for data, shape, dtype in ((path.read_bytes(), [2,3], '<c16'),
                                       (bytes(96), [2,3], '>c16'),
                                       (bytes(96), [-1,3], '<c16'),
                                       (b'', [2,0], '<c16')):
                path.write_bytes(data)
                record['arrays']['field'].update(shape=shape, dtype=dtype, sha256=runner.digest(path))
                with self.subTest(shape=shape,dtype=dtype), self.assertRaises(ValueError):
                    runner.read_array(root,record,'field')

    def test_installed_bytes_must_match_wheel(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);package=root/'amalthea_native';package.mkdir()
            (package/'__init__.py').write_text('correct')
            wheel=root/'test.whl'
            with zipfile.ZipFile(wheel,'w') as archive:archive.writestr('amalthea_native/__init__.py','correct')
            record={'package':str(package/'__init__.py')}
            runner.installed_matches(record,wheel)
            (package/'__init__.py').write_text('changed')
            with self.assertRaises(ValueError):runner.installed_matches(record,wheel)
            with zipfile.ZipFile(wheel,'w') as archive:
                archive.writestr('other/__init__.py','unrelated')
            with self.assertRaises(ValueError):runner.installed_matches(record,wheel)


class WorkerChecks(unittest.TestCase):
    def test_modal_execution_requires_actual_projection_and_progress(self):
        meta = dict(requested_backend='auto', backend='python', stepper='rust-precon',
                    rhs='python', fft='numpy', point_evaluator='rust', modal_projection='rust',
                    quadrature='gk21-scipy', quadrature_error_norm='global-l2',
                    quadrature_rhs_calls=2, quadrature_evaluations=63,
                    max_quadrature_error_ratio=.02, accepted_steps=2, rejected_steps=0)
        def verify(**changes):
            runner.check_execution('modal-vector', 'auto', meta | changes)
        verify()
        for changes in (dict(backend='native'), dict(requested_backend='python'),
                        dict(accepted_steps=0), dict(rejected_steps=-1), dict(stepper='wrong'),
                        dict(quadrature='scipy'), dict(modal_projection='python'),
                        dict(point_evaluator='python'), dict(quadrature_rhs_calls=0),
                        dict(max_quadrature_error_ratio=1.1), dict(max_quadrature_error_ratio=np.nan)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                verify(**changes)

    def test_scalar_gradient_and_callback_distinguish_fallback(self):
        control = dict(backend='python', requested_backend='auto', stepper='rust-precon',
                       rhs='python', fft='numpy', accepted_steps=1, rejected_steps=0,
                       linear_operator='python')
        runner.check_execution('capillary-gradient','auto',control)
        with self.assertRaises(ValueError):
            runner.check_execution('capillary-carrier','auto',control)
        native = control | dict(backend='native', stepper='rust-resident', rhs='rust', fft='rustfft/realfft')
        runner.check_execution('capillary-carrier','auto',native)
        with self.assertRaises(ValueError):
            runner.check_execution('capillary-gradient','auto',native)
        callback = control | dict(requested_backend='python', custom_response_calls=3,
                                  response_evaluator='python', linear_operator='constant')
        runner.check_execution('gnlse-kerr','callback',callback)
        with self.assertRaises(ValueError):
            runner.check_execution('gnlse-kerr','callback',callback | dict(custom_response_calls=0))


class ReportGates(unittest.TestCase):
    @staticmethod
    def module():
        spec=importlib.util.spec_from_file_location('performance_report',HERE/'python_performance/report.py')
        module=importlib.util.module_from_spec(spec)
        with patch.object(sys, "path", sys.path.copy()), patch.dict(sys.modules, run=runner):
            spec.loader.exec_module(module)
        return module

    @staticmethod
    def fixture():
        def entry(name, seconds):
            sample = dict(operation='sample', requested_backend=name,
                          complete_seconds=seconds, setup_seconds=seconds/4, solve_seconds=seconds*.75,
                          copy_seconds=.001, hdf5_seconds=.01, peak_rss_bytes=1024,
                          trajectory_error=1e-12)
            counts = dict(accepted_steps=10, rejected_steps=1)
            if name in ('julia', 'rust'):
                native = name == 'rust'
                stepper = 'RustNativeStepper' if native else 'PreconStepper'
                sample.update(counts, native_eligible=native,
                              actual_stepper=f'Amalthea.RK45.{stepper}{{Vector{{ComplexF64}}}}')
            else:
                native = name == 'auto'
                sample['execution'] = dict(
                    counts, requested_backend=name, backend='native' if native else 'python',
                    stepper='rust-resident' if native else 'rust-precon', rhs='rust' if native else 'python',
                    fft='rustfft/realfft' if native else 'numpy')
            return dict(samples=[copy.deepcopy(sample) for _ in range(10)], cold={})
        errors = dict(field=1e-9,public_field=1e-8,initial=0.,linear=1e-11,t=0.,omega=0.,z=0.)
        lanes = {key: entry(key, seconds) for key, seconds in
                 [('julia', 2.), ('rust', 1.1), ('auto', 1.), ('python', 3.)]}
        checks = dict(feature_effect=2e-4,julia=errors.copy(),rust=errors.copy(),
                      auto=errors | dict(same_input_rhs=1e-14),
                      python=errors | dict(same_input_rhs=1e-14))
        return dict(status='passed',smoke=False,cases={'capillary-envelope':dict(status='passed',
                    backends=lanes,correctness=checks)})

    def test_diagnostic_snapshot_never_claims_accepted_speedup(self):
        module=self.module()
        for status,smoke in [('smoke_passed',True),('failed',False),('unstable',False)]:
            snapshot=self.fixture();snapshot.update(status=status,smoke=smoke)
            text=module.render(snapshot)
            self.assertIn('Diagnostic data only',text)
            self.assertNotIn('speedup versus',text)
            self.assertNotIn('## Measured Python auto workload costs',text)

    def test_stable_times_need_complete_numerical_evidence(self):
        module = self.module()
        for change in ('empty', 'missing', 'feature', 'axis', 'rhs', 'field',
                       'nan', 'trajectory', 'fallback', 'smoke flag', 'control', 'callback'):
            snapshot = self.fixture()
            cell = snapshot['cases']['capillary-envelope']
            errors = cell['correctness']
            if change == 'empty': snapshot['cases'].clear()
            elif change == 'missing': del errors['auto']
            elif change == 'feature': errors['feature_effect'] = 1e-5
            elif change == 'axis': errors['auto']['omega'] = 1e-13
            elif change == 'rhs': errors['auto']['same_input_rhs'] = 1e-13
            elif change == 'field': errors['julia']['public_field'] = 1e-6
            elif change == 'nan': errors['python']['field'] = np.nan
            elif change == 'trajectory': cell['backends']['rust']['samples'][2]['trajectory_error'] = 1e-6
            elif change == 'fallback': del cell['backends']['python']
            elif change == 'smoke flag': snapshot['smoke'] = 0
            elif change == 'control': del errors['feature_effect']
            elif change == 'callback': snapshot['cases'] = {'gnlse-kerr':cell}
            with self.subTest(change=change):
                text = module.render(snapshot)
                self.assertIn('Diagnostic data only',text)
                self.assertNotIn('speedup versus',text)

    def test_measured_total_and_case_must_match_the_workers(self):
        module = self.module()
        for change in ('mixed flag', 'wrong total', 'missing duration', 'zero', 'nan', 'unknown case'):
            snapshot = self.fixture()
            cases = snapshot['cases']
            samples = cases['capillary-envelope']['backends']['auto']['samples']
            if change == 'mixed flag':
                samples[1]['complete_seconds'] = True  # Would coerce to the correct total.
            elif change == 'wrong total':
                for sample in samples:
                    sample['complete_seconds'] = .01
            elif change == 'missing duration':
                del samples[0]['setup_seconds']
            elif change == 'zero':
                samples[0]['copy_seconds'] = 0.
            elif change == 'nan':
                samples[0]['hdf5_seconds'] = np.nan
            else:
                cases['unknown'] = cases.pop('capillary-envelope')
            with self.subTest(change=change):
                text = module.render(snapshot)
                self.assertIn('Diagnostic data only', text)
                self.assertNotIn('speedup versus', text)
                self.assertNotIn('## Measured Python auto workload costs', text)

    def test_unexpected_path_or_incomplete_pair_blocks_the_report(self):
        module = self.module()
        for change in ('failed', 'unexpected fallback', 'unpaired', 'wrong path', 'zero steps',
                       'missing count', 'wrong stepper', 'missing identity', 'invalid operation',
                       'false exclusion', 'unlisted exclusion', 'unscheduled exclusion'):
            snapshot = self.fixture()
            cell = snapshot['cases']['capillary-envelope']
            paths = cell['backends']
            sample = paths['auto']['samples'][1]
            if change == 'failed': paths['python']['status'] = 'failed'
            elif change == 'unexpected fallback': paths['rust']['status'] = 'unavailable: Julia native eligibility fallback'
            elif change == 'unpaired': paths['rust']['samples'].append(copy.deepcopy(paths['rust']['samples'][0]))
            elif change == 'wrong path': sample['execution']['backend'] = 'python'
            elif change == 'zero steps': sample['execution']['accepted_steps'] = 0
            elif change == 'missing count': del sample['execution']['rejected_steps']
            elif change == 'wrong stepper': paths['julia']['samples'][3]['actual_stepper'] = 'Other'
            elif change == 'missing identity': del sample['requested_backend']
            elif change == 'invalid operation': sample['operation'] = 'cold'
            elif change == 'false exclusion': snapshot['status'] = 'passed_with_exclusions'
            elif change == 'unlisted exclusion': paths['rust']['status'] = 'inadmissible: existing ADE versus FFT discretization'
            elif change == 'unscheduled exclusion': snapshot['excluded_comparisons'] = [{'case':'capillary-envelope'}]
            with self.subTest(change=change):
                text = module.render(snapshot)
                self.assertIn('Diagnostic data only', text)
                self.assertNotIn('speedup versus', text)

    def test_declared_gradient_fallback_is_not_a_measured_rust_result(self):
        module = self.module()
        snapshot = self.fixture()
        cell = snapshot['cases'].pop('capillary-envelope')
        snapshot['cases']['capillary-gradient'] = cell
        paths = cell['backends']
        del cell['correctness']['rust']
        paths['rust'] = dict(status='unavailable: Julia native eligibility fallback', samples=[],
                             check=dict(native_eligible=False, requested_backend='rust',
                                        actual_stepper='Amalthea.RK45.PreconStepper{Vector{ComplexF64}}',
                                        accepted_steps=10, rejected_steps=1))
        for name in ('auto', 'python'):
            for sample in paths[name]['samples']:
                sample['execution'].update(backend='python', rhs='python', fft='numpy',
                                           linear_operator='python', stepper='rust-precon')
        text = module.render(snapshot)
        self.assertIn('speedup versus julia', text)
        self.assertNotIn('speedup versus rust', text)
        paths['rust']['check']['native_eligible'] = True
        self.assertIn('Diagnostic data only', module.render(snapshot))

    def test_archived_ade_exclusion_needs_a_matching_older_measurement(self):
        module = self.module()
        snapshot = self.fixture()
        case = 'gnlse-raman'
        cell = snapshot['cases'].pop('capillary-envelope')
        snapshot['cases'][case] = cell
        status = 'inadmissible: existing ADE versus FFT discretization'
        snapshot.update(status='passed_with_exclusions',
                        harness_hashes={'test/python_performance/run.py': module.PHASE_B},
                        excluded_comparisons=[dict(case=case, backend='rust', status=status)])
        del cell['correctness']['rust']
        cell['backends']['rust'] = dict(status=status, errors=dict(field=9.87e-5), samples=[])
        result = module.render(snapshot)
        self.assertIn('speedup versus julia', result)
        self.assertNotIn('speedup versus rust', result)
        for change in (dict(harness_hashes={}), dict(excluded_comparisons=[]), dict(status='passed')):
            with self.subTest(change=change):
                self.assertIn('Diagnostic data only', module.render(snapshot | change))
        cell['backends']['rust']['errors']['field'] = 0.
        self.assertIn('Diagnostic data only', module.render(snapshot))

    def test_recompute_raw_stability_and_exclude_inadmissible(self):
        module=self.module();snapshot=self.fixture()
        self.assertIn('**2.000×**',module.render(snapshot))
        altered=copy.deepcopy(snapshot)
        for sample in altered['cases']['capillary-envelope']['backends']['julia']['samples'][::2]:
            sample['complete_seconds']=20.
            sample['solve_seconds']=20. - sample['setup_seconds']
        altered['cases']['capillary-envelope']['backends']['julia']['statistics']={'complete_seconds':{'stable':True}}
        self.assertNotIn('speedup versus julia',module.render(altered))
        excluded=copy.deepcopy(snapshot)
        excluded['cases']['capillary-envelope']['backends']['julia']['status']='inadmissible: ADE'
        self.assertNotIn('speedup versus julia',module.render(excluded))
        self.assertIn('inadmissible: ADE',module.render(excluded))


if __name__=='__main__':unittest.main()
