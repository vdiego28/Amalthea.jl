#!/usr/bin/env python3
"""Separate installed Python / current Julia / resident Rust performance snapshot."""
import argparse
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys
import time
import tomllib
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]
sys.path.insert(0, str(REPOSITORY/'python-native/tools'))
from _validation import cpu_environment, digest, save_json, verify_oracles
from wheel_validation import source_files


def source_hashes(repository, files):
    return {p.relative_to(repository).as_posix(): digest(p, normalize_lf=True) for p in sorted(files)}


def relative(a, b):
    if not a.size or a.shape != b.shape or not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        raise ValueError('field shape/finiteness mismatch')
    scale = np.max(np.abs(b))
    if not 0 < scale < np.inf:
        raise ValueError('zero or unrepresentable reference norm')
    with np.errstate(over='ignore',invalid='ignore'):
        result = np.linalg.norm(a/scale - b/scale) / np.linalg.norm(b/scale)
    if not np.isfinite(result):
        raise ValueError('unrepresentable relative error')
    return float(result)


def positive_duration(value):
    # Validate before array conversion. NumPy promotes a mix of floats and
    # booleans, which would turn a JSON true into one second.
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def check_durations(sample):
    for key in ('complete_seconds', 'setup_seconds', 'solve_seconds', 'copy_seconds', 'hdf5_seconds'):
        if not positive_duration(sample.get(key)):
            raise ValueError(f'invalid timing sample for {key}')
    if sample['complete_seconds'] != sample['setup_seconds'] + sample['solve_seconds']:
        raise ValueError('complete time is inconsistent with setup and solve')


def statistics(values):
    raw = np.asarray(values, dtype=object)
    if raw.ndim != 1 or not raw.size or not all(map(positive_duration, raw)):
        raise ValueError('invalid timing sample')
    x = raw.astype(float)
    median = float(np.median(x))
    rng = np.random.default_rng(731)
    boot = np.median(rng.choice(x, size=(4000, len(x))), axis=1)
    low, high = np.quantile(boot, [.025, .975])
    result = dict(median=median, relative_mad=float(np.median(abs(x-median))/median),
                  ci95=[float(low),float(high)], relative_halfwidth=float((high-low)/(2*median)))
    result['stable'] = len(x)>=10 and result['relative_mad']<=.03 and result['relative_halfwidth']<=.05
    return result


def read_array(root, record, name):
    info = record['arrays'][name]; path = root/(name+'.bin')
    if digest(path) != info['sha256']: raise ValueError('changed field artifact')
    shape, dtype = info['shape'], info['dtype']
    if (not isinstance(shape, list) or not shape or any(type(n) is not int or n <= 0 for n in shape)
            or dtype not in ('<c16','<f8') or path.stat().st_size != math.prod(shape)*np.dtype(dtype).itemsize):
        raise ValueError('incorrect shape, dtype or field byte length')
    return np.fromfile(path,dtype=dtype).reshape(shape,order='F')


def below(value, limit):
    return type(value) in (int,float) and 0 <= value < limit


def check_execution(case, name, meta, *, legacy_modal=False):
    def positive(key):
        return type(meta.get(key)) is int and meta[key] > 0

    if (not positive('accepted_steps') or type(meta.get('rejected_steps')) is not int
            or meta['rejected_steps'] < 0):
        raise ValueError(f'{case}/{name} has no valid accepted trajectory')
    if name in ('julia','rust'):
        native = name == 'rust' and case != 'capillary-gradient'
        stepper = 'RustNativeStepper' if native else 'PreconStepper'
        if (meta.get('requested_backend') != name or meta.get('native_eligible') is not native
                or not str(meta.get('actual_stepper')).startswith('Amalthea.RK45.' + stepper + '{')):
            raise ValueError(f'{case}/{name} incorrect Julia dispatch')
        return
    modal = case.startswith('modal-')
    gradient = case == 'capillary-gradient'
    resident = name == 'auto' and not (modal or gradient)
    expected = dict(requested_backend='python' if name == 'callback' else name,
                    backend='native' if resident else 'python',
                    stepper='rust-resident' if resident else 'rust-precon',
                    rhs='rust' if resident else 'python',
                    fft='rustfft/realfft' if resident else 'numpy')
    if modal:
        kernel = 'rust' if name == 'auto' else 'python'
        expected.update(point_evaluator=kernel, quadrature_error_norm='global-l2')
        if legacy_modal:
            expected['quadrature'] = 'scipy'
        else:
            expected.update(modal_projection=kernel,
                            quadrature='gk21-scipy' if name == 'auto' else 'scipy')
        ratio = meta.get('max_quadrature_error_ratio')
        if (not positive('quadrature_rhs_calls') or not positive('quadrature_evaluations')
                or type(ratio) not in (int,float) or not 0 <= ratio <= 1):
            raise ValueError(f'{case}/{name} missing or unconverged projection')
    if gradient:
        expected['linear_operator'] = 'python'
    if name == 'callback':
        expected['response_evaluator'] = 'python'
        if not positive('custom_response_calls'):
            raise ValueError('inactive custom response')
    for key, value in expected.items():
        if meta.get(key) != value:
            raise ValueError(f'{case}/{name} expected {key}={value}, got {meta.get(key)}')


def numerical_pass(case, name, errors):
    limits = dict(field=1e-6, public_field=1e-6, linear=1e-6,
                  initial=1e-13, t=1e-13, omega=1e-13, z=1e-13)
    if name in ('auto','python','callback'):
        limits['same_input_rhs'] = 1e-6 if case.startswith('modal-') else 1e-13
    return all(below(errors.get(key), limit) for key, limit in limits.items())


def installed_matches(record, wheel):
    package = Path(record['package']).resolve().parent
    with zipfile.ZipFile(wheel) as archive:
        if 'amalthea_native/__init__.py' not in archive.namelist():
            raise ValueError('missing amalthea_native package in wheel')
        for name in archive.namelist():
            if name.startswith('amalthea_native/') and not name.endswith('/'):
                path = package.parent/name
                if not path.is_file() or path.read_bytes()!=archive.read(name):
                    raise ValueError(f'installed package differs from wheel: {name}')


class Worker:
    def __init__(self, backend, case, output, args, environment):
        self.backend = backend; self.root = output/case/backend
        self.root.mkdir(parents=True)
        self.log = (self.root/'worker.log').open('w')
        env = dict(environment)
        if backend in ('julia','rust'):
            env['AMALTHEA_USE_RUST_NATIVE'] = '1' if backend=='rust' else '0'
            argv = [args.julia,'--startup-file=no',f'--project={REPOSITORY}',
                    str(HERE/'julia_worker.jl'),str(HERE/'cases.toml'),case,backend]
        else:
            argv = [str(args.python),'-I','-X','utf8',str(HERE/'python_worker.py'),str(HERE/'cases.toml'),case,backend]
        start=time.perf_counter()
        self.process=subprocess.Popen(argv,cwd=self.root,env=env,text=True,encoding='utf-8',
                                      stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=self.log)
        try:
            self.await_line('READY')
        except BaseException:
            self.close(); raise
        self.startup_seconds=time.perf_counter()-start

    def await_line(self, expected):
        for line in self.process.stdout:
            self.log.write(line); self.log.flush()
            if line.strip()==expected:return
        raise RuntimeError(f'{self.backend} worker ended ({self.process.wait()}); see {self.root}/worker.log')

    def request(self, operation, name=None):
        root=self.root/(name or operation)
        self.process.stdin.write(operation+'\t'+str(root)+'\n'); self.process.stdin.flush()
        self.await_line('DONE')
        if (root/'result.json').exists(): record=json.loads((root/'result.json').read_text())
        else: record=tomllib.loads((root/'result.toml').read_text())
        if record.get('operation') != operation or record.get('requested_backend') != self.backend:
            raise ValueError(f'unexpected {self.backend} response to {operation}')
        if operation == 'sample':
            check_durations(record)
        if operation != 'rhs' and not (operation == 'cold' and self.backend in ('julia','rust')):
            check_execution(self.root.parent.name, self.backend, record.get('execution',record))
        return record, root

    def close(self):
        if self.process.poll() is None:
            try:
                self.process.stdin.write('stop\n'); self.process.stdin.flush(); self.process.wait(timeout=10)
            except (BrokenPipeError,subprocess.TimeoutExpired):
                self.process.terminate(); self.process.wait(timeout=10)
        self.process.stdout.close()
        self.process.stdin.close()
        self.log.close()


def busy_validation():
    active=[]
    for path in Path('/proc').glob('[0-9]*/cmdline'):
        try: command=path.read_bytes().replace(b'\0',b' ').decode(errors='replace')
        except (OSError,ProcessLookupError):continue
        if ('-m pytest' in command or 'export_oracles.py --output' in command) and int(path.parent.name)!=os.getpid():
            active.append({'pid':int(path.parent.name),'command':command[:300]})
    return active


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--python',type=Path,required=True)
    parser.add_argument('--julia',default='julia')
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--oracles',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--cases',nargs='+')
    parser.add_argument('--smoke',action='store_true',help='correctness/development only; timings are not accepted')
    args=parser.parse_args(); args.output=args.output.resolve(); args.python=args.python.absolute()
    args.output.mkdir(parents=True,exist_ok=False)
    if args.output.is_relative_to(REPOSITORY): raise ValueError('snapshot outputs must be outside checkout')
    revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPOSITORY,text=True).strip()
    verify_oracles(args.oracles.resolve(),REPOSITORY,revision)
    build=json.loads(args.manifest.read_text())
    if build['status']!='built' or build['revision']!=revision or build['sources']!=source_files(REPOSITORY):
        raise ValueError('completed matching build manifest required')
    wheel=Path(build['wheels']['source']['path'])
    if digest(wheel)!=build['wheels']['source']['sha256']:raise ValueError('wheel changed')
    busy=busy_validation()
    if busy and not args.smoke:raise RuntimeError('heavy validation is active; use smoke or wait for completion')
    affinity=sorted(os.sched_getaffinity(0));cpu=affinity[-1];os.sched_setaffinity(0,{cpu})
    environment=cpu_environment()
    for key in list(environment):
        if key.startswith('AMALTHEA_USE_RUST_'): environment[key]='0'
    environment.update(AMALTHEA_NATIVE_GPU='off',AMALTHEA_NATIVE_FFTW_WISDOM='0',
        JULIA_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',RAYON_NUM_THREADS='1')
    sources=source_hashes(REPOSITORY,[*HERE.glob('*.py'),*HERE.glob('*.jl'),HERE/'cases.toml'])
    record=dict(status='running',revision=revision,source_hashes=build['sources'],harness_hashes=sources,
        build_manifest_sha256=digest(args.manifest),wheel_sha256=digest(wheel),
        oracle_manifest_sha256=digest(args.oracles/'manifest.json'),
        julia_manifest_sha256=digest(REPOSITORY/'Manifest.toml'),
        library_sha256=digest(REPOSITORY/'amalthea/target/release/libamalthea.so'),
        smoke=args.smoke,busy_validation=busy,affinity_before=affinity,affinity=[cpu],
        cpu=Path('/proc/cpuinfo').read_text().split('\n\n')[0],kernel=os.uname().release,
        rustc=subprocess.check_output(['rustc','-Vv'],text=True),
        julia_command=args.julia,python_command=str(args.python),
        endian=sys.byteorder,
        threads={k:environment[k] for k in ('JULIA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','RAYON_NUM_THREADS')},cases={})
    turbo=Path('/sys/devices/system/cpu/cpufreq/boost')
    record['turbo_boost']=turbo.read_text().strip() if turbo.exists() else None
    for leaf in ('cpufreq/scaling_governor','cpufreq/scaling_cur_freq','topology/thread_siblings_list','microcode/version'):
        path=Path(f'/sys/devices/system/cpu/cpu{cpu}')/leaf
        record[leaf]=path.read_text().strip() if path.exists() else None
    def save():save_json(args.output/'snapshot.json',record)
    save();config=tomllib.loads((HERE/'cases.toml').read_text())
    selected=args.cases or list(config['cases'])
    try:
        if not selected or len(selected) != len(set(selected)):
            raise ValueError('expected distinct, nonempty case names')
        for case in selected:
            if case not in config['cases']:raise ValueError('unknown case '+case)
            workers={};cell={'inputs':config['common']|config['cases'][case],'backends':{},'correctness':{}}
            record['cases'][case]=cell;save()
            names=['julia','rust','auto','python']+(['callback'] if case=='gnlse-kerr' else [])
            try:
                checks={};cold={}
                for name in names:
                    print(f'{case}: {name} cold and correctness',flush=True)
                    worker=Worker(name,case,args.output,args,environment);workers[name]=worker
                    cold[name]=worker.request('cold');check,root=worker.request('check')
                    if name in ('auto','python','callback'):installed_matches(check,wheel)
                    checks[name]=(check,root)
                    entry={'startup_seconds':worker.startup_seconds,'cold':cold[name][0], 'check':check,'samples':[]}
                    cell['backends'][name]=entry
                    if name=='rust' and check['native_eligible'] != config['cases'][case].get('julia_native',True):
                        raise AssertionError(f'unexpected Julia native eligibility: {case} {check["actual_stepper"]}')
                    if name=='rust' and not check['native_eligible']:
                        entry['status']='unavailable: Julia native eligibility fallback';worker.close();del workers[name]
                reference,refroot=checks['julia'];field=read_array(refroot,reference,'field')
                control,controlroot=workers['julia'].request('control')
                effect=relative(field,read_array(controlroot,control,'field'))
                if effect<=1e-5:raise AssertionError(f'vacuous {case} {effect}')
                cell['correctness']['feature_effect']=effect
                for name,worker in list(workers.items()):
                    check,root=checks[name]
                    errors={key:relative(read_array(root,check,key),read_array(refroot,reference,key))
                            for key in ('field','initial','linear','t','omega','z')}
                    cold_record,coldroot=cold[name];cold_ref,coldrefroot=cold['julia']
                    errors['public_field']=relative(read_array(coldroot,cold_record,'field'),read_array(coldrefroot,cold_ref,'field'))
                    if name in ('auto','python','callback'):
                        rhs,rhsroot=worker.request('rhs')
                        errors['same_input_rhs']=relative(read_array(rhsroot,rhs,'rhs'),read_array(refroot,reference,'rhs'))
                    if not numerical_pass(case,name,errors):
                        raise AssertionError((case,name,errors))
                    cell['correctness'][name]=errors
                if 'callback' in workers:
                    custom,croot=checks['callback']; builtin,broot=checks['python']
                    error=relative(read_array(croot,custom,'field'),read_array(broot,builtin,'field'))
                    if error>=1e-13 or custom['execution'].get('custom_response_calls',0)<=0:
                        raise AssertionError(('custom callback equivalence',error))
                    cell['correctness']['callback_vs_python']=error
                save()
                order=random.Random(731)
                for index in range(1 if args.smoke else 32):
                    names=list(workers);order.shuffle(names)
                    for name in names:
                        sample,root=workers[name].request('sample',f'sample-{index:02}')
                        error=relative(read_array(root,sample,'field'),field)
                        if error>=1e-6:raise AssertionError((case,name,'sample trajectory',error))
                        sample['trajectory_error']=error
                        if index>=2 or args.smoke:cell['backends'][name]['samples'].append(sample)
                    for name in names:
                        samples=cell['backends'][name]['samples']
                        if samples:
                            cell['backends'][name]['statistics']={metric:statistics([s[metric] for s in samples])
                                for metric in ('complete_seconds','setup_seconds','solve_seconds','copy_seconds','hdf5_seconds')}
                    save()
                    if not args.smoke and index>=11 and all(cell['backends'][n]['statistics']['complete_seconds']['stable'] for n in names):break
                cell['status']='smoke_passed' if args.smoke else ('passed' if all(
                    cell['backends'][n]['statistics']['complete_seconds']['stable'] for n in workers) else 'unstable')
                save()
            finally:
                for worker in workers.values():worker.close()
        if build['sources']!=source_files(REPOSITORY) or sources!=source_hashes(REPOSITORY,[*HERE.glob('*.py'),*HERE.glob('*.jl'),HERE/'cases.toml']):
            raise ValueError('source changed during snapshot')
        record['excluded_comparisons']=[{'case':name,'backend':backend,'status':entry['status']}
            for name,cell in record['cases'].items() for backend,entry in cell['backends'].items()
            if entry.get('status','').startswith('inadmissible')]
        if record['library_sha256']!=digest(REPOSITORY/'amalthea/target/release/libamalthea.so'):
            raise ValueError('shared library changed during snapshot')
        record['status']='smoke_passed' if args.smoke else ('passed' if all(c['status']=='passed' for c in record['cases'].values()) else 'unstable')
        if record['excluded_comparisons']:record['status']+='_with_exclusions'
    except BaseException as error:
        record.update(status='failed',error=repr(error));raise
    finally:save()


if __name__=='__main__':main()
