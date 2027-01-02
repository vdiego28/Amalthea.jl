#!/usr/bin/env python3
"""Render accepted timings or explicitly labeled diagnostic snapshot data."""
import argparse
import json
from pathlib import Path
import sys
import tomllib

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run import below, check_durations, check_execution, numerical_pass, statistics

with Path(__file__).with_name('cases.toml').open('rb') as config:
    WORKLOADS = frozenset(tomllib.load(config)['cases'])

# The Phase B data predates the sampled response and native projection.
PHASE_B = 'f1d60ebe58f06ef99ace53b704fffee4559daafafcf09ae7aa266cbe4cc596c5'
ADE_EXCLUSION = 'inadmissible: existing ADE versus FFT discretization'
GRADIENT_FALLBACK = 'unavailable: Julia native eligibility fallback'


def series(entry, metric):
    return [sample[metric] for sample in entry.get('samples',[])]


def admitted(case, backend, entry, legacy):
    samples = entry.get('samples', [])
    if entry.get('status') or not samples:
        return False
    for sample in samples:
        if (sample.get('operation') != 'sample' or sample.get('requested_backend') != backend
                or not below(sample.get('trajectory_error'), 1e-6)):
            return False
        try:
            check_durations(sample)
            check_execution(case, backend, sample.get('execution', sample), legacy_modal=legacy)
        except ValueError:
            return False
    return statistics(series(entry, 'complete_seconds'))['stable']


def verified_case(name, case, legacy):
    if name not in WORKLOADS:
        return False
    paths = case.get('backends', {})
    required = {'julia', 'rust', 'python', 'auto'}
    checks = case.get('correctness', {})
    if name == 'gnlse-kerr':
        required.add('callback')
        if not below(checks.get('callback_vs_python'), 1e-13):
            return False
    effect = checks.get('feature_effect')
    if (case.get('status') != 'passed' or set(paths) != required
            or type(effect) not in (int, float) or not 1e-5 < effect < float('inf')):
        return False
    active = required.copy()
    rust = paths['rust']
    if name == 'capillary-gradient':
        if rust.get('status') != GRADIENT_FALLBACK or rust.get('samples') != []:
            return False
        try:
            check_execution(name, 'rust', rust.get('check', {}))
        except ValueError:
            return False
        active.remove('rust')
    elif legacy and name in ('gnlse-raman', 'gnlse-raman-refinement') and rust.get('status'):
        field_error = rust.get('errors', {}).get('field')
        if (rust['status'] != ADE_EXCLUSION or rust.get('samples') != []
                or type(field_error) not in (int, float) or not 1e-6 <= field_error < float('inf')):
            return False
        active.remove('rust')
    counts = {len(paths[key].get('samples', [])) for key in active}
    return (len(counts) == 1
            and all(numerical_pass(name, key, checks.get(key, {}))
                    and admitted(name, key, paths[key], legacy) for key in active))


def verified_snapshot(snapshot):
    cases = snapshot.get('cases', {})
    legacy = snapshot.get('harness_hashes', {}).get('test/python_performance/run.py') == PHASE_B
    exclusions = [dict(case=name, backend='rust', status=ADE_EXCLUSION)
                  for name, case in cases.items()
                  if case.get('backends', {}).get('rust', {}).get('status') == ADE_EXCLUSION]
    status = 'passed_with_exclusions' if exclusions else 'passed'
    return (snapshot.get('smoke') is False and bool(cases) and snapshot.get('status') == status
            and snapshot.get('excluded_comparisons', []) == exclusions
            and all(verified_case(name, case, legacy) for name, case in cases.items()))


def counts(entry):
    pairs=set()
    for sample in entry.get('samples',[]):
        count=sample.get('execution',sample)
        if any(type(count.get(k)) is not int for k in ('accepted_steps', 'rejected_steps')):
            return 'incomplete'
        pairs.add((count['accepted_steps'],count['rejected_steps']))
    return ', '.join(f'{a}/{r}' for a,r in sorted(pairs)) or '—'


def milliseconds(entry, metric):
    try:
        values = series(entry, metric)
        return f"{statistics(values)['median']*1000:.4f}" if values else '—'
    except (KeyError, ValueError):
        return 'invalid'


def render(snapshot):
    accepted = verified_snapshot(snapshot)
    lines=['# Standalone Python post-repair snapshot','',f"Status: **{snapshot['status']}**.",'']
    lines += ['Controlled timings passed the recorded acceptance gates.' if accepted else
              '**Diagnostic data only. No accepted speedups or bottleneck ranking.**','']
    lines += [f"Revision: `{snapshot.get('revision','unknown')}`. Source wheel SHA-256: `{snapshot.get('wheel_sha256','unknown')}`.",
              f"CPU affinity: `{snapshot.get('affinity',[])}`; kernel `{snapshot.get('kernel','unknown')}`.",
              'The complete-workload metric includes fresh frontend setup and solve, including plans, accepted filtering and dense saved fields.',
              'Import/startup/first-public metrics are single-process observations. Peak RSS is the process lifetime high-water mark, including correctness checks.',
              'HDF5 writing is separate: Python writes complete result/grid/JSON metadata; the Julia worker writes numeric field and positions. Those payloads are not equal work.','']
    ranking=[]
    for name,case in snapshot.get('cases',{}).items():
        lines += [f'## {name}','',f"Nonlinear/profile control: `{case.get('correctness',{}).get('feature_effect','unavailable')}`.",'',
                  '| Path | Complete ms | Setup ms | Solve ms | Copy ms | HDF5 ms | Peak MiB | Accepted/rejected |',
                  '|---|---:|---:|---:|---:|---:|---:|---|']
        for backend,entry in case['backends'].items():
            if entry.get('status'):
                lines += [f"| {backend}: {entry['status']} | — | — | — | — | — | — | — |"]
                continue
            samples=entry.get('samples',[])
            rss=max((s['peak_rss_bytes'] for s in samples),default=0)/2**20
            metrics=[milliseconds(entry,k) for k in ('complete_seconds','setup_seconds','solve_seconds','copy_seconds','hdf5_seconds')]
            lines += [f"| {backend} | {' | '.join(metrics)} | {rss:.1f} | {counts(entry)} |"]
        lines += ['','| Path | Startup s | Import s | First public simulation s |','|---|---:|---:|---:|']
        for backend,entry in case['backends'].items():
            cold=entry.get('cold',{})
            values=[entry.get('startup_seconds'),cold.get('import_seconds'),cold.get('first_public_seconds')]
            formatted=['—' if value is None else f'{value:.4f}' for value in values]
            lines += [f"| {backend} | {' | '.join(formatted)} |"]
        lines += ['']
        auto=case['backends'].get('auto')
        if accepted:
            total=statistics(series(auto,'complete_seconds'))['median']
            setup=statistics(series(auto,'setup_seconds'))['median']
            ranking.append((total,name,setup/total))
            for baseline in ('julia','rust','python'):
                entry=case['backends'].get(baseline)
                if entry and not entry.get("status"):
                    left,right=series(entry,'complete_seconds'),series(auto,'complete_seconds')
                    if len(left)!=len(right):raise ValueError('unpaired timing samples')
                    ratio=statistics([a/b for a,b in zip(left,right)])
                    low,high=ratio['ci95']
                    if ratio['stable']:
                        lines += [f"Python auto speedup versus {baseline}: **{ratio['median']:.3f}×**, paired bootstrap 95% CI [{low:.3f}, {high:.3f}]."]
                    else:lines += [f'Paired ratio versus {baseline} is unstable; no accepted speedup.']
        lines += ['', '<details><summary>Exact inputs and numerical checks</summary>','', '```json',
                  json.dumps({'inputs':case.get('inputs',{}),'correctness':case.get('correctness',{})},indent=2), '```','', '</details>','']
    if accepted and ranking:
        lines += ['## Measured Python auto workload costs','',
                  'Descending complete-workload time identifies where further profiling is useful. These are different physical workloads; their ratios do not establish an optimization.','']
        for total,name,fraction in sorted(ranking,reverse=True):
            lines += [f'- {name}: {total*1000:.4f} ms; frontend setup accounts for approximately {fraction:.1%} of that cost.']
    lines += ['', 'Frozen CPU audit artifacts were not changed. Raw per-sample records, fields, hashes and worker logs remain next to the source snapshot.','']
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    content=render(json.loads(args.snapshot.read_text()))
    with args.output.open('x') as stream:stream.write(content)


if __name__=='__main__':main()
