#!/usr/bin/env python3
"""Prepare immutable release inputs for the maintained glibc 2.28 gate."""
import argparse
import copy
import email
import hashlib
from importlib.util import find_spec
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'test'), str(ROOT/'python-native/tools')]
import release
import collect
from _validation import digest, save_json, verify_oracles
from wheel_validation import extract_source, source_files
# Some minimal build interpreters have only pip's bundled copy. A
# separately installed packaging takes precedence, including on hosts
# that can inspect the artifacts without installing pip.
if find_spec('packaging') is not None:
    from packaging.markers import default_environment
    from packaging.requirements import Requirement
    from packaging.specifiers import SpecifierSet
    from packaging.tags import compatible_tags, cpython_tags
    from packaging.utils import canonicalize_name, parse_wheel_filename
    from packaging.version import Version
else:
    from pip._vendor.packaging.markers import default_environment
    from pip._vendor.packaging.requirements import Requirement
    from pip._vendor.packaging.specifiers import SpecifierSet
    from pip._vendor.packaging.tags import compatible_tags, cpython_tags
    from pip._vendor.packaging.utils import canonicalize_name, parse_wheel_filename
    from pip._vendor.packaging.version import Version

REVISION = '41227f43c920af50bfa4324766d4f9636340a7b9'
RUN_ID = 37235178219
ORACLE_HASH = 'b295a601e88484543b32efd1da3477a5c381b657f2ea12418ac70c722a36d2b3'
PBS_RELEASE = '20260929'
INTERPRETERS = {
    '3.11': ('3.11.16', 'fbbfd0f2253996486455f44a28c09ac7e2df534b8a4835408d17c99d185b80ec', 48930953),
    '3.12': ('3.12.14', '06c90b93f419b63371c18f20fed0558a1a901f6518c3c24f755077e048447e7f', 66919180),
    '3.13': ('3.13.15', 'd6b4e09474dfc219befabeae16264466f09615a991dcd080ae698833bdb3ed44', 75170574),
    '3.14': ('3.14.7', '0056208b5fdfcec939bc5b3908f5e7c89d11c6e2f1fdf02c9cc6aa98d10c5d05', 74997980),
}
# Exact patch recipes authenticated against immutable upstream asset digests.
# Preserve the original recipes/defaults for historical reproduction.
INTERPRETER_RECIPES = {version: (PBS_RELEASE, hashed, size)
                      for version, hashed, size in INTERPRETERS.values()}
INTERPRETER_RECIPES.update({
    '3.11.17': ('20261009', '035b0ccfe7f3d38ab3ddab505290d200c6a265b95fbd5fac76c358751d6bb6a8', 48949967),
    '3.12.15': ('20261009', '5864001bf969db329fadc2b654c4878c6027d170c6bd77e28f88666260bcaf63', 66913335),
    '3.13.16': ('20261009', '1cca1041f693f110a2e0d16417090b8996258c7a121e90eeab66c2f40ea407f2', 75275675),
    '3.14.8': ('20261009', '83f9cb480b702548c592443f86209cf0fc03448d90692df257f095c01791dccc', 74948766),
    '3.11.18': ('20261110', 'ac0b758b6ae4ba1cb87f7091eb6bb17c9a383a9bcdb5c18493cdd4f34e35ae8c', 49244720),
    '3.12.16': ('20261110', 'c2f87d4b4e8db3abddb0f116c6ccfc503d0cbdbb9ee8faacddad1b679ec12e99', 68163679),
    '3.13.18': ('20261110', '50c774f6674740739f791c05a9177ed03e2fe02abebda9bca3512eb7309b37cc', 77155083),
    '3.14.10': ('20261110', '3fe0d7c0538eb5d190c34582992d26230532551355cbd789fabc6591621cfc07', 76373285),
})
PLATFORMS = [f'manylinux_2_{minor}_x86_64' for minor in range(28, 4, -1)]
PLATFORMS += ['manylinux2014_x86_64', 'manylinux2010_x86_64', 'manylinux1_x86_64']
CHUNK_BYTES = 24 * 1024 * 1024
require = release.require


def read(path):
    return json.loads(path.read_text())


def interpreter_recipe(python, build_manifest=None):
    require(python in INTERPRETERS, 'unsupported CPython minor')
    version = (INTERPRETERS[python][0] if build_manifest is None
               else read(build_manifest)['host']['python'])
    require(isinstance(version, str) and re.fullmatch(re.escape(python) + r'\.[0-9]+', version),
            'build Python patch differs from requested minor')
    require(version in INTERPRETER_RECIPES, 'unauthenticated CPython patch: ' + version)
    return (version, *INTERPRETER_RECIPES[version])


def release_identity(revision=None, run_id=None, oracle_hash=None):
    revision = REVISION if revision is None else revision
    run_id = RUN_ID if run_id is None else run_id
    oracle_hash = ORACLE_HASH if oracle_hash is None else oracle_hash
    require(isinstance(revision, str) and re.fullmatch(r'[0-9a-f]{40}', revision),
            'candidate revision must be a full commit SHA')
    require(type(run_id) is int and run_id > 0, 'source run ID must be positive')
    require(isinstance(oracle_hash, str) and re.fullmatch(r'[0-9a-f]{64}', oracle_hash),
            'oracle manifest must have a SHA-256 digest')
    return {'revision': revision, 'run_id': run_id, 'oracle_hash': oracle_hash}


def candidate(repository, selection=None):
    selection = release_identity() if selection is None else selection
    def git(*args):
        return subprocess.check_output(['git', *args], cwd=repository, text=True).strip()
    require(git('rev-parse', 'HEAD') == selection['revision'], 'candidate HEAD differs from release')
    metadata = release.metadata(repository)
    require(git('rev-parse', 'refs/tags/'+metadata['tag']+'^{commit}') == selection['revision'], 'candidate tag differs from release')
    require(not git('status', '--porcelain', '--untracked-files=no'), 'candidate tracked files changed')
    return metadata


def api(path):
    headers = {'Accept': 'application/vnd.github+json', 'X-GitHub-Api-Version': '2022-11-28'}
    if os.environ.get('GH_TOKEN'):
        headers['Authorization'] = 'Bearer '+os.environ['GH_TOKEN']
    request = urllib.request.Request('https://api.github.com/'+path, headers=headers)
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.load(response)


def verify_ci(repository, output, selection=None):
    selection = release_identity() if selection is None else selection
    candidate(repository, selection)
    prefix = 'repos/vdiego28/Amalthea.jl/actions/runs/'+str(selection['run_id'])
    raw = api(prefix)
    require(raw['id'] == selection['run_id'] and raw['path'] == '.github/workflows/run_tests.yml', 'wrong source workflow')
    jobs = []
    page = 1
    while True:
        data = api(prefix+f'/jobs?per_page=100&page={page}')
        jobs.extend(data['jobs'])
        if len(jobs) >= data['total_count']:
            break
        page += 1
    run = {'databaseId': raw['id'], 'headSha': raw['head_sha'], 'event': raw['event'],
           'status': raw['status'], 'conclusion': raw['conclusion'], 'url': raw['html_url'], 'jobs': jobs}
    release.check_run(run, selection['revision'], release.required_jobs())
    artifacts = api(prefix+'/artifacts?per_page=100')
    require(artifacts['total_count'] <= 100, 'artifact inventory requires pagination')
    for name in ['python-native-oracles'] + [f'python-native-linux-x86_64-{p}' for p in INTERPRETERS]:
        matching = [a for a in artifacts['artifacts'] if a['name'] == name]
        require(len(matching) == 1 and not matching[0]['expired'], 'missing/expired/ambiguous artifact: '+name)
        require(matching[0]['workflow_run']['head_sha'] == selection['revision'], 'artifact source revision mismatch')
    save_json(output/'source-run.json', run)
    save_json(output/'source-artifacts.json', artifacts)


def oracle_proof(repository, oracles, selection=None):
    selection = release_identity() if selection is None else selection
    require(digest(oracles/'manifest.json') == selection['oracle_hash'], 'original reference manifest hash mismatch')
    verify_oracles(oracles, repository, selection['revision'])


def split_archive(archive, output, chunk_bytes=CHUNK_BYTES):
    require(chunk_bytes > 0 and chunk_bytes <= CHUNK_BYTES, 'invalid transport chunk size')
    count = (archive.stat().st_size + chunk_bytes - 1)//chunk_bytes
    require(0 < count <= 8, 'oracle archive exceeds the eight-chunk transport limit')
    records = []
    with archive.open('rb') as stream:
        for index in range(count):
            target = output/f'oracles.part{index:02d}'
            with target.open('xb') as destination:
                destination.write(stream.read(chunk_bytes))
            records.append({'filename': target.name, 'sha256': digest(target), 'bytes': target.stat().st_size})
    return {'archive': archive.name, 'sha256': digest(archive), 'bytes': archive.stat().st_size,
            'chunk_bytes': chunk_bytes, 'chunks': records}


def transport(repository, oracles, output, selection=None):
    selection = release_identity() if selection is None else selection
    candidate(repository, selection)
    oracle_proof(repository, oracles, selection)
    output.mkdir(parents=True, exist_ok=False)
    # Only regular files are carried; reject links instead of following them.
    files = sorted(oracles.rglob('*'))
    require(all(not p.is_symlink() and (p.is_file() or p.is_dir()) for p in files), 'unsafe reference entry')
    archive = output/'python-native-oracles.tar.gz'
    with tarfile.open(archive, 'w:gz') as bundle:
        for path in files:
            bundle.add(path, arcname=path.relative_to(oracles).as_posix(), recursive=False)
    record = split_archive(archive, output)
    record.update(status='verified', revision=selection['revision'], run_id=selection['run_id'],
                  oracle_manifest_sha256=selection['oracle_hash'],
                  files={p.relative_to(oracles).as_posix(): digest(p) for p in files if p.is_file()})
    save_json(output/'index.json', record)
    archive.unlink()  # Only bounded chunks are uploaded.
    if os.environ.get('GITHUB_OUTPUT'):
        with open(os.environ['GITHUB_OUTPUT'], 'a') as stream:
            stream.write(f'count={len(record["chunks"])}\n')


def verify_extracted_inventory(source, repository):
    for name, hashed in source_files(repository).items():
        if name == 'python-native/pyproject.toml':
            expected = tomllib.loads((repository/name).read_text())
            expected['tool']['maturin']['manifest-path'] = 'python-native/Cargo.toml'
            require(tomllib.loads((source/'pyproject.toml').read_text()) == expected,
                    'source archive build metadata differs from candidate')
            continue
        if name in ('amalthea/Cargo.toml', 'python-native/Cargo.toml'):
            expected = tomllib.loads((repository/name).read_text())
            expected['package']['readme'] = 'README.md'
            require(tomllib.loads((source/name).read_text()) == expected,
                    'source archive Cargo metadata differs: '+name)
            continue
        relative = name.removeprefix('python-native/') if name.startswith('python-native/python/') else name
        require(digest(source/relative) == hashed, 'source archive inventory differs: '+name)
    for name in ('README.md', 'LICENSE', '.cargo/config.toml'):
        require(digest(source/name) == digest(repository/'python-native'/name),
                'source archive root metadata differs: '+name)


def relocate(repository, artifacts, oracles, python, output, selection=None):
    selection = release_identity() if selection is None else selection
    metadata = candidate(repository, selection)
    oracle_proof(repository, oracles, selection)
    # Authenticate source bytes, wheels, offline evidence and complete original tests.
    accepted = collect.inspect_cell(artifacts, 'linux-x86_64', python, selection['revision'],
                                   collect.source_options(repository), selection['oracle_hash'])
    original = read(artifacts/'build.json')
    version, _, _, _ = interpreter_recipe(python, artifacts/'build.json')
    output.mkdir(parents=True, exist_ok=False)
    shutil.copy2(artifacts/'build.json', output/'build-original.json')
    shutil.copytree(artifacts/'wheels', output/'wheels')
    shutil.copytree(artifacts/'sdist', output/'sdist')
    sdist = output/'sdist'/collect.basename(original['sdist'])
    release.sdist_metadata(sdist, metadata['python_version'])
    source = extract_source(sdist, output/'source', repository)
    verify_extracted_inventory(source, repository)
    build = copy.deepcopy(original)
    changes = []
    def change(record, key, new, field):
        changes.append({'field': field, 'old': record[key], 'new': str(new)})
        record[key] = str(new)
    change(build, 'repository', repository, 'repository')
    change(build, 'source', source, 'source')
    change(build, 'sdist', sdist, 'sdist')
    for kind in ('checkout', 'source'):
        path = output/'wheels'/kind/collect.basename(original['wheels'][kind]['path'])
        release.wheel_metadata(path, metadata['python_version'])
        change(build['wheels'][kind], 'path', path, f'wheels.{kind}.path')
    save_json(output/'build.json', build)
    save_json(output/'relocation.json', {'status': 'verified_and_relocated', 'revision': selection['revision'],
              'python': version, 'original_manifest_sha256': digest(output/'build-original.json'),
              'relocated_manifest_sha256': digest(output/'build.json'), 'changes': changes,
              'original_acceptance': accepted})


def download(url, destination, expected=None, size=None):
    with urllib.request.urlopen(url, timeout=180) as response, destination.open('xb') as stream:
        shutil.copyfileobj(response, stream)
    if expected is not None:
        require(digest(destination) == expected, 'download hash mismatch: '+destination.name)
    if size is not None:
        require(destination.stat().st_size == size, 'download size mismatch: '+destination.name)


def interpreter(python, output, build_manifest=None):
    version, pbs_release, hashed, size = interpreter_recipe(python, build_manifest)
    output.mkdir(parents=True, exist_ok=False)
    name = f'cpython-{version}+{pbs_release}-x86_64-unknown-linux-gnu-install_only.tar.gz'
    url = f'https://github.com/astral-sh/python-build-standalone/releases/download/{pbs_release}/'+name
    archive = output/name
    download(url, archive, hashed, size)
    with tarfile.open(archive) as bundle:
        bundle.extractall(output, filter='data')
    save_json(output/'provenance.json', {'version': version, 'release': pbs_release,
              'url': url, 'sha256': hashed, 'bytes': size, 'interpreter': str(output/'python'),
              'build_manifest_sha256': digest(build_manifest) if build_manifest is not None else None})


def dependencies(repository, python, output, build_manifest=None):
    version, _, _, _ = interpreter_recipe(python, build_manifest)
    abi = 'cp'+python.replace('.', '')
    project = tomllib.loads((repository/'python-native/pyproject.toml').read_text())['project']
    requirements = project['dependencies'] + project['optional-dependencies']['hdf5'] + ['pytest']
    output.mkdir(parents=True, exist_ok=False)
    (output/'requirements.txt').write_text('\n'.join(requirements)+'\n')
    command = [sys.executable, '-m', 'pip', 'download', '--disable-pip-version-check', '--no-cache-dir',
               '--only-binary=:all:', '--index-url', 'https://pypi.org/simple', '--python-version', version,
               '--implementation', 'cp', '--abi', abi, '--dest', str(output), '-r', str(output/'requirements.txt')]
    for platform in PLATFORMS:
        command += ['--platform', platform]
    save_json(output/'download-command.json', command)
    with (output/'download.log').open('w') as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
    major_minor = tuple(map(int, python.split('.')))
    accepted = set(cpython_tags(major_minor, abis=[abi], platforms=PLATFORMS))
    accepted.update(compatible_tags(major_minor, interpreter=abi, platforms=PLATFORMS))
    environment = default_environment() | dict(python_version=python, python_full_version=version,
        implementation_version=version, implementation_name='cpython', platform_python_implementation='CPython',
        os_name='posix', sys_platform='linux', platform_system='Linux', platform_machine='x86_64', extra='')
    records, selected, closure = [], {}, list(requirements)
    for wheel in sorted(output.glob('*.whl')):
        name, pkg_version, _, tags = parse_wheel_filename(wheel.name)
        require(bool(tags & accepted), 'incompatible dependency wheel: '+wheel.name)
        url = f'https://pypi.org/pypi/{name}/{pkg_version}/json'
        with urllib.request.urlopen(url, timeout=120) as response:
            data = json.load(response)
        published = next(item for item in data['urls'] if item['filename'] == wheel.name)
        require(digest(wheel) == published['digests']['sha256'] and wheel.stat().st_size == published['size'],
                'dependency differs from PyPI: '+wheel.name)
        name = canonicalize_name(name)
        require(name not in selected, 'duplicate dependency: '+name)
        selected[name] = str(pkg_version)
        record = {'filename': wheel.name, 'sha256': digest(wheel), 'pypi_json_url': url,
                  'python': version, 'accepted_tags': sorted(map(str, tags & accepted)), 'elf_objects': []}
        with zipfile.ZipFile(wheel) as archive:
            names = [n for n in archive.namelist() if n.endswith('.dist-info/METADATA')]
            require(len(names) == 1, 'ambiguous dependency metadata')
            metadata = email.message_from_bytes(archive.read(names[0]))
            dist_names = metadata.get_all('Name', [])
            versions = metadata.get_all('Version', [])
            require(len(dist_names) == 1 and canonicalize_name(dist_names[0]) == name,
                    'dependency name differs from filename: '+wheel.name)
            require(len(versions) == 1 and Version(versions[0]) == pkg_version,
                    'dependency version differs from filename: '+wheel.name)
            require(version in SpecifierSet(metadata.get('Requires-Python', '')), 'dependency Python mismatch')
            closure.extend(metadata.get_all('Requires-Dist', []))
            for member in archive.infolist():
                if member.is_dir():
                    continue
                with archive.open(member) as stream:
                    if stream.read(4) != b'\x7fELF':
                        continue
                with tempfile.NamedTemporaryFile(dir=output) as target:
                    target.write(archive.read(member)); target.flush()
                    symbols = subprocess.check_output(['readelf', '--version-info', target.name], text=True)
                glibcs = {tuple(map(int, v.split('.'))) for v in re.findall(r'GLIBC_(\d+\.\d+(?:\.\d+)?)', symbols)}
                require(all(v <= (2, 28) for v in glibcs), 'dependency requires newer glibc: '+wheel.name)
                record['elf_objects'].append({'path': member.filename, 'glibc_versions': sorted(glibcs)})
        records.append(record)
    active = []
    for text in closure:
        requirement = Requirement(text)
        if requirement.marker and not requirement.marker.evaluate(environment):
            continue
        name = canonicalize_name(requirement.name)
        require(name in selected and selected[name] in requirement.specifier, 'dependency closure failed: '+text)
        active.append(text)
    save_json(output/'provenance.json', {'status': 'verified', 'python': version, 'requirements': requirements,
              'build_manifest_sha256': digest(build_manifest) if build_manifest is not None else None,
              'pyproject_sha256': digest(repository/'python-native/pyproject.toml'), 'maximum_glibc': '2.28',
              'active_requirements': sorted(set(active)), 'wheels': records})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('ci', 'transport', 'relocate', 'interpreter', 'dependencies'))
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--oracles', type=Path)
    parser.add_argument('--artifacts', type=Path)
    parser.add_argument('--python', choices=INTERPRETERS)
    parser.add_argument('--build-manifest', type=Path,
                        help='verified relocated build selecting the exact authenticated CPython patch')
    parser.add_argument('--revision', default=REVISION)
    parser.add_argument('--run-id', type=int, default=RUN_ID)
    parser.add_argument('--oracle-sha256', default=ORACLE_HASH)
    args = parser.parse_args()
    selection = release_identity(args.revision, args.run_id, args.oracle_sha256)
    repository, output = args.repository.resolve(), args.output.resolve()
    build_manifest = args.build_manifest.resolve() if args.build_manifest is not None else None
    if build_manifest is not None:
        require(args.command in ('interpreter', 'dependencies'), 'build manifest is for runtime preparation')
        candidate(repository, selection)
        require(read(build_manifest)['revision'] == selection['revision'], 'runtime build revision mismatch')
    if args.command == 'ci':
        verify_ci(repository, output, selection)
    elif args.command == 'transport':
        transport(repository, args.oracles.resolve(), output, selection)
    elif args.command == 'relocate':
        relocate(repository, args.artifacts.resolve(), args.oracles.resolve(), args.python, output, selection)
    elif args.command == 'interpreter':
        interpreter(args.python, output, build_manifest)
    else:
        candidate(repository, selection)
        dependencies(repository, args.python, output, build_manifest)


if __name__ == '__main__':
    main()
