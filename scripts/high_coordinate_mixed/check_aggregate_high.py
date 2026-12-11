"""Offline aggregation of existing artificial replay-bound development entry points."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import pysam

ALLOWED = {
    'gatkrs',
    'examples/check_absolute_six_deletion_final_dev',
    'examples/check_absolute_six_overlap_final_dev',
    'examples/check_absolute_empty_trio_genotype_dev',
    'examples/check_absolute_dosage_trio_genotype_dev',
    'examples/check_absolute_six_insertion_final_dev',
}
EOF = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')

def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def confined(root, name):
    path = (root / name).resolve()
    if not path.is_relative_to(root):
        raise ValueError('path outside fixture/build root')
    return path

def decoded(path):
    raw = path.read_bytes()
    return gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw

def fields(raw):
    result = []
    for row in raw.decode().splitlines():
        if not row.startswith('#'):
            cols = row.split('\t')
            cols[7] = ';'.join(sorted(cols[7].split(';')))
            result.append(cols)
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixtures', required=True, type=Path,
                        help='Preserved task root containing evidence/, not real sample data')
    parser.add_argument('--bin-dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--preflight-only', action='store_true')
    a = parser.parse_args()
    started = time.monotonic()
    root, bins, out = a.fixtures.resolve(), a.bin_dir.resolve(), a.output.resolve()
    manifest = json.loads(Path(__file__).with_name('aggregate-high-manifest.json').read_text())
    # All missing files are diagnosed before hashing or creating any output.
    missing = [name for name in manifest['files'] if not confined(root, name).is_file()]
    if missing:
        raise ValueError('missing locked fixtures: ' + ', '.join(missing))
    for name, lock in manifest['files'].items():
        path = confined(root, name)
        if path.stat().st_size != lock['bytes'] or digest(path) != lock['sha256']:
            raise ValueError('locked fixture mismatch: ' + name)
    def expand(token):
        if isinstance(token, str):
            return token
        if set(token) == {'file'} and token['file'] in manifest['files']:
            return str(confined(root, token['file']))
        if set(token) == {'bin'} and token['bin'] in ALLOWED:
            p = confined(bins, token['bin'])
            if not p.is_file() or not os.access(p, os.X_OK):
                raise ValueError('missing executable: ' + token['bin'])
            return str(p)
        raise ValueError('invalid manifest argument')
    commands = {c['name']: [expand(t) for t in c['argv']] for c in manifest['cases']}
    preflight_seconds = time.monotonic() - started
    if out.exists() or out.is_symlink():
        raise ValueError('output already exists')
    if a.preflight_only:
        print(json.dumps({'preflight': 'passed', 'files': len(manifest['files']),
                          'seconds': preflight_seconds, 'execution': False}))
        return
    out.mkdir()
    def execute(case):
        name = case['name']; begin = time.monotonic(); target = out / name
        cmd = commands[name] + [str(target)]
        def run(label, argv):
            q = subprocess.run(argv, capture_output=True, text=True,
                               env=os.environ | {'PATH': ''})
            (out / (label + '.log')).write_text(q.stdout + q.stderr)
            (out / (label + '.command.json')).write_text(json.dumps(argv, indent=2)+'\n')
            return q
        q = run(name, cmd)
        if q.returncode or 'full reference audits: 1' not in q.stderr:
            raise RuntimeError(name + ': execution/audit failed; see log')
        vcf = target / 'final.vcf.gz'
        expected = decoded(confined(root, case['expected']))
        actual = decoded(vcf)
        if actual != expected or fields(actual) != fields(decoded(confined(root, case['oracle']))):
            raise RuntimeError(name + ': byte/independent Broad field mismatch')
        if not vcf.read_bytes().endswith(EOF):
            raise RuntimeError(name + ': missing canonical BGZF EOF')
        queries = []
        with pysam.VariantFile(str(vcf)) as f:
            records = list(f)
            for contig in dict.fromkeys(r.contig for r in records):
                local = [r for r in records if r.contig == contig]
                points = sorted({p for r in local for p in (r.pos-1, r.pos, r.stop, r.stop+1) if p > 0})
                for pos in points:
                    got = list(map(str, f.fetch(contig, pos-1, pos)))
                    want = [str(r) for r in local if r.start < pos and r.stop >= pos]
                    if got != want:
                        raise RuntimeError(name + ': CSI overlap mismatch')
                    queries.append([contig, pos, len(got)])
                low, high = min(r.start for r in local), max(r.stop for r in local)
                if list(map(str, f.fetch(contig, low, high))) != list(map(str, local)):
                    raise RuntimeError(name + ': full interval CSI mismatch')
        before = {p.name: digest(p) for p in target.iterdir()}
        q = run(name+'-existing', cmd)
        if q.returncode == 0 or before != {p.name: digest(p) for p in target.iterdir()}:
            raise RuntimeError(name + ': no-clobber failed')
        # Corrupt only a local copy of the persisted merge; original bytes stay locked.
        bad = out / (name + '.truncated')
        merged = Path(cmd[case['merged_index']]); bad.write_bytes(merged.read_bytes()[:-8])
        badcmd = cmd.copy(); badcmd[case['merged_index']] = str(bad)
        badtarget = out / (name+'-rejected'); badcmd[-1] = str(badtarget)
        q = run(name+'-late-input', badcmd)
        if q.returncode == 0 or badtarget.exists():
            raise RuntimeError(name + ': bad input published')
        return {'name': name, 'seconds': time.monotonic()-begin, 'records': len(records),
                'decoded_bytes_equal': True, 'saved_Broad_fields_equal': True,
                'queries': queries, 'no_clobber': True, 'bad_input_unpublished': True,
                'full_reference_audits_per_positive': 1}
    results = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            jobs = {pool.submit(execute, c): c['name'] for c in manifest['cases']}
            for job in concurrent.futures.as_completed(jobs):
                result = job.result(); results.append(result)
                print(json.dumps(result), flush=True)
                (out/'progress.json').write_text(json.dumps(results, indent=2)+'\n')
        if list(out.glob('.gatk-dev-csi-*')):
            raise RuntimeError('private staging residue')
    except Exception as exc:
        (out/'FAILED.json').write_text(json.dumps({'error':str(exc), 'completed':results}, indent=2)+'\n')
        raise
    report = {'base': manifest['base'], 'cases': results, 'seconds':time.monotonic()-started,
              'preflight_seconds': preflight_seconds, 'locked_files': len(manifest['files']),
              'Broad_regenerated_this_run': False, 'Rust': 'actual original-input replay plus persisted products, final native bundle',
              'HTSlib': pysam.__samtools_version__, 'PATH':'empty', 'public_CLI_changed':False}
    (out/'results.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({'passed':len(results), 'seconds':report['seconds']}))

if __name__ == '__main__':
    main()
