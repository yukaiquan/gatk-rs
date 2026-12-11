"""Formal CLI comparison on locked artificial diploid SNP/reference inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import pysam

p = argparse.ArgumentParser(description=__doc__)
for name in ('fixture', 'reference-sample', 'binary', 'jar', 'output'):
    p.add_argument('--' + name, type=Path, required=True)
p.add_argument('--flag-negative-source', type=Path)
p.add_argument('--asymmetric-snp-bam', type=Path)
p.add_argument('--low-coverage-snp-bam', type=Path)
p.add_argument('--expect-low-depth-combine-rejection', action='store_true')
a = p.parse_args()
assert not a.expect_low_depth_combine_rejection or a.low_coverage_snp_bam
f, refsample = a.fixture.resolve(), a.reference_sample.resolve()
binary, jar, out = a.binary.resolve(), a.jar.resolve(), a.output.resolve()
def sha(path):
    with path.open('rb') as h:
        return hashlib.file_digest(h, 'sha256').hexdigest()
locks = json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name, expected in locks['inputs'].items():
    assert sha(f / name) == expected, name
snp_bam = f / 'A.bam'
if a.asymmetric_snp_bam:
    snp_bam = a.asymmetric_snp_bam.resolve()
    assert sha(snp_bam) == '069cabbb461a565336974f221b038bd9ae7e297938d29928a9b1ea99308faead'
    assert sha(Path(str(snp_bam)+'.bai')) == '3c800163e78e7b964ca8da4d7277be617559956f65627a949a75c93ccfa4f4fa'
if a.low_coverage_snp_bam:
    assert not a.asymmetric_snp_bam
    snp_bam = a.low_coverage_snp_bam.resolve()
    assert sha(snp_bam) == '0479d99ff9daa79801b59a880def11730b1ef3f162a41348928e0e42c75a6d19'
    assert sha(Path(str(snp_bam)+'.bai')) == 'c367e92d20701522a49bece456b9b6ded2fb23b737d281d35904819a15c1cb23'
reference_name = 'FWD' if (refsample / 'FWD.bam').exists() else 'D2'
reference_hashes = {'FWD':'6733d7aee95cd7c022b9152bcca1ed955986228c1cd2453cbc5b814bbe009238', 'D2':'39679a5f3f65c34b4dfd6bfb4ffd4f443b4338194f128534d5d6cc06d88034a9'}
reference_bam = refsample / (reference_name + '.bam')
assert sha(reference_bam) == reference_hashes[reference_name]
assert sha(jar) == '882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False)
started = time.monotonic()
report = {'stages': {}, 'comparisons': {}, 'negative': {}, 'formal_CLI': True,
          'binary_sha256': sha(binary), 'jar_sha256': sha(jar), 'input_sha256': {
              'A.bam': sha(snp_bam), reference_name+'.bam': sha(reference_bam),
              'ref.fa': sha(f / 'ref.fa')}, 'complete': False}
commands = {}
def save():
    report['seconds'] = time.monotonic() - started
    (out / 'results.json').write_text(json.dumps(report, indent=2) + '\n')
    (out / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
def run(label, command, rust=False):
    commands[label] = command
    begin = time.monotonic()
    q = subprocess.run(command, capture_output=True, text=True,
                       env=os.environ | ({'PATH': ''} if rust else {}))
    (out / (label + '.log')).write_text(q.stdout + q.stderr)
    report['stages'][label] = {'returncode': q.returncode, 'seconds': time.monotonic()-begin}
    save()
    return q

def compare(label, rust, broad):
    def data(path):
        result = []
        for line in path.read_text().splitlines():
            if line.startswith('#'):
                continue
            cols = line.split('\t')
            cols[7] = ';'.join(sorted(cols[7].split(';')))
            result.append(cols)
        return result
    x, y = data(rust), data(broad)
    if x != y:
        i = next((i for i, (left, right) in enumerate(zip(x, y)) if left != right), min(len(x), len(y)))
        report['first_difference'] = {'stage': label, 'row_1based': i+1, 'Rust': x[i:i+1], 'Broad': y[i:i+1]}
        save()
        raise RuntimeError('scientific field mismatch')
    with pysam.VariantFile(str(rust)) as rh, pysam.VariantFile(str(broad)) as bh:
        assert list(rh.header.samples) == list(bh.header.samples), 'sample binding'
        assert [(k,v.length) for k,v in rh.header.contigs.items()] == [(k,v.length) for k,v in bh.header.contigs.items()]
    report['comparisons'][label] = {'rows': len(x), 'scientific_fields_equal': True,
                                  'Rust_sha256': sha(rust), 'Broad_sha256': sha(broad)}
    save()

def required(label, cmd, target, rust=False):
    q = run(label, cmd, rust)
    if q.returncode:
        report['first_blocker'] = {'stage': label, 'error': q.stderr.strip(), 'output_exists': target.exists()}
        save()
        raise RuntimeError('formal CLI rejected; retain guard and evidence')

java = ['java', '-Xmx512m', '-jar', str(jar)]
ref = str(f / 'ref.fa')
region = 'artificialHigh:900-1400'
for sample, bam in [('A', snp_bam), (reference_name, reference_bam)]:
    common = ['HaplotypeCaller', '-R', ref, '-I', str(bam), '-L', region, '-ERC', 'GVCF', '--create-output-variant-index', 'false']
    broad, rust = out/(sample+'.broad.g.vcf'), out/(sample+'.rust.g.vcf')
    required(sample+'-Broad-Caller', java+common+['-O',str(broad)], broad)
    cmd = [str(binary)]+common+['--rust-experimental','true','-O',str(rust)]
    if sample == reference_name:
        cmd += ['--rust-reference-only','true']
    required(sample+'-Rust-Caller', cmd, rust, True)
    compare(sample+'-Caller', rust, broad)

for order in [('A',reference_name), (reference_name,'A')]:
    label = '-'.join(order)
    paths = {}
    for impl in ('Broad','Rust'):
        stem = impl.lower()
        merge, final = out/(label+'.'+stem+'.g.vcf'), out/(label+'.'+stem+'.vcf')
        prefix = java if impl == 'Broad' else [str(binary)]
        extra = [] if impl == 'Broad' else ['--rust-experimental','true','--rust-input-mode','rust-pair']
        args = ['CombineGVCFs','-R',ref] + sum([['-V',str(out/(s+'.'+stem+'.g.vcf'))] for s in order], [])
        if impl == 'Rust' and a.expect_low_depth_combine_rejection:
            q = run(label+'-Rust-Combine',prefix+args+['-O',str(merge),'--create-output-variant-index','false']+extra,True)
            assert q.returncode == 2 and q.stderr.strip() == 'ERROR: Rust SNP producer annotation/depth bounds'
            assert not merge.exists() and not final.exists()
            report['negative'][label+'-low-depth'] = q.stderr.strip()
            continue
        required(label+'-'+impl+'-Combine',prefix+args+['-O',str(merge),'--create-output-variant-index','false']+extra,merge,impl=='Rust')
        required(label+'-'+impl+'-Genotype',prefix+['GenotypeGVCFs','-R',ref,'-V',str(merge),'-O',str(final),'--create-output-variant-index','false']+extra,final,impl=='Rust')
        paths[impl] = (merge,final)
    if a.expect_low_depth_combine_rejection:
        continue
    compare(label+'-Combine',paths['Rust'][0],paths['Broad'][0])
    compare(label+'-Genotype',paths['Rust'][1],paths['Broad'][1])

if a.expect_low_depth_combine_rejection:
    report['complete'] = False
    report['expected_boundary_verified'] = True
    save()
    print(json.dumps(report['negative']))
    raise SystemExit(0)

for name in ('A-Rust-Caller',f'A-{reference_name}-Rust-Combine',f'A-{reference_name}-Rust-Genotype'):
    cmd = commands[name].copy(); target = Path(cmd[cmd.index('-O')+1]); before = sha(target)
    q = run(name+'-existing',cmd,True)
    assert q.returncode and sha(target)==before
    report['negative'][name+'-existing'] = 'rejected; bytes unchanged'
for stage in ('Combine','Genotype'):
    cmd = commands['A-'+reference_name+'-Rust-'+stage].copy()
    input_index = cmd.index('-V')+1
    bad = out/(stage+'.truncated.g.vcf'); bad.write_bytes(Path(cmd[input_index]).read_bytes()[:-18]);cmd[input_index]=str(bad)
    suffix = '.g.vcf' if stage == 'Combine' else '.vcf'
    target=out/(stage+'.must-not-exist'+suffix);cmd[cmd.index('-O')+1]=str(target)
    q=run(stage+'-late-error',cmd,True);assert q.returncode and not target.exists()
    assert not q.stderr.startswith('ERROR: EXPERIMENTAL:'), 'must reach record validation, not CLI usage'
    report['negative'][stage+'-late-error']=q.stderr.strip()
if a.low_coverage_snp_bam:
    original = (out/'A.rust.g.vcf').read_text().splitlines()
    variant = next(i for i,line in enumerate(original) if not line.startswith('#') and line.split('\t')[4] != '<NON_REF>')
    for name in ('rank-outside-bound','rank-missing','ad-mismatch','zero-depth','pl-width','qual-mismatch'):
        lines = original.copy(); c = lines[variant].split('\t')
        vals = c[9].split(':')
        if name == 'rank-outside-bound':
            c[7] = ';'.join('ReadPosRankSum=2.000' if x.startswith('ReadPosRankSum=') else x for x in c[7].split(';'))
        elif name == 'rank-missing':
            c[7] = ';'.join(x for x in c[7].split(';') if not x.startswith('ReadPosRankSum='))
        elif name == 'ad-mismatch': vals[1] = '1,2,0'
        elif name == 'zero-depth': vals[2] = '0'
        elif name == 'pl-width': vals[4] = ','.join(vals[4].split(',')[:-1])
        else: c[5] = '1.00'
        c[9] = ':'.join(vals); lines[variant] = '\t'.join(c)
        bad = out/(name+'.g.vcf'); bad.write_text('\n'.join(lines)+'\n')
        cmd = commands['A-'+reference_name+'-Rust-Combine'].copy()
        cmd[cmd.index('-V')+1] = str(bad)
        target = out/(name+'.must-not-exist.g.vcf');cmd[cmd.index('-O')+1] = str(target)
        q = run(name,cmd,True);assert q.returncode == 2 and not target.exists()
        report['negative'][name] = q.stderr.strip()
if a.flag_negative_source:
    rejected = a.flag_negative_source.resolve()
    assert sha(rejected) == reference_hashes['D2']
    for flag in (1, 256, 512, 1024, 2048):
        with pysam.AlignmentFile(str(rejected), 'rb') as src:
            records = list(src)
            records[-1].flag |= flag
            bad = out / ('late-flag-'+str(flag)+'.bam')
            with pysam.AlignmentFile(str(bad), 'wb', header=src.header) as dst:
                for record in records:
                    dst.write(record)
        cmd = commands[reference_name+'-Rust-Caller'].copy()
        cmd[cmd.index('-I')+1] = str(bad)
        target = out/('late-flag-'+str(flag)+'.absent.g.vcf')
        cmd[cmd.index('-O')+1] = str(target)
        q = run('late-flag-'+str(flag), cmd, True)
        assert q.returncode and 'unsupported record' in q.stderr and not target.exists()
        report['negative']['late-flag-'+str(flag)] = q.stderr.strip()
    for mode in ('reverse-mismatch', 'mapq59', 'quality19'):
        with pysam.AlignmentFile(str(rejected), 'rb') as src:
            records = list(src)
            record = next(r for r in reversed(records) if r.flag == 16)
            if mode == 'reverse-mismatch':
                quality = record.query_qualities
                sequence = record.query_sequence
                record.query_sequence = ('C' if sequence[0] != 'C' else 'A') + sequence[1:]
                record.query_qualities = quality
            elif mode == 'mapq59':
                record.mapping_quality = 59
            else:
                record.query_qualities = [19] * record.query_length
            bad = out/(mode+'.bam')
            with pysam.AlignmentFile(str(bad), 'wb', header=src.header) as dst:
                for record in records:
                    dst.write(record)
        cmd = commands[reference_name+'-Rust-Caller'].copy()
        cmd[cmd.index('-I')+1] = str(bad)
        target = out/(mode+'.absent.g.vcf')
        cmd[cmd.index('-O')+1] = str(target)
        q = run(mode, cmd, True)
        assert q.returncode and not target.exists()
        report['negative'][mode] = q.stderr.strip()
report['complete'] = True
save()
print(json.dumps(report))
