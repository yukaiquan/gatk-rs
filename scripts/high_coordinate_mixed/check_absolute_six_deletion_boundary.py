"""Independent artificial high-coordinate deletion oracle and current Caller guard.
Broad is comparison only. No finalization, default admission, or coordinate rewrite.
"""
import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path
import pysam
p = argparse.ArgumentParser(description=__doc__)
for k in ('fixture', 'jar', 'bin-dir', 'output'):
    p.add_argument('--' + k, type=Path, required=True)
a = p.parse_args()
w, o, bins = a.fixture.resolve(), a.output.resolve(), a.bin_dir.resolve()
def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
for name, digest in json.loads((w / 'input-sha256.json').read_text()).items():
    assert sha(w / name) == digest, name
assert sha(a.jar) == '882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
o.mkdir(exist_ok=False)
# Original absolute geometry; new reads are derived solely from artificial FASTA.
contig = 'artificialHigh'
deleted = (1 << 29) + 1170
start, end = (1 << 29) + 900, (1 << 29) + 1400
with pysam.FastaFile(str(w / 'ref.fa')) as ref:
    length = ref.get_reference_length(contig)
    context = ref.fetch(contig, deleted - 2, deleted + 1)
    assert context[0] != context[1] and context[1] != context[2]
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': contig, 'LN': length}],
              'RG': [{'ID': 'SIXDEL', 'SM': 'SIXDEL', 'PL': 'ILLUMINA', 'LB': 'artificial'}]}
    with pysam.AlignmentFile(str(o / 'SIXDEL.bam'), 'wb', header=header) as dst:
        for i in range(30):
            pos = (1 << 29) + 1099 + i // 2
            seq = ref.fetch(contig, pos, pos + 110)
            k = deleted - 1 - pos
            assert 10 < k < 100
            r = pysam.AlignedSegment(dst.header)
            r.query_name = 'artificial_deletion_' + str(i)
            r.reference_id, r.reference_start = 0, pos
            r.flag, r.mapping_quality = (16 if i % 2 else 0), 60
            if i % 2 == 0:
                seq = seq[:k] + seq[k + 1:]
                r.cigartuples = [(0, k), (2, 1), (0, 109-k)]
            else:
                r.cigartuples = [(0, 110)]
            r.query_sequence = seq
            r.query_qualities = [40] * len(seq)
            r.set_tag('RG', 'SIXDEL')
            dst.write(r)
pysam.index('-c', str(o / 'SIXDEL.bam'))
with pysam.AlignmentFile(str(o / 'SIXDEL.bam'), 'rb') as bam:
    assert len(list(bam.fetch(contig, start-1, end))) == 30
commands = []
def run(cmd, label, empty=False):
    commands.append(cmd)
    r = subprocess.run(cmd, capture_output=True, text=True,
                       env=os.environ | ({'PATH': ''} if empty else {}))
    (o / (label + '.log')).write_text(r.stdout + r.stderr)
    (o / 'commands.json').write_text(json.dumps(commands, indent=2)+'\n')
    return r
region = f'{contig}:{start}-{end}'
cmd = ['java', '-Xmx512m', '-jar', str(a.jar.resolve()), 'HaplotypeCaller',
       '-R', str(w/'ref.fa'), '-I', str(o/'SIXDEL.bam'), '-L', region,
       '--sample-ploidy', '6', '-ERC', 'GVCF', '-OVI', 'false', '-O', str(o/'broad.g.vcf')]
r = run(cmd, 'Broad')
assert r.returncode == 0, r.stderr
with pysam.VariantFile(str(o/'broad.g.vcf')) as f:
    rows = list(f)
    variants = [r for r in rows if r.alts != ('<NON_REF>',)]
assert len(variants) == 1
v = variants[0]
assert v.pos == deleted-1 and len(v.ref) == 2 and v.alts == (v.ref[0], '<NON_REF>')
s = v.samples['SIXDEL']
assert len(s['GT']) == 6 and len(s['PL']) == 28
assert all(len(r.samples['SIXDEL']['PL']) == 7 for r in rows if r not in variants)
target = o/'rust.must-not-exist.g.vcf'
r = run([str(bins/'check_absolute_hexaploid_dev'), str(w/'ref.fa'),
         str(o/'SIXDEL.bam'), region, str(target)], 'Rust', True)
assert r.returncode != 0 and not target.exists()
assert 'absolute window supports validated SNPs only' in r.stderr
result = {'Broad_data_rows': len(rows), 'Broad_variant_rows': len(variants),
          'Broad_variant': str(v).strip(), 'Broad_sample': dict(s),
          'Rust_exit': r.returncode, 'Rust_first_error': r.stderr.strip(),
          'Rust_published': False, 'Rust_fields_matched': [],
          'scope': 'one artificial six-ploid high-coordinate nonrepeat single-base deletion',
          'public_CLI_changed': False, 'downstream_tested': False,
          'reference_sha256': sha(w/'ref.fa'),
          'artifacts_sha256': {n: sha(o/n) for n in ['SIXDEL.bam','SIXDEL.bam.csi','broad.g.vcf']}}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
