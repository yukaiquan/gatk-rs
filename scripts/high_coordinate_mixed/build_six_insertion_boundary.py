"""Artificial nonrepeated high-coordinate insertion: independent Caller boundary."""
import argparse, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p = argparse.ArgumentParser(description=__doc__)
for name in ('fixture', 'jar', 'bin-dir', 'output'):
    p.add_argument('--' + name, type=Path, required=True)
a = p.parse_args()
def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()
refpath = a.fixture.resolve() / 'ref.fa'
assert sha(refpath) == 'f3515e4ddd1dcd2856b20d8e2548ed319cb4eeab856cdc6a46a80992da02ad95'
assert sha(a.jar) == '882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
o = a.output.resolve(); o.mkdir(exist_ok=False)
contig = 'artificialHigh'; anchor = (1 << 29) + 1169
region = f'{contig}:536871812-536872312'
commands = []; result = {}
with pysam.FastaFile(str(refpath)) as ref:
    # Select a different base from both flanks: no equivalent homopolymer anchor.
    flanks = ref.fetch(contig, anchor - 1, anchor + 1)
    inserted = next(b for b in 'ACGT' if b not in flanks)
    for sample, variant in [('SIXINS', True), ('INSREF', False)]:
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': contig, 'LN': ref.get_reference_length(contig)}], 'RG': [{'ID': sample, 'SM': sample, 'PL': 'ILLUMINA', 'LB': 'artificial'}]}
        bam = o / (sample + '.bam')
        with pysam.AlignmentFile(str(bam), 'wb', header=header) as dst:
            for i in range(30):
                pos = (1 << 29) + 1099 + i // 2
                seq = ref.fetch(contig, pos, pos + 110)
                split = anchor - pos
                is_alt = variant and i % 2 == 0
                r = pysam.AlignedSegment(dst.header)
                r.query_name = 'artificial_' + sample + '_' + str(i)
                r.reference_id = 0; r.reference_start = pos
                r.flag = 16 if i % 2 else 0; r.mapping_quality = 60
                r.cigartuples = [(0, split), (1, 1), (0, 110 - split)] if is_alt else [(0, 110)]
                r.query_sequence = seq[:split] + inserted + seq[split:] if is_alt else seq
                r.query_qualities = [40] * len(r.query_sequence)
                r.set_tag('RG', sample); dst.write(r)
        pysam.index('-c', str(bam))
def run(cmd, label, empty=False):
    commands.append(cmd)
    q = subprocess.run(cmd, capture_output=True, text=True, env=os.environ | ({'PATH': ''} if empty else {}))
    (o / (label + '.log')).write_text(q.stdout + q.stderr)
    (o / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
    return q
for sample in ('SIXINS', 'INSREF'):
    target = o / (sample + '.broad.g.vcf')
    q = run(['java', '-Xmx512m', '-jar', str(a.jar.resolve()), 'HaplotypeCaller', '-R', str(refpath), '-I', str(o / (sample + '.bam')), '-L', region, '--sample-ploidy', '6', '-ERC', 'GVCF', '-OVI', 'false', '-O', str(target)], sample + '-Broad')
    assert q.returncode == 0, q.stderr
    rows = [s for s in target.read_text().splitlines() if not s.startswith('#')]
    variants = [s.split('\t') for s in rows if s.split('\t')[4] != '<NON_REF>']
    if sample == 'SIXINS':
        assert len(variants) == 1
        v = variants[0]
        assert int(v[1]) == anchor and v[4] == v[3] + inserted + ',<NON_REF>'
        fields = dict(zip(v[8].split(':'), v[9].split(':')))
        assert len(fields['PL'].split(',')) == 28
    else:
        assert not variants
    exe = 'check_absolute_hexaploid_dev' if sample == 'SIXINS' else 'check_absolute_six_reference_dev'
    rust = o / (sample + '.rust.g.vcf')
    q = run([str(a.bin_dir.resolve() / exe), str(refpath), str(o / (sample + '.bam')), region, str(rust)], sample + '-Rust', True)
    actual = [s for s in rust.read_text().splitlines() if not s.startswith('#')] if rust.exists() else []
    result[sample] = {'Broad_rows': rows, 'Rust_returncode': q.returncode, 'Rust_error': q.stderr, 'Rust_output_exists': rust.exists(), 'data_equal': actual == rows}
result['geometry'] = {'anchor': anchor, 'inserted': inserted, 'flanks': flanks, 'interval': region}
result['hashes'] = {f.name: sha(f) for f in o.iterdir() if f.suffix in ('.bam', '.csi', '.vcf')}
(o / 'results.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps({s: {k: v for k, v in result[s].items() if k != 'Broad_rows'} for s in ('SIXINS', 'INSREF')}, indent=2))
