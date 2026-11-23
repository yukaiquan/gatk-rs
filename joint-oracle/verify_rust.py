#!/usr/bin/env python3
"""Compare the bounded Rust intermediate and downstream original GATK calls."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from run import HASH, META, block, parse, snp

here = Path(__file__).resolve().parent
root = here.parent
fixture_default = root/'tests/work/joint-oracle/verified-ab'
jar = root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==HASH
exe = root/'target/debug/examples/combine_gvcfs_dev'
args = argparse.ArgumentParser()
args.add_argument('--fixture', type=Path, default=fixture_default)
args.add_argument('--out', type=Path, default=root/'tests/work/joint-oracle/rust-verified')
opt = args.parse_args()
fixture = opt.fixture.resolve()
out = opt.out.resolve()
out.mkdir(parents=True,exist_ok=False)

def execute(inputs, dest, reference= None):
    return subprocess.run([exe, reference or fixture/'ref.fa', *inputs, dest],
                          capture_output=True,text=True,timeout=10,env={'PATH':''})
inputs = [fixture/'a.g.vcf',fixture/'b.g.vcf']
expected_middle, expected_calls = map(parse,[fixture/'joined.g.vcf',fixture/'calls.vcf'])

def records(p):
    return [row for row in p.read_bytes().splitlines() if not row.startswith(b'#')]
passes = []
for label, sources in [('ab',inputs),('ba',inputs[::-1])]:
    middle = out/f'{label}.g.vcf'
    r = execute(sources,middle)
    assert r.returncode==0, r.stderr
    assert parse(middle)==expected_middle
    # Compare records verbatim (including QUAL, FILTER, exact FORMAT order and placeholders).
    assert records(middle)==records(fixture/'joined.g.vcf')
    calls = out/f'{label}.vcf'
    g = subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar),'GenotypeGVCFs',
                        '-R',fixture/'ref.fa','-V',middle,'-O',calls],
                       capture_output=True,text=True,timeout=120)
    (out/f'{label}.stderr').write_text(g.stderr)
    assert g.returncode==0, g.stderr[-3000:]
    assert parse(calls)==expected_calls and records(calls)==records(fixture/'calls.vcf')
    passes.append(dict(order=label,intermediate_exact_records=len(expected_middle),
                       downstream_exact_records=len(expected_calls)))

# A second, distinct fixture: nonuniform reference, simultaneous and staggered singleton blocks.
second = out/'second'
second.mkdir()
seq = 'GGCCAGTCAA' * 10
ref = second/'ref.fa'
ref.write_text('>ctg\n'+seq+'\n')
(second/'ref.fa.fai').write_text('ctg\t100\t5\t100\t101\n')
(second/'ref.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n'
    f'@SQ\tSN:ctg\tLN:100\tM5:{hashlib.md5(seq.encode()).hexdigest()}\n')
second_inputs = [second/'a.g.vcf', second/'b.g.vcf']
for path,sample,rows in zip(second_inputs,['A','B'],[
        [block(1,2),block(3,3),block(4,4),snp(5),block(6,9)],
        [block(1,2),block(3,4),block(5,5),block(6,6),block(7,9)]]):
    path.write_text(META+sample+'\n'+'\n'.join(
        '\t'.join(map(str,['ctg',pos,'.',seq[pos-1],alt,'.','.',info,fmt,value]))
        for pos,alt,info,fmt,value in rows)+'\n')
def oracle(command, source, dest):
    terms = [word for p in source for word in ['-V',p]]
    p = subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar),command,
                        '-R',ref,*terms,'-O',dest],capture_output=True,text=True,timeout=120)
    assert p.returncode==0,p.stderr[-3000:]
gold,actual = second/'gold.g.vcf',second/'rust.g.vcf'
gold_calls,actual_calls = second/'gold.vcf',second/'rust.vcf'
oracle('CombineGVCFs',second_inputs,gold)
result = execute(second_inputs,actual,ref)
assert result.returncode==0,result.stderr
assert records(gold)==records(actual),(records(gold),records(actual))
assert list(parse(actual))==['1','3','4','5','6','7']
oracle('GenotypeGVCFs',[gold],gold_calls)
oracle('GenotypeGVCFs',[actual],actual_calls)
assert records(gold_calls)==records(actual_calls)
assert list(parse(actual_calls))==['5']

a,b = [x.read_text() for x in inputs]
cases = dict(
    duplicate_sample=(a,b.replace('\tFORMAT\tB\n','\tFORMAT\tA\n')),
    two_snps_same_position=(a,a.replace('\tFORMAT\tA\n','\tFORMAT\tB\n')),
    block_overlap=(a.replace('END=4\t','END=5\t',1),b),
    inconsistent_reference=(a.replace('ctg\t5\t.\tA\t','ctg\t5\t.\tC\t'),b),
    pl_wrong_length=(a.replace('70,0,80,90,100,120','70,0,80'),b),
    positive_depth_gq_zero=(a.replace('0/0:12:30:12','0/0:12:0:12',1),b),
    unequal_dp_min_dp=(a.replace('0/0:12:30:12','0/0:12:30:11',1),b),
    invalid_zero_depth_pl=(a.replace('0/0:0:0:0:0,0,0','0/0:0:0:0:0,1,2'),b),
    inconsistent_header=(a,b.replace('Minimum depth','Another label')),
    unsupported_gq_band=(a.replace('GVCFBlock1-100','GVCFBlock1-99'),b),
    extra_format_field=(a.replace('GT:DP:GQ:MIN_DP:PL','GT:DP:GQ:MIN_DP:PL:FT',1),b),
    extra_metadata=(a.replace('##fileformat=VCFv4.2\n','##fileformat=VCFv4.2\n##source=test\n'),b),
    bad_version=(a.replace('VCFv4.2','VCFv4.2-extra'),b),
    hom_alt=(a.replace('0/1:6,6,0','1/1:6,6,0',1),b),
    phased_snp=(a.replace('0/1:6,6,0','0|1:6,6,0',1),b),
    multiallelic=(a.replace('T,<NON_REF>','T,G,<NON_REF>',1),b),
    oversized=('x' * (2**20+1),b),
)
for label,(first_text,second_text) in cases.items():
    x,y = out/f'{label}.a.g.vcf',out/f'{label}.b.g.vcf'
    x.write_text(first_text)
    y.write_text(second_text)
    dest=out/f'{label}.g.vcf'
    r=execute([x,y],dest)
    assert r.returncode==2 and not dest.exists(), (label,r.stderr)
dest=out/'existing.g.vcf'
dest.write_bytes(b'untouched')
r=execute(inputs,dest)
assert r.returncode==2 and dest.read_bytes()==b'untouched'
publication = []
def refuse(dest):
    before = set(out.iterdir())
    r = execute(inputs,dest)
    assert r.returncode==2 and set(out.iterdir())==before, (dest, r.stderr)
    publication.append(dest.name)

for name in ['.g.vcf', 'wrong.vcf', 'wrong.g.vcf.gz', 'wrong.G.VCF', 'wrong.gvcf', ' .g.vcf']:
    refuse(out/name)
refuse(out/'missing'/'output.g.vcf')
directory = out/'directory.g.vcf'
directory.mkdir()
refuse(directory)
assert directory.is_dir()
blocked = out/'symlink.g.vcf'
blocked.symlink_to(out/'absent')
refuse(blocked)
assert blocked.is_symlink() and not blocked.exists()
for suffix in ['.idx','.tbi','.csi']:
    dest = out/(suffix[1:]+'_conflict.g.vcf')
    index = Path(str(dest)+suffix)
    if suffix=='.tbi':
        index.symlink_to(out/'absent-index')
    else:
        index.write_bytes(b'stale index')
    refuse(dest)
    assert not dest.exists()
    assert index.is_symlink() if suffix=='.tbi' else index.read_bytes()==b'stale index'
assert not any(p.is_dir() for p in out.iterdir() if p not in [directory,second]), 'staging left behind'
(out/'verification.json').write_text(json.dumps({
  'synthetic_only':True,'jar_sha256':HASH,'success':passes,
  'second_fixture':dict(intermediate_exact_records=6,downstream_exact_records=1),
  'refusals':list(cases)+['no_clobber']+publication,'native_process_empty_path':True,
  'scope':'Exact data rows only, not headers or whole-command compatibility'
},indent=2)+'\n')
print(f'2 input orders: 10 exact merged rows and 3 exact downstream rows each; second fixture 6+1 exact rows; {len(cases)+1+len(publication)} refusals passed')
