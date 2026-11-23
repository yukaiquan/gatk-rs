#!/usr/bin/env python3
"""Pinned, synthetic original GATK gVCF creation and joint-ingestion probe."""
import argparse, hashlib, json, pathlib, random, subprocess, sys
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf, header, record
from fasta_fixtures import write_reference

PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
p=argparse.ArgumentParser()
p.add_argument('--out',required=True,type=pathlib.Path)
p.add_argument('--rust-example',type=pathlib.Path)
a=p.parse_args()
D=a.out.resolve(); D.mkdir(exist_ok=False,parents=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(J.open('rb'),'sha256').hexdigest()==PIN
PY=R/'upstream/csi-oracle-venv/bin/python'
rng=random.Random(128019)
ref=''.join(rng.choice('ACGT') for _ in range(900))
pos=451
alt='ACGT'[('ACGT'.index(ref[pos-1])+1)%4]
write_reference(D/'ref.fa',[('chr1',ref)],width=60)
# FASTA description is immaterial to Java; standardize it for downstream parser comparison.
fa=D/'ref.fa'
fa.write_bytes(fa.read_bytes().replace(b'>chr1 synthetic\n',b'>chr1\n',1))
fai=D/'ref.fa.fai'
fai.write_text(fai.read_text().replace('\t16\t','\t6\t',1))
commands=[]
def run(cmd,name,expected=0,env=None):
    cmd=list(map(str,cmd))
    q=subprocess.run(cmd,cwd=D,capture_output=True,text=True,timeout=120,env=env)
    commands.append(dict(args=cmd,exit=q.returncode))
    (D/(name+'.stderr')).write_text(q.stderr)
    assert q.returncode==expected,q.stderr[-4500:]
    return q
def java(tool,name,*args):
    return run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,*args],name)
for sample,start in [('A',310),('B',360)]:
    h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',900),))
    rows=[]
    for offset in range(12):
        i=start+offset
        for allele in range(2):
            seq=list(ref[i:i+185])
            if sample=='A' and allele==1:
                seq[pos-1-i]=alt
            rows.append(record(name=f'r{len(rows):03}',pos=i,seq=''.join(seq),
                               cigar=((len(seq),0),),qual=bytes([40]*len(seq))))
    (D/(sample+'.bam')).write_bytes(bgzf(h+b''.join(rows)))
    run([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',sample+'.bam'],sample+'-index')
    java('HaplotypeCaller',sample,'-ERC','GVCF','-R','ref.fa','-I',sample+'.bam','-L','chr1:300-560','-O',sample+'.g.vcf')
java('CombineGVCFs','combine','-R','ref.fa','-V','A.g.vcf','-V','B.g.vcf','-O','joined.g.vcf')
java('GenotypeGVCFs','genotype','-R','ref.fa','-V','joined.g.vcf','-O','calls.vcf')
def summarize(fname):
    raw=(D/fname).read_text().splitlines()
    data=[l.split('\t') for l in raw if not l.startswith('#')]
    schemas=[l for l in raw if l.startswith(('##ALT=','##INFO=','##FORMAT=','##contig=','##GVCFBlock'))]
    interval=[]
    for x in data:
        if (type_end:=next((v[4:] for v in x[7].split(';') if v.startswith('END=')),None)) is not None or x[4]=='<NON_REF>':
            interval.append([int(x[1]),int(type_end or x[1]),x[8],x[9:]])
    return {'sha256':hashlib.sha256((D/fname).read_bytes()).hexdigest(),'record_count':len(data),
            'schema':schemas,'other_metadata_keys':[l.split('=',1)[0] for l in raw if l.startswith('##') and l not in schemas],
            'record_info_fields':sorted({k.split('=',1)[0] for x in data for k in x[7].split(';')}),
            'format_shapes':sorted({x[8] for x in data}),'blocks':interval,
            'singleton_no_end':sum(x[4]=='<NON_REF>' and not x[7].startswith('END=') for x in data),
            'target_record':next((x for x in data if int(x[1])==pos and x[4]!='<NON_REF>'),None)}
reports={name:summarize(name) for name in ['A.g.vcf','B.g.vcf','joined.g.vcf','calls.vcf']}
assert [v['record_count'] for v in reports.values()]==[22,19,40,1]
assert [sum(v.startswith('##GVCFBlock') for v in reports[f]['schema']) for f in ('A.g.vcf','B.g.vcf','joined.g.vcf')]==[65]*3
assert [reports[f]['singleton_no_end'] for f in ('A.g.vcf','B.g.vcf','joined.g.vcf')]==[0,0,24]
got=reports['calls.vcf']['target_record']; assert got and got[4]==alt,got
assert [v.split(':')[0] for v in got[9:]]==['0/1','0/0'],got
rust=None
if a.rust_example:
    q=run([a.rust_example.resolve(),'ref.fa','A.g.vcf','B.g.vcf','rust.g.vcf'],'rust',expected=2,env={'PATH':''})
    assert not (D/'rust.g.vcf').exists()
    rust=q.stderr.strip()
    assert rust=='combine_gvcfs_dev: unsupported metadata declaration',rust
(D/'results.json').write_text(json.dumps({'jar_sha256':PIN,'target_pos':pos,'expected_alt':alt,
    'reports':reports,'rust_expected_refusal':rust,'commands':commands},indent=2)+'\n')
print('Native chain passed. Counts:',{k:v['record_count'] for k,v in reports.items()},'Rust:',rust)
