#!/usr/bin/env python3
"""Standalone original GATK oracle for abstract joint-genotyping VCF semantics."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

HASH = '882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
SEQ = 'ACGT'*25
META = """##fileformat=VCFv4.2
##contig=<ID=ctg,length=100>
##ALT=<ID=NON_REF,Description="Any unobserved alternate">
##INFO=<ID=END,Number=1,Type=Integer,Description="End of reference block">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred scaled genotype likelihoods">
##GVCFBlock0-1=minGQ=0(inclusive),maxGQ=1(exclusive)
##GVCFBlock1-100=minGQ=1(inclusive),maxGQ=100(exclusive)
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"""
def block(p,end,dp=12,gq=30):
    return [p,'<NON_REF>',f'END={end}','GT:DP:GQ:MIN_DP:PL',
            f'0/0:{dp}:{gq}:{dp}:'+('0,30,300' if dp else '0,0,0')]
def snp(p):
    return [p,'T,<NON_REF>','.','GT:AD:DP:GQ:PL','0/1:6,6,0:12:70:70,0,80,90,100,120']
def write_sample(path, sample, records):
    rows=['\t'.join(map(str,['ctg',p,'.',SEQ[p-1],alt,'.','.',info,fmt,value]))
          for p,alt,info,fmt,value in records]
    path.write_text(META+sample+'\n'+'\n'.join(rows)+'\n')

def parse(path):
    samples = None
    rows = {}
    for line in path.read_text().splitlines():
        if line.startswith('#CHROM\t'):
            samples = line.split('\t')[9:]
        if line.startswith('#'):
            continue
        cols = line.split('\t')
        assert samples and len(cols) == 9+len(samples)
        chrom,pos,_,ref,alt,_,_,info,fmt,*values = cols
        assert (chrom,pos) not in rows
        rows[(chrom,pos)] = dict(ref=ref, alt=alt, info=info,
             samples={sample:dict(zip(fmt.split(':'),val.split(':'))) for sample,val in zip(samples,values)})
    assert samples == ['A','B']
    return {pos:row for (chrom,pos),row in rows.items() if chrom=='ctg'}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--jar',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--reverse-inputs',action='store_true')
    a=p.parse_args()
    jar=a.jar.resolve()
    assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==HASH
    a.out.mkdir(parents=True,exist_ok=False)
    d=a.out.resolve()
    (d/'ref.fa').write_text('>ctg\n'+SEQ+'\n')
    (d/'ref.fa.fai').write_text('ctg\t100\t5\t100\t101\n')
    md5=hashlib.md5(SEQ.encode()).hexdigest()
    (d/'ref.dict').write_text(f'@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctg\tLN:100\tM5:{md5}\n')
    write_sample(d/'a.g.vcf','A',[block(1,4),snp(5),block(6,12),block(13,15,0,0),block(19,30)])
    write_sample(d/'b.g.vcf','B',[block(1,8),block(9,14),snp(15),block(16,16),snp(17),block(18,30)])
    inputs = ['a.g.vcf','b.g.vcf']
    if a.reverse_inputs:
        inputs.reverse()
    steps=[
        ['CombineGVCFs','-R','ref.fa','-V',inputs[0],'-V',inputs[1],'-O','joined.g.vcf'],
        ['GenotypeGVCFs','-R','ref.fa','-V','joined.g.vcf','-O','calls.vcf']
    ]
    for step in steps:
        res=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar),*step],
                           cwd=d,capture_output=True,text=True,timeout=120)
        (d/(step[0]+'.stderr')).write_text(res.stderr)
        (d/(step[0]+'.stdout')).write_text(res.stdout)
        assert res.returncode == 0, res.stderr[-5000:]
    combined=parse(d/'joined.g.vcf')
    calls=parse(d/'calls.vcf')
    report={'jar_sha256':HASH,'steps':steps,'combined':combined,'calls':calls}
    (d/'observed.json').write_text(json.dumps(report,indent=2)+'\n')
    assert list(combined)==['1','5','6','9','13','15','16','17','18','19']
    blocks = {'1':'4','6':'8','9':'12','13':'14','19':'30'}
    assert {pos:r['info'].removeprefix('END=') for pos,r in combined.items()
            if r['info'].startswith('END=')} == blocks
    assert combined['5']['alt']=='T,<NON_REF>'
    assert combined['5']['samples']['B']==dict(GT='./.',AD='.',DP='12',GQ='30',
                                             MIN_DP='12',PL='0,30,300,30,300,300')
    assert combined['15']['samples']['A']==dict(GT='./.',AD='.',DP='0',GQ='0',
                                              MIN_DP='0',PL='0,0,0,0,0,0')
    for pos in ['16','17','18']:
        assert combined[pos]['samples']['A']==dict(GT='./.'), pos
    assert list(calls)==['5','15','17']
    assert all(r['alt']=='T' for r in calls.values())
    assert calls['5']['samples']=={
        'A':dict(GT='0/1',AD='6,6',DP='12',GQ='70',PL='70,0,80'),
        'B':dict(GT='0/0',AD='12,0',DP='12',GQ='30',PL='0,30,300')
    }
    for pos in ['15','17']:
        assert calls[pos]['samples']=={
            'A':dict(GT='./.'),'B':dict(GT='0/1',AD='6,6',DP='12',GQ='70',PL='70,0,80')
        }
    for pos,an,dp in [('5','4','24'),('15','2','12'),('17','2','12')]:
        info = dict(x.split('=',1) for x in calls[pos]['info'].split(';'))
        assert (info['AN'],info['DP'])==(an,dp)
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
