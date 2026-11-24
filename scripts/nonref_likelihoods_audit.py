#!/usr/bin/env python3
"""Original NON_REF API + same-BAM single-SNP GVCF comparisons; no writer enabled."""
import pathlib,subprocess,json,random,hashlib,argparse
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/nonref_likelihoods_probe';PY=R/'upstream/csi-oracle-venv/bin/python'
def run(cmd,data=None,env=None):return subprocess.run(list(map(str,cmd)),input=data,capture_output=True,text=True,env=env,timeout=180)
def ok(cmd,data=None,env=None):
 r=run(cmd,data,env);assert r.returncode==0,(cmd,r.stderr[-2000:]);return r.stdout
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',O,R/'tests/oracles/NonRefLikelihoodProbe.java'])
JAVA=['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'org.broadinstitute.hellbender.tools.walkers.genotyper.NonRefLikelihoodProbe']
def compare(rust,original):
 r=rust.split('\t');j=original.split('\t');assert list(map(float,r[1].split(',')))==list(map(float,j[0].split(','))),(r,j);assert r[2:]==j[1:],(r,j)
rng=random.Random(20261124);matrices=['-1;-1','0;-0.05','0;-0.1','0;-0.2','0;-0.20000001','-0.2;0','0,-4;-4,0','0,0,-4;-4,-4,0']
matrices += ['-10000,0;0,-10000', ','.join(['0','-10000']*64)+';'+','.join(['-10000','0']*64)]
for i in range(256):
 n=1+i%32;rows=[[round(rng.uniform(-8,0),7) for _ in range(n)] for _ in range(2)]
 if i%7==0:rows[1][0]=rows[0][0]
 matrices.append(';'.join(','.join(map(str,r)) for r in rows))
data='\n'.join(matrices)+'\n';rust=ok([EX],data,{'PATH':''}).splitlines();original=ok(JAVA,data).splitlines();assert len(rust)==len(original)==len(matrices)
for r,j in zip(rust,original):compare(r,j)
component=[{'input':m,'original':j} for m,j in zip(matrices,original)];print('component',len(component),'exact',flush=True)
native=[]
profiles=[('balanced24',6,6,40,False,710701),('balanced20',5,5,40,False,710701),('ref_heavy',8,3,40,False,710701),('alt_heavy',3,8,40,False,710701),('low8',2,2,40,False,710701),('mapq60',6,6,60,False,710701),('mixed_strands',6,6,40,True,710701),('other_context',5,5,40,True,710703)]
for name,nref,nalt,mapq,reverse,seed in profiles:
 d=O/name;d.mkdir();rng=random.Random(seed);ref=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',ref)]);reads=[]
 for start,end in [(360,650),(380,630)]:
  for allele,count in [(0,nref),(1,nalt)]:
   for i in range(count):
    seq=list(ref[start:end])
    if allele:seq[499-start]='ACGT'[('ACGT'.index(seq[499-start])+1)%4]
    b=bytearray(record(name=f'r{len(reads):03}',pos=start,seq=''.join(seq),cigar=((end-start,0),),flag=(16 if reverse and i%2 else 0),qual=bytes([40]*len(seq))));b[13]=mapq;reads.append(bytes(b))
 h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:sample\tPL:ILLUMINA\n',refs=(('chr1',1600),));bam=d/'reads.bam';bam.write_bytes(bgzf(h+b''.join(reads),47));ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',bam])
 lines=ok([EX,bam,d/'ref.fa','chr1:301-750'],env={'PATH':''}).splitlines();assert len(lines)==2;site=lines[0].split('\t');r=lines[1];matrix=r.split('\t')[0];j=ok(JAVA,matrix+'\n').strip();compare(r,j)
 dest=d/'original.g.vcf';ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',bam,'-L','chr1:301-750','-ERC','GVCF','-O',dest])
 rows=[l for l in dest.read_text().splitlines() if not l.startswith('#')];variants=[l for l in rows if l.split('\t')[4]!='<NON_REF>'];assert len(variants)==1
 f=variants[0].split('\t');assert site==['SITE',f[1],f[3],f[4].split(',')[0]];v=dict(zip(f[8].split(':'),f[9].split(':')));values=r.split('\t')[2:];want=[v[k] for k in ['PL','GT','GQ','AD','DP']];assert values==want,(name,values,want)
 native.append({'case':name,'nref':nref*2,'nalt':nalt*2,'mapq':mapq,'mixed_strands':reverse,'site':site[1:],'matrix':matrix,'nonref':r.split('\t')[1],'original_component':j,'original_gvcf_rows':rows,'compared_fields':dict(zip(['PL','GT','GQ','AD','DP'],values)),'hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [bam,d/'ref.fa',dest]}});print(name,'six PL and genotype/depth exact',flush=True)
guards=[]
for name,data in [('nan','nan;0\n'),('infinity','-inf;0\n'),('width','0,0;0\n'),('too_many',','.join(['0']*129)+';'+','.join(['-4']*129)+'\n')]:
 r=run([EX],data,{'PATH':''});assert r.returncode==2 and not r.stdout;guards.append({'case':name,'error':r.stderr.strip()})
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'component':component,'native':native,'guards':guards,'scope':'NON_REF component and selected SNP fields, not complete variant rows or gVCF pipeline'},indent=2)+'\n');print('PASS',len(component),'component',len(native),'native',len(guards),'guards')
