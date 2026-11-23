#!/usr/bin/env python3
"""Synthetic-only pure Rust merge -> AF -> sample projection -> ordinary VCF."""
import argparse,hashlib,json,pathlib,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(R/'joint-oracle'))
from run import META,HASH,block
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==HASH
EX=R/'target/debug/examples/bounded_joint_dev'
MERGE=R/'target/debug/examples/combine_gvcfs_dev'
seq='A'*100
(O/'ref.fa').write_text('>ctg\n'+seq+'\n');(O/'ref.fa.fai').write_text('ctg\t100\t5\t100\t101\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:100\n')
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,r.stderr[-3000:];return r

def sample(path,name,rows):
 path.write_text(META+name+'\n'+'\n'.join('\t'.join(map(str,['ctg',pos,'.','A',alt,'.','.',info,fmt,value])) for pos,alt,info,fmt,value in rows)+'\n')
def data(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def parsed(p):
 rows=[]
 for l in data(p):
  f=l.split('\t');keys=f[8].split(':');info=dict(x.split('=',1) for x in f[7].split(';'))
  rows.append(dict(CHROM=f[0],POS=f[1],REF=f[3],ALT=f[4],QUAL=f[5],FILTER=f[6],INFO={k:info[k] for k in ['AC','AN','DP']},samples=[{k:v for k,v in zip(keys,s.split(':')) if k in ['GT','GQ','PL','AD','DP']} for s in f[9:]]))
 return rows
reports=[]
for label,pl,brows in [('missing38',38,[block(1,2)]),('zero38',38,[block(5,5,0,0)]),('reference38',38,[block(5,5)]),('reference39',39,[block(5,5)])]:
 d=O/label;d.mkdir();a,b=d/'a.g.vcf',d/'b.g.vcf'
 sample(a,'A',[[5,'T,<NON_REF>','.','GT:AD:DP:GQ:PL',f'0/1:6,6,0:12:{pl}:{pl},0,80,90,100,120']]);sample(b,'B',brows)
 actual=d/'rust.vcf';gold=d/'gold.vcf';middle=d/'gold.g.vcf'
 # No Java, Python or external executable is reachable by either Rust process.
 ok([MERGE,O/'ref.fa',a,b,d/'rust.g.vcf'],{'PATH':''})
 ok([EX,O/'ref.fa',a,b,actual],{'PATH':''})
 ok([EX,O/'ref.fa',b,a,d/'reverse.vcf'],{'PATH':''})
 assert actual.read_bytes()==(d/'reverse.vcf').read_bytes()
 for tool,extra in [('CombineGVCFs',['-V',a,'-V',b,'-O',middle]),('GenotypeGVCFs',['-V',middle,'-O',gold])]:
  r=ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',O/'ref.fa',*extra]);(d/(tool+'.stderr')).write_text(r.stderr)
 assert data(d/'rust.g.vcf')==data(middle)
 assert parsed(actual)==parsed(gold),(label,parsed(actual),parsed(gold))
 # Independent HTSlib reader validates output structure, including header-only VCF.
 ok([R/'upstream/csi-oracle-venv/bin/python','-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==["A","B"];list(v)',actual])
 reports.append(dict(case=label,rows=parsed(actual),empty_runtime_path=True,reverse_exact=True))
# Native input validator must reject positive-depth flat reference PL; its
# state must NOT be silently mapped to absent or zero-depth to make the loop work.
a,b=O/'missing38/a.g.vcf',O/'missing38/b.g.vcf'
flat=O/'flat.g.vcf';sample(flat,'B',[block(5,5,12,0)])
flat.write_text(flat.read_text().replace('0,30,300','0,0,0'))
refa=O/'reference-a.g.vcf';sample(refa,'A',[block(1,2)])
snpb=O/'second-snp.g.vcf';sample(snpb,'B',[[17,'T,<NON_REF>','.','GT:AD:DP:GQ:PL','0/1:6,6,0:12:38:38,0,80,90,100,120']])
invalid={
 'positive_flat':(a,flat),
 'reference_only':(refa,O/'zero38/b.g.vcf'),
 'two_snps':(a,snpb),
}
extra=O/'extra.g.vcf';extra.write_text(a.read_text().replace('##fileformat=VCFv4.2\n','##fileformat=VCFv4.2\n##source=unmodified-haplotypecaller\n'));invalid['extra_metadata']=(extra,b)
wronggq=O/'wronggq.g.vcf';wronggq.write_text(a.read_text().replace(':12:38:38,',':12:37:38,'));invalid['gq_mismatch']=(wronggq,b)
corrupt=O/'corrupt.g.vcf';corrupt.write_bytes(b'\x1f\x8bcorrupt');invalid['compressed_or_corrupt']=(corrupt,b)
for name,inputs in invalid.items():
 dest=O/(name+'.vcf');before=set(O.iterdir());r=run([EX,O/'ref.fa',*inputs,dest],{'PATH':''});assert r.returncode==2 and not dest.exists() and set(O.iterdir())==before,(name,r)
 if name in ['reference_only','two_snps']:assert 'exactly one real SNP required' in r.stderr,r.stderr
refusals=[]
def refuse(dest):
 before=set(O.iterdir());r=run([EX,O/'ref.fa',a,b,dest],{'PATH':''});assert r.returncode==2 and set(O.iterdir())==before,(dest,r);refusals.append(str(dest.relative_to(O)))
existing=O/'existing.vcf';existing.write_bytes(b'keep');refuse(existing);assert existing.read_bytes()==b'keep'
link=O/'link.vcf';link.symlink_to(O/'absent');refuse(link);assert link.is_symlink()
directory=O/'directory.vcf';directory.mkdir();refuse(directory)
for name in ['.vcf','x.g.vcf','x.gvcf','x.vcf.gz','x.VCF','missing/output.vcf']:refuse(O/name)
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('sidecar'+suffix+'.vcf');side=pathlib.Path(str(dest)+suffix);side.symlink_to(O/'absent-index');refuse(dest);assert side.is_symlink()
report=dict(jar_sha256=HASH,synthetic_only=True,cases=reports,input_refusals=list(invalid),publication_refusals=refusals,unsupported_info=['AF','MLEAC','MLEAF','ExcessHet','QD'],scope='One SNP and two samples; existing merge restrictions unchanged; not native general GenotypeGVCFs')
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(f'4 native pipelines, both input orders; exact supported fields and 18 refusal/protection checks')
