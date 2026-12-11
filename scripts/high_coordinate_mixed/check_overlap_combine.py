"""Fresh sparse-agree and conflicting overlap Caller/Combine oracle; no Genotype opening."""
import argparse,json,hashlib,subprocess,sys,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','reference-case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--expect-blocker',action='store_true');a=p.parse_args();root=a.output.resolve();root.mkdir(exist_ok=False);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((a.case/'results.json').read_text());assert lock['complete'] and sha(a.jar)==lock['binary_hashes']['jar'];r={'complete':False,'commands':{},'cases':{}};start=time.monotonic()
for c in ('sparse-agree','conflict'):
 source=a.case/(('agree' if c=='sparse-agree' else 'conflict')+'.bam');assert sha(source)==lock['cases']['agree' if c=='sparse-agree' else 'conflict']['bam_sha256']
 with pysam.AlignmentFile(str(source)) as b:header=b.header;reads=list(b)
 if c=='sparse-agree':
  with pysam.FastaFile(str(a.fixture/'ref.fa')) as fa:seq=fa.fetch(header.references[0])
  groups={}
  for x in reads:
   if x.is_read1:groups.setdefault(any(base!=seq[x.reference_start+i] for i,base in enumerate(x.query_sequence)),[]).append(x.query_name)
  names={n for g in groups.values() for n in sorted(g)[:3]};assert len(names)==6;reads=[x for x in reads if x.query_name in names]
 pc=root/(c+'-input');pc.mkdir();bam=pc/'paired.bam'
 with pysam.AlignmentFile(str(bam),'wb',header=header) as b:
  for x in reads:b.write(x)
 pysam.index(str(bam));(pc/'results.json').write_text(json.dumps({'inputs':{'paired.bam':sha(bam),'ref.fa':sha(a.fixture/'ref.fa')},'jar_sha256':sha(a.jar)},indent=2)+'\n')
 cmd=[sys.executable,str(Path(__file__).with_name('check_paired_combine.py')),'--fixture',str(a.fixture.resolve()),'--paired-case',str(pc),'--reference-case',str(a.reference_case.resolve()),'--binary',str(a.binary.resolve()),'--jar',str(a.jar.resolve()),'--output',str(root/(c+'-run'))]+(['--expect-blocker'] if a.expect_blocker else [])
 r['commands'][c]=cmd;q=subprocess.run(cmd,text=True,capture_output=True);(root/(c+'.log')).write_text(q.stdout+q.stderr);d=json.loads((root/(c+'-run')/'results.json').read_text());r['cases'][c]=d;r['seconds']=time.monotonic()-start;(root/'results.json').write_text(json.dumps(r,indent=2)+'\n');assert q.returncode==0,q.stderr
if not a.expect_blocker:
 r['extra_negative']={}
 for c in ('sparse-agree','conflict'):
  run_dir=root/(c+'-run');d=r['cases'][c];base=d['commands']['P-R-Rust'];original=(run_dir/'P.Rust.g.vcf').read_text()
  for label in ('wrong-source','mixed-source','wrong-reference','rank-bound'):
   cmd=base.copy();dest=run_dir/(label+'.result.g.vcf');cmd[cmd.index('-O')+1]=str(dest)
   if label=='wrong-reference':
    text=(a.fixture/'ref.fa').read_text();head,seq=text.split('\n',1);seq=''.join(seq.splitlines());site=int(next(l for l in original.splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>').split('\t')[1]);alt=next(b for b in 'ACGT' if b!=seq[site-1]);bad=run_dir/'wrong-reference.fa';bad.write_text(head+'\n'+seq[:site-1]+alt+seq[site:]+'\n');cmd[cmd.index('-R')+1]=str(bad)
   else:
    text=original
    if label=='wrong-source':text=text.replace('##source=gatk-rust-overlapping-paired-snp-development-v1','##source=unknown')
    elif label=='mixed-source':text=text.replace('##source=gatk-rust-overlapping-paired-snp-development-v1','##source=gatk-rust-overlapping-paired-snp-development-v1\n##source=gatk-rust-nonoverlapping-paired-snp-development-v1')
    else:
     import re
     text=re.sub(r'BaseQRankSum=[^;\t]+','BaseQRankSum=999',text)
    bad=run_dir/(label+'.input.g.vcf');bad.write_text(text);cmd[cmd.index('-V')+1]=str(bad)
   q=subprocess.run(cmd,text=True,capture_output=True,env=__import__('os').environ|{'PATH':''});r['commands'][c+'-'+label]=cmd;r['extra_negative'][c+'-'+label]={'code':q.returncode,'error':q.stderr};assert q.returncode!=0 and not dest.exists(),label
r['complete']=True;r['seconds']=time.monotonic()-start;(root/'results.json').write_text(json.dumps(r,indent=2)+'\n')
