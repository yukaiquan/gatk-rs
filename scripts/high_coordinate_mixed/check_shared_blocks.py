"""Compare only independently computed reference blocks, not variant or phase calls."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','probe','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();case=a.case.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
manifest=json.loads((case/'results.json').read_text())
for n,h in manifest['input_sha256'].items():assert hashlib.sha256((case/n).read_bytes()).hexdigest()==h
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
assert hashlib.sha256((f/'ref.fa').read_bytes()).hexdigest()==locks['inputs']['ref.fa']
with pysam.FastaFile(str(f/'ref.fa')) as ref,pysam.AlignmentFile(str(case/'shared.bam'),'rb') as bam:
 bases=ref.fetch(ref.references[0]);events=set();lines=[]
 for r in bam:
  assert r.cigartuples==[(0,r.query_length)] and r.flag in (0,16)
  lines.append(str(r.reference_start)+'\t'+r.query_sequence+'\t'+','.join(map(str,r.query_qualities)))
  events.update((r.reference_start+i+1,q) for i,(b,q) in enumerate(zip(bases[r.reference_start:r.reference_end],r.query_sequence)) if b!=q)
 assert len(events)==2
(out/'reference.txt').write_text(bases+'\n');(out/'reads.tsv').write_text('\n'.join(lines)+'\n')
cmd=[str(a.probe.resolve()),str(out/'reference.txt'),str(out/'reads.tsv'),'900','1400',','.join(str(pos)+':'+alt for pos,alt in sorted(events))]
q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/'probe.log').write_text(q.stdout+q.stderr);assert q.returncode==0
actual=[x.split('\t')[1:] for x in q.stdout.splitlines() if x.startswith('B\t')]
# Oracle is opened only after independent computation has finished.
expected=[]
for row in (case/'Broad.g.vcf').read_text().splitlines():
 if row.startswith('#'):continue
 c=row.split('\t')
 if c[4]!='<NON_REF>':continue
 sample=dict(zip(c[8].split(':'),c[9].split(':')))
 expected.append([c[1],c[7].removeprefix('END='),sample['DP'],sample['MIN_DP'],sample['GQ'],sample['PL']])
r={'events_from_raw_reads':sorted(events),'rows':len(actual),'equal':actual==expected,'actual':actual,'expected':expected,'scope':'reference blocks only; not variant likelihoods or phase'}
(out/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'rows':len(actual),'equal':actual==expected}));assert actual==expected

bad=cmd.copy();bad[-1]=bad[-1].split(',')[0]
q=subprocess.run(bad,capture_output=True,text=True,env=os.environ|{'PATH':''})
assert q.returncode==2 and not q.stdout and 'unsupported mismatch outside discovered SNP' in q.stderr
r['omitted_event_rejected']=True
(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
