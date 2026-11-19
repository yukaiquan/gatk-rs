#!/usr/bin/env python3
"""Direct fixed-JAR AssemblyRegionTrimmer differential; synthetic contexts only."""
import pathlib,subprocess,json,os,hashlib
R=pathlib.Path(__file__).resolve().parents[1]; W=R/'tests/work/event-window-unit';W.mkdir(exist_ok=True,parents=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,**kw):
 p=subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,**kw);assert p.returncode==0,p.stderr;return p.stdout
rows=[]
for unit in ['A','AT','GCA','ATAT','ACGTA']:
 for count in [1,2,7]:
  genome='G'*100+unit*count+'C'+'T'*120
  for deletion in [False,True]:
   rf='G'+unit if deletion else 'G';alt='G' if deletion else 'G'+unit
   events=f'100,{rf},{alt};91,G,A'
   rows.append('\t'.join(map(str,[genome,80,100+len(unit)*count,1,len(genome),events])))
# Exercise contig clipping and clipping against the supplied padded assembly span.
for core,padded,events in [((1,200),(1,200),'2,A,C;199,A,T'),((90,110),(85,115),'100,A,T'),((1,20),(1,30),'2,A,AC'),((180,200),(170,200),'199,A,AC')]:
 rows.append('\t'.join(map(str,['A'*200,*core,*padded,events])))
data='\n'.join(rows)+'\n';(W/'input.tsv').write_text(data)
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_mixed_candidate_audit','--no-run','--message-format=json'])
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_mixed_candidate_audit')
run([binary,'--ignored','--exact','window_probe'],env=dict(os.environ,PATH='',GATK_RS_WINDOW_INPUT=str(W/'input.tsv'),GATK_RS_WINDOW_OUTPUT=str(W/'native.tsv')))
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/EventWindowProbe.java'])
expected=run(['java','-XX:-UsePerfData','-cp',f'{W}:{J}','EventWindowProbe'],input=data)
assert expected==(W/'native.tsv').read_text(),(expected,(W/'native.tsv').read_text())
result={'stage':93,'original_method':'AssemblyRegionTrimmer.trim','cases':len(rows),'all_exact':True,'input_sha256':hashlib.sha256(data.encode()).hexdigest(),'results':expected.splitlines()}
(R/'docs/event-window-unit-results.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
