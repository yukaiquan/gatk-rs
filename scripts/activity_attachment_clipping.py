#!/usr/bin/env python3
"""Original two-stage clipping coordinates/CIGAR comparison at independently verified windows."""
import pathlib,json,subprocess,collections,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/activity-attachment'
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd):
 p=subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240);assert p.returncode==0,p.stderr[-3000:];return p.stdout
x=json.loads((R/'docs/activity-attachment-results.json').read_text());assert x['strict_gate_passed']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/ActivityAttachmentProbe.java'])
checks=[]
for p in x['profiles']:
 folder=W/p['case']
 for model in ['CONSERVATIVE','NONE']:
  rows=[s.split('\t') for s in (folder/f'native-{model}.tsv').read_text().splitlines()]
  regions=[s for s in rows if s[0]=='REGION']
  for window in [s for s in rows if s[0]=='WINDOW']:
   rid=window[1];region=regions[int(rid)];a,z=window[2:4]
   expected=run(['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','ActivityAttachmentProbe',folder/'reads.bam',region[3],region[4],a,z]).splitlines()
   attachments=['\t'.join(['ATTACH']+s[2:]) for s in rows if s[0]=='ATTACH' and s[1]==rid]
   prepared=['\t'.join(['TRIM']+s[2:6]) for s in rows if s[0]=='READ' and s[1]==rid]
   assert collections.Counter(attachments)==collections.Counter(s for s in expected if s.startswith('ATTACH\t')),(p['case'],rid,'attach')
   assert prepared==[s for s in expected if s.startswith('TRIM\t')],(p['case'],rid,'trim')
   checks.append({'case':p['case'],'model':model,'region':int(rid),'attached_reads':len(attachments),'trimmed_reads':len(prepared),'coordinates_CIGAR_bases_exact':True,'trimmed_read_order_exact':True})
result={'stage':94,'checks':checks,'original_method':'ReadClipper.hardClipToRegion applied twice, with ReadCoordinateComparator ordering','scope':'component clipping at windows already compared to complete original HaplotypeCaller; original outputs never supplied to native path'}
(R/'docs/activity-attachment-clipping-results.json').write_text(json.dumps(result,indent=2)+'\n');print(len(checks),'clipping checks passed')
