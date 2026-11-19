#!/usr/bin/env python3
"""Check actual scoring windows and candidate/read evidence against full HaplotypeCaller."""
import pathlib,json,subprocess,os,hashlib,collections
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/event-window-trace';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,env=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,env=env);assert p.returncode==0,p.stderr[-3000:];return p.stdout
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_mixed_candidate_audit','--no-run','--message-format=json'])
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_mixed_candidate_audit')
profiles=[]
for name in ['repeat_ins_cis','repeat_ins_trans','edge_left_repeat','edge_right_repeat','cross_left','cross_right']:
 source=R/'tests/work/event-window-audit'/name;folder=W/name;folder.mkdir(exist_ok=True)
 bam=source/'reads.bam';fa=source/'ref.fa';genome=''.join(fa.read_text().splitlines()[1:]);out=folder/'native.vcf';trace=folder/'native.tsv';out.unlink(missing_ok=True);trace.unlink(missing_ok=True)
 run([binary,'--ignored','--exact','audit','--nocapture'],env=dict(os.environ,PATH='',GATK_RS_AUDIT_EVENT_TRIM='1',GATK_RS_AUDIT_BAM=str(bam),GATK_RS_AUDIT_FASTA=str(fa),GATK_RS_AUDIT_MODEL='NONE',GATK_RS_AUDIT_PADDING='100',GATK_RS_AUDIT_OUTPUT=str(out),GATK_RS_AUDIT_TRACE=str(trace)))
 lines=[s.split('\t') for s in trace.read_text().splitlines()];reference=next(s for s in lines if s[0]=='REF');start=int(reference[2]);ref=reference[3]
 haps=[s[1] for s in lines if s[0]=='HAP'];reads=['\t'.join(s[1:]) for s in lines if s[0]=='READ']
 pairs=folder/'original.pairs'
 command=['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',fa,'-I',bam,'-O',folder/'original.vcf','--pair-hmm-results-file',pairs,'--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
 run(command)
 dump=[s.split() for s in pairs.read_text().splitlines() if s and not s.startswith('#')];original_haps=list(dict.fromkeys(s[0] for s in dump));original_ref=next(s for s in original_haps if s in genome);original_start=genome.index(original_ref)+1
 original_reads=[]
 for i in range(0,len(dump),len(original_haps)):
  block=dump[i:i+len(original_haps)];assert [s[0] for s in block]==original_haps and all(s[1:6]==block[0][1:6] for s in block)
  s=block[0];original_reads.append('\t'.join([s[1]]+[','.join(str(ord(c)-33) for c in q) for q in s[2:6]]))
 matches={'window':start==original_start and ref==original_ref,'candidate_set':set(haps)==set(original_haps),'prepared_read_multiset':collections.Counter(reads)==collections.Counter(original_reads)}
 profiles.append({'case':name,'native_window':[start,start+len(ref)-1],'original_window':[original_start,original_start+len(original_ref)-1],'native_haplotype_lengths':list(map(len,haps)),'original_haplotype_lengths':list(map(len,original_haps)),'matches':matches,'input_hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [bam,fa]},'command':[str(s).replace(str(R)+'/','') for s in command]})
 print(name,matches,flush=True)
 (W/'checkpoint.json').write_text(json.dumps(profiles,indent=2)+'\n')
result={'stage':93,'profiles':profiles,'all_exact':all(all(p['matches'].values()) for p in profiles),'original_inputs_fed_to_native':False}
(R/'docs/event-window-trace-results.json').write_text(json.dumps(result,indent=2)+'\n')
