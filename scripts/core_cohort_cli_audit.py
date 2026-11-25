#!/usr/bin/env python3
"""Independent bounded cohort CLIs against frozen full original records; no Java/BAM/caller."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';F=R/'tests/work/cohort-native';V=R/'tests/work/cohort-native-final';oracle=json.loads((V/'verification.json').read_text());prepared=json.loads((F/'prepared.json').read_text());checks=[];guards=[];hashes={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(c):return subprocess.run(list(map(str,c)),capture_output=True,text=True,timeout=30,env={'PATH':''})
def merge(d,inputs,out,n):return [B,'CombineGVCFs','--rust-experimental','true','--rust-cohort-size',str(n),'-R',d/'ref.fa',*[x for p in inputs for x in ['-V',p]],'-O',out,'--create-output-variant-index','false']
def genotype(d,source,out,n):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-cohort-size',str(n),'-R',d/'ref.fa','-V',source,'-O',out,'--create-output-variant-index','false']
for case in oracle['cases']:
 name=case['case'];d=F/name;names=case['samples'];n=len(names);assert n in [4,5]
 for filename in ['ref.fa','original.g.vcf','original.vcf']+[s+'.g.vcf' for s in names]:
  h=sha(d/filename);assert h==prepared[name]['hashes'][filename]==case['hashes'][filename];hashes[str(d/filename)]=h
 for c in case['results']:
  key=c['order'];inputs=[d/(s+'.g.vcf') for s in key];out=O/(name+'-'+key);out.mkdir();m=out/'merged.g.vcf';q=run(merge(d,inputs,m,n));assert q.returncode==0,q.stderr;assert rows(m)==c['intermediate_rows'];assert '##source=gatk-rust-native-combine-dev' in m.read_text() and 'ID=CombineGVCFs,' not in m.read_text()
  original=V/name/(key+'.original.g.vcf');assert rows(original)==c['intermediate_rows'];hashes[str(original)]=sha(original)
  results=[]
  for producer,source in [('original',original),('rust',m)]:
   final=out/(producer+'.vcf');q=run(genotype(d,source,final,n));assert q.returncode==0,q.stderr;assert rows(final)==c['final_rows'];assert next(l for l in final.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]==names
   results.append({'producer':producer,'input_sha256':sha(source),'final_rows':rows(final)})
   before=final.read_bytes();q=run(genotype(d,source,final,n));assert q.returncode!=0 and final.read_bytes()==before;guards.append(name+key+producer+'-overwrite')
  checks.append({'case':name,'order':key,'samples':names,'merged_rows':rows(m),'genotype':results})
  before=m.read_bytes();q=run(merge(d,inputs,m,n));assert q.returncode!=0 and m.read_bytes()==before;guards.append(name+key+'-merge-overwrite')
d=F/'five_dual';inputs=[d/(s+'.g.vcf') for s in 'ABCDE'];source=O/'five_dual-ABCDE/merged.g.vcf'
def reject(name,c,out):
 q=run(c);assert q.returncode!=0 and not out.exists(),(name,q.stderr);guards.append({'case':name,'error':q.stderr.strip()})
for n in [2,3,6]:
 for tool in ['merge','genotype']:
  out=O/f'{tool}-size{n}.vcf';reject(tool+str(n),merge(d,inputs,out,n) if tool=='merge' else genotype(d,source,out,n),out)
for label,paths in [('few',inputs[:3]),('six',inputs+[inputs[0]]),('duplicate',inputs[:4]+[inputs[0]])]:
 out=O/(label+'.g.vcf');reject(label,merge(d,paths,out,5),out)
for tool in ['merge','genotype']:
 for name,extra in [('three',['--rust-three-sample','true']),('CSI',['--rust-index-format','CSI']),('pair',['--rust-input-mode','rust-pair']),('duplicate-option',['--rust-cohort-size','5'])]:
  out=O/(tool+'-'+name+'.vcf');c=merge(d,inputs,out,5) if tool=='merge' else genotype(d,source,out,5);reject(tool+name,c+extra,out)
text=source.read_text();ls=text.splitlines();head=[l for l in ls if l.startswith('#')];data=[l for l in ls if not l.startswith('#')];site=next(i for i,l in enumerate(data) if ',<NON_REF>' in l)
mut={'late':text+'broken\n','header':text.replace('#CHROM','##unknown=x\n#CHROM'),'provenance':text.replace('ID=HaplotypeCaller_E,','ID=HaplotypeCaller_Z,'),'duplicate_sample':text.replace('\tD\tE\n','\tD\tD\n'),'sample_order':text.replace('\tD\tE\n','\tE\tD\n'),'gap':'\n'.join(head+data[:1]+data[2:])+'\n'}
for name,col,key,val in [('missing_DP',13,'DP','.'),('PL_width',9,'PL','0,1,2'),('AD_alignment',9,'AD','0,24,0'),('typed_GT',13,'GT','0/0')]:
 lines=data.copy();f=lines[site].split('\t');v=f[col].split(':');v[f[8].split(':').index(key)]=val;f[col]=':'.join(v);lines[site]='\t'.join(f);mut[name]='\n'.join(head+lines)+'\n'
f=data[site].split('\t');mut['short_format_columns']='\n'.join(head+data[:site]+['\t'.join(f[:-1])]+data[site+1:])+'\n'
for name,value in mut.items():
 folder=O/name;folder.mkdir();s=folder/'input.g.vcf';s.write_text(value);out=folder/'new.vcf';reject(name,genotype(d,s,out,5),out);assert set(folder.iterdir())=={s}
for tool in ['merge','genotype']:
 for suffix in ['.tbi','.csi','.idx']:
  out=O/(tool+suffix+'.g.vcf' if tool=='merge' else tool+suffix+'.vcf');side=Path(str(out)+suffix);side.write_text('keep');reject(tool+suffix,merge(d,inputs,out,5) if tool=='merge' else genotype(d,source,out,5),out);assert side.read_text()=='keep'
 out=O/(tool+'-race.g.vcf' if tool=='merge' else tool+'-race.vcf');c=merge(d,inputs,out,5) if tool=='merge' else genotype(d,source,out,5);jobs=[subprocess.Popen(list(map(str,c)),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
 for q in jobs:q.communicate(timeout=30)
 assert sorted(q.returncode for q in jobs)==[0,2];expected=next(x for x in checks if x['case']=='five_dual' and x['order']=='ABCDE');assert rows(out)==(expected['merged_rows'] if tool=='merge' else expected['genotype'][0]['final_rows']);guards.append(tool+'-race')
for name,transform in [('merge_late',lambda s:s+'broken\n'),('merge_columns',lambda s:'\n'.join(l if l.startswith('#') else '\t'.join(l.split('\t')[:-1]) for l in s.splitlines())+'\n')]:
 folder=O/name;folder.mkdir();src=folder/'input.g.vcf';src.write_text(transform(inputs[-1].read_text()));out=folder/'new.g.vcf';reject(name,merge(d,inputs[:-1]+[src],out,5),out);assert set(folder.iterdir())=={src}
out=O/'five-as-four.vcf';reject('five-as-four',genotype(d,source,out,4),out)
out=O/'four-as-five.vcf';fd=F/'four_single';reject('four-as-five',genotype(fd,fd/'original.g.vcf',out,5),out)
assert hashes=={p:sha(Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'input_hashes':hashes,'oracle_sha256':sha(V/'verification.json'),'independent_genotype':True,'new_Java_BAM_caller':False},indent=2)+'\n');print('PASS',len(checks),'merges;',sum(len(c['genotype']) for c in checks),'direct final comparisons;',len(guards),'guards')
