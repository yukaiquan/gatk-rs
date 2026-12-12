"""Raw synthetic BAM Caller differential, matching prepare_overlap_native.py deletion_A geometry."""
import argparse,hashlib,json,os,random,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for name in ('binary','jar','output'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument('--deletion-example',type=Path)
p.add_argument('--enable-deletion',action='store_true')
p.add_argument('--enable-joint',action='store_true')
a=p.parse_args();assert not a.enable_joint or a.enable_deletion, '--enable-joint requires --enable-deletion';out=a.output.resolve();out.mkdir(exist_ok=False);binary=a.binary.resolve();jar=a.jar.resolve()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
rng=random.Random(128019);genome=''.join(rng.choice('ACGT') for _ in range(2000));ref=out/'ref.fa';ref.write_text('>chr1\n'+'\n'.join(genome[i:i+60] for i in range(0,len(genome),60))+'\n');pysam.faidx(str(ref));(out/'ref.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:2000\tM5:'+hashlib.md5(genome.encode()).hexdigest()+'\n')
# Coordinates, lengths, allele fractions and MAPQ are the existing helper's
# deterministic deletion_A model, not output-derived data or hand-edited gVCF.
for sample,start in [('A',310),('B',360)]:
 header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':2000}],'RG':[{'ID':'r','SM':sample,'PL':'ILLUMINA'}]}
 with pysam.AlignmentFile(str(out/(sample+'.bam')),'wb',header=header) as bam:
  for offset in range(12):
   for allele in range(2):
    i=start+offset;locus=451;seq=genome[i:i+185];cigar=[(0,185)]
    if allele:
     if sample=='A':left=locus-i;seq=genome[i:locus]+genome[locus+1:i+185];cigar=[(0,left),(2,1),(0,184-left)]
     else:assert genome[locus]!='A';seq=seq[:locus-i]+'A'+seq[locus-i+1:]
    read=pysam.AlignedSegment();read.query_name=f'r{offset*2+allele:03}';read.flag=0;read.reference_id=0;read.reference_start=i;read.mapping_quality=40;read.cigartuples=cigar;read.query_sequence=seq;read.query_qualities=[40]*len(seq);read.set_tag('RG','r');bam.write(read)
 pysam.index(str(out/(sample+'.bam')))
r={'complete':False,'commands':{},'comparisons':{},'inputs':{p.name:sha(p) for p in out.iterdir() if p.is_file()},'jar_sha256':sha(jar),'binary_sha256':sha(binary),'source_helper':'native-gvcf-oracle/prepare_overlap_native.py at e40b385b; deletion_A geometry, raw BAM independently encoded with pysam'}
def save():(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) or (a.deletion_example and cmd[0]==str(a.deletion_example.resolve())) else {}));r['commands'][label]={'argv':cmd,'code':q.returncode,'stderr':q.stderr if q.returncode else None};(out/(label+'.log')).write_text(q.stdout+q.stderr);save();return q

def rows(path):return [line for line in path.read_text().splitlines() if not line.startswith('#')]
def compare(label,left,right):
 headers=[next(line for line in p.read_text().splitlines() if line.startswith('#CHROM')) for p in (left,right)];assert headers[0]==headers[1], 'sample/column header mismatch'
 x,y=rows(left),rows(right);difference=next(({'line':i+1,'Rust':u,'Broad':v} for i,(u,v) in enumerate(zip(x,y)) if u!=v),None)
 r['comparisons'][label]={'counts':[len(x),len(y)],'exact':x==y,'first_difference':difference,'sample_header_equal':True,'Rust':x,'Broad':y};save()
for sample in ('A','B'):
 common=['HaplotypeCaller','-R',str(ref),'-I',str(out/(sample+'.bam')),'-L','chr1:300-610','-ERC','GVCF','--create-output-variant-index','false']
 broad=out/(sample+'.Broad.g.vcf');q=run(sample+'-Broad',['java','-Xmx512m','-jar',str(jar),*common,'-O',str(broad)]);assert q.returncode==0
 rust=out/(sample+'.Rust.g.vcf');q=run(sample+'-Rust',[str(binary),*common,'-O',str(rust),'--rust-experimental','true']+(['--rust-single-deletion','true'] if sample=='A' and a.enable_deletion else []))
 if q.returncode:assert not rust.exists()
 else:compare(sample+'-Caller',rust,broad)
 if sample=='A' and a.deletion_example:
  dev=out/'A.development.g.vcf';q=run('A-development',[str(a.deletion_example.resolve()),str(ref),str(out/'A.bam'),'chr1:300-610',str(dev)])
  if q.returncode:assert not dev.exists()
  else:compare('A-development',dev,broad)
if a.enable_deletion:
 assert all(r['comparisons'].get(s+'-Caller',{}).get('exact',False) for s in ('A','B'))
 r['downstream']={}
 for order in ('AB','BA'):
  broad=out/(order+'.Broad.merged.g.vcf');final=out/(order+'.Broad.final.vcf');rust=out/(order+'.Rust.merged.g.vcf')
  java=['java','-Xmx512m','-jar',str(jar)]
  q=run(order+'-Broad-Combine',java+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(out/(sample+'.Broad.g.vcf'))] for sample in order],[])+['-O',str(broad),'--create-output-variant-index','false']);assert q.returncode==0
  q=run(order+'-Broad-Genotype',java+['GenotypeGVCFs','-R',str(ref),'-V',str(broad),'-O',str(final),'--create-output-variant-index','false']);assert q.returncode==0
  q=run(order+'-Rust-Combine',[str(binary),'CombineGVCFs','-R',str(ref)]+sum([['-V',str(out/(sample+'.Rust.g.vcf'))] for sample in order],[])+['-O',str(rust),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair']+(['--rust-single-deletion','true'] if a.enable_joint else []))
  r['downstream'][order]={'Broad_merged_rows':rows(broad),'Broad_final_rows':rows(final),'Rust_combine_code':q.returncode,'Rust_combine_error':q.stderr.strip(),'Rust_final_executed':False}
  if q.returncode:assert not rust.exists()
  else:compare(order+'-Combine',rust,broad)
  if a.enable_joint:
   assert q.returncode==0 and r['comparisons'][order+'-Combine']['exact']
   rust_final=out/(order+'.Rust.final.vcf')
   q=run(order+'-Rust-Genotype',[str(binary),'GenotypeGVCFs','-R',str(ref),'-V',str(rust),'-O',str(rust_final),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair','--rust-single-deletion','true'])
   assert q.returncode==0
   compare(order+'-Genotype',rust_final,final);assert r['comparisons'][order+'-Genotype']['exact']
   r['downstream'][order]['Rust_final_executed']=True

 # Without the new explicit joint selector, retain the previously recorded rejection.
 r['negative']={};original=r['commands']['A-Rust']['argv']
 for kind in ('default','old-snp-only','reference-only-conflict','bundle-conflict','broken-BAM','two-base-deletion','insertion','wrong-reference','existing-output','sidecar'):
  cmd=original.copy();target=out/('negative-'+kind+'.g.vcf');cmd[cmd.index('-O')+1]=str(target)
  if kind in ('default','old-snp-only'):
   flag='--rust-experimental' if kind=='default' else '--rust-single-deletion';i=cmd.index(flag);del cmd[i:i+2]
  elif kind=='reference-only-conflict':cmd+=['--rust-reference-only','true']
  elif kind=='bundle-conflict':i=cmd.index('--create-output-variant-index');del cmd[i:i+2];cmd+=['--rust-output-bundle','CSI']
  elif kind=='existing-output':target.write_text('preserve')
  elif kind=='sidecar':Path(str(target)+'.csi').write_text('preserve')
  elif kind=='wrong-reference':badref=out/'wrong.fa';badref.write_bytes(ref.read_bytes().replace(b'A',b'C',1));pysam.faidx(str(badref));(out/'wrong.dict').write_bytes((out/'ref.dict').read_bytes());cmd[cmd.index('-R')+1]=str(badref)
  else:
   bad=out/(kind+'.bam')
   if kind=='broken-BAM':bad.write_bytes((out/'A.bam').read_bytes()[:-8])
   else:
    with pysam.AlignmentFile(str(out/'A.bam')) as source,pysam.AlignmentFile(str(bad),'wb',header=source.header) as dst:
     for read in source:
      if any(op==2 for op,n in read.cigartuples):
       start=read.reference_start;left=451-start
       if kind=='two-base-deletion':seq=genome[start:451]+genome[453:start+185];cigar=[(0,left),(2,2),(0,183-left)]
       else:seq=genome[start:451]+'A'+genome[451:start+185];cigar=[(0,left),(1,1),(0,185-left)]
       read.query_sequence=seq;read.query_qualities=[40]*len(seq);read.cigartuples=cigar
      dst.write(read)
    pysam.index(str(bad))
   cmd[cmd.index('-I')+1]=str(bad)
  q=run('negative-'+kind,cmd);assert q.returncode!=0
  if kind=='existing-output':assert target.read_text()=='preserve'
  else:assert not target.exists()
  if kind=='sidecar':assert Path(str(target)+'.csi').read_text()=='preserve'
  r['negative'][kind]=q.stderr.strip();save()

if a.enable_joint:
 r['joint_negative']={}
 for stage in ('Combine','Genotype'):
  original=r['commands']['AB-Rust-'+stage]['argv']
  cases=['source','duplicate-source','bad-PL','bad-AD','late-record','wrong-reference','existing-output','sidecar','old-mode']
  cases+=['duplicate-sample','event-kind'] if stage=='Combine' else ['star-PL','star-AD','missing-star','wrong-span','wrong-contig','missing-value']
  for kind in cases:
   cmd=original.copy();target=out/(stage+'-negative-'+kind+('.g.vcf' if stage=='Combine' else '.vcf'));cmd[cmd.index('-O')+1]=str(target)
   if kind=='existing-output':target.write_text('preserve')
   elif kind=='sidecar':Path(str(target)+'.csi').write_text('preserve')
   elif kind=='wrong-reference':cmd[cmd.index('-R')+1]=str(out/'wrong.fa')
   elif kind=='old-mode':i=cmd.index('--rust-single-deletion');del cmd[i:i+2]
   else:
    source=Path(cmd[cmd.index('-V')+1]);lines=source.read_text().splitlines()
    if kind=='source':lines=[l.replace('gatk-rust-single-deletion-development','unknown').replace('gatk-rust-native-combine-deletion-overlap-dev-v1','unknown') for l in lines]
    elif kind=='duplicate-source':lines.insert(1,next(l for l in lines if l.startswith('##source=')))
    elif kind=='duplicate-sample':lines=[l.replace('FORMAT\tA','FORMAT\tB') if l.startswith('#CHROM') else l for l in lines]
    elif kind=='event-kind':lines=[l.replace('gatk-rust-single-deletion-development','gatk-rust-isolated-snp-development') for l in lines]
    elif kind=='late-record':lines[-1]=lines[-1].rsplit(':',1)[0]
    else:
     events=[i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>']
     ei=events[-1] if kind in ('star-PL','star-AD','missing-star','wrong-span','wrong-contig','missing-value') else events[0]
     f=lines[ei].split('\t');fmt=f[8].split(':');v=f[9].split(':')
     if kind=='missing-star':f[4]=f[4].replace(',*','')
     elif kind=='wrong-span':f[1]=str(int(f[1])+1)
     elif kind=='wrong-contig':f[0]='other'
     elif kind=='missing-value':f[5]='0'
     else:
      key='PL' if 'PL' in kind else 'AD';j=fmt.index(key);values=v[j].split(',');values[0]=str(int(values[0])+1);v[j]=','.join(values);f[9]=':'.join(v)
     lines[ei]='\t'.join(f)
    bad=out/(stage+'-'+kind+'.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd[cmd.index('-V')+1]=str(bad)
   q=run(stage+'-negative-'+kind,cmd);assert q.returncode!=0, (stage,kind)
   assert target.read_text()=='preserve' if kind=='existing-output' else not target.exists()
   if kind=='sidecar':assert Path(str(target)+'.csi').read_text()=='preserve'
   r['joint_negative'][stage+'-'+kind]=q.stderr.strip();save()
 r['full_plain_chain_exact']=True

assert all(sha(out/name)==digest for name,digest in r['inputs'].items())
r['complete']=True;r['CLI_callers_exact']=all(r['comparisons'].get(s+'-Caller',{}).get('exact',False) for s in ('A','B'));save();print(json.dumps({'commands':{k:v['code'] for k,v in r['commands'].items()},'comparisons':{k:{x:y for x,y in v.items() if x not in ('Rust','Broad')} for k,v in r['comparisons'].items()},'CLI_callers_exact':r['CLI_callers_exact']}))
