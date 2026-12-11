"""Cold independent BAM-to-VCF bounded remote-reference cohort differential."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('case','geometry','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
sizes=p.add_mutually_exclusive_group();sizes.add_argument("--five-sample",action="store_true");sizes.add_argument("--eight-sample",action="store_true");sizes.add_argument("--sample-count",type=int,choices=range(6,17));p.add_argument("--record-blocker",action="store_true");p.add_argument("--combine-only",action="store_true");p.add_argument("--weak-evidence",action="store_true",help="six-sample diagnostic only: two low-depth Q20/Q25 ALT tracks")
p.add_argument("--weak-high-quality",action="store_true",help="diagnostic Q40 imbalanced ALT support, six/twelve samples")
p.add_argument("--weak-single-contributor",action="store_true",help="Q40 12 REF/2 ALT at left SNP only; original strong right SNP")
p.add_argument("--multi-contributor-joint",action="store_true",help="validated six/twelve Q40 same-ALT full-chain experiment")
p.add_argument("--both-sites-multiple",action="store_true",help="disjoint same-ALT contributor sets at both distant SNPs")
p.add_argument("--fast-callers",action="store_true",help="development only: compute each engine/sample Caller once inside this new output directory; final acceptance still requires cold mode")
a=p.parse_args()
if a.fast_callers and (not a.multi_contributor_joint or a.sample_count not in (6,12) or a.record_blocker or a.combine_only):p.error("fast-callers requires six/twelve full-chain multi-contributor mode")
if a.both_sites_multiple and (not a.multi_contributor_joint or a.sample_count not in (6,12)):p.error("both-sites-multiple requires six/twelve multi-contributor-joint mode")
if a.multi_contributor_joint and (not a.weak_high_quality or a.combine_only or a.record_blocker):p.error("multi joint requires weak-high-quality full-chain mode")
if a.weak_single_contributor and (a.weak_evidence or a.weak_high_quality or a.sample_count not in (6,12) or a.combine_only):p.error("single weak contributor requires six/twelve samples without other weak modes")
if a.weak_high_quality and (a.weak_evidence or a.sample_count not in (6,12) or not (a.record_blocker or a.combine_only or a.multi_contributor_joint)):p.error("high-quality weak mode requires six/twelve diagnostic or combine-only samples")
if a.weak_evidence and (a.sample_count != 6 or not a.record_blocker or a.combine_only):p.error("weak evidence requires --sample-count 6 --record-blocker")
if a.sample_count and a.sample_count > 12 and not a.record_blocker:p.error("counts above 12 require diagnostic mode")
case=a.case.resolve();geom=a.geometry.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);start=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((case/'results.json').read_text());assert lock['complete'];ref=geom/'ref.fa';assert sha(ref)==lock['inputs']['reference'];assert sha(jar)==lock['inputs']['jar']
for n in ('A','B','C'):assert sha(case/(n+'.bam'))==lock['inputs'][n+'.bam']
bams={n:case/(n+'.bam') for n in ('A','B','C')}
if a.five_sample or a.eight_sample or a.sample_count:
 with pysam.AlignmentFile(str(case/'A.bam')) as src,pysam.FastaFile(str(ref)) as fa:
  header=src.header.to_dict();original_reads=list(src)
  added=[('D','both'),('E','right')]+([('F','left'),('G','both'),('H','right')] if a.eight_sample else [])
  if a.sample_count:added=[(f'synthetic{i:02d}',('both','right','left')[(i-3)%3]) for i in range(3,a.sample_count)]
  if a.weak_evidence:added=[('synthetic03','both'),('synthetic04','both'),('synthetic05','both')]
  if a.weak_high_quality:added=[(n,'both' if i<2 else c) for i,(n,c) in enumerate(added)]
  for name,coverage in added:
   weak_quality=({'synthetic03':20,'synthetic04':25}.get(name) if a.weak_evidence else None);local_count=0;alt_count=0;weak_limit=({'synthetic03':14,'synthetic04':18}.get(name) if a.weak_high_quality else None)
   reads=original_reads
   right_event=a.both_sites_multiple and name=='synthetic04'
   if right_event:
    with pysam.AlignmentFile(str(case/'B.bam')) as right_src:reads=list(right_src)
    weak_limit=14
   header['RG']=[{'ID':name,'SM':name,'PL':'ILLUMINA'}];path=out/(name+'.bam')
   with pysam.AlignmentFile(str(path),'wb',header=header) as dst:
    for old in reads:
     # Existing locked clusters are disjoint; select the right cluster by their midpoint.
     sites=lock['sites'];midpoint=sum(sites)//2
     local=old.reference_end<midpoint
     event_local=(not local) if right_event else local
     if weak_quality is not None and local:
      local_count+=1
      if local_count>6:continue
     if weak_limit is not None and event_local:
      local_count+=1
      if local_count>weak_limit:continue
     if coverage=='right' and old.reference_end<midpoint:continue
     if coverage=='left' and old.reference_start>midpoint:continue
     x=pysam.AlignedSegment(dst.header);x.query_name=name+'_'+old.query_name;x.flag=old.flag;x.reference_id=old.reference_id;x.reference_start=old.reference_start;x.mapping_quality=old.mapping_quality;x.cigartuples=old.cigartuples;x.query_sequence=(old.query_sequence if weak_quality is not None and local else fa.fetch(fa.references[x.reference_id],x.reference_start,x.reference_start+old.query_length));x.query_qualities=([weak_quality]*old.query_length if weak_quality is not None and local else old.query_qualities);x.set_tag('RG',name)
     if weak_limit is not None and event_local:
      if old.query_sequence!=x.query_sequence and alt_count<2:x.query_sequence=old.query_sequence;alt_count+=1
      x.query_qualities=old.query_qualities
     dst.write(x)
   pysam.index(str(path));bams[name]=path;lock['inputs'][name+'.bam']=sha(path)
if a.weak_single_contributor:
 # Replace only the first locked contributor BAM, never its gVCF or source label.
 with pysam.AlignmentFile(str(case/'A.bam')) as src,pysam.FastaFile(str(ref)) as fa:
  path=out/'A.weak.bam';local_count=0;alt_count=0;midpoint=sum(lock['sites'])//2
  with pysam.AlignmentFile(str(path),'wb',header=src.header) as dst:
   for old in src:
    local=old.reference_end<midpoint
    if local:
     local_count+=1
     if local_count>14:continue
    x=pysam.AlignedSegment(dst.header);x.query_name=old.query_name;x.flag=old.flag;x.reference_id=old.reference_id;x.reference_start=old.reference_start;x.mapping_quality=old.mapping_quality;x.cigartuples=old.cigartuples
    x.query_sequence=fa.fetch(fa.references[x.reference_id],x.reference_start,x.reference_start+old.query_length)
    if local and old.query_sequence!=x.query_sequence and alt_count<2:x.query_sequence=old.query_sequence;alt_count+=1
    x.query_qualities=old.query_qualities;x.set_tag('RG',old.get_tag('RG'));dst.write(x)
  assert alt_count==2;pysam.index(str(path));bams['A']=path;lock['inputs']['original-A.bam']=lock['inputs']['A.bam'];lock['inputs']['A.bam']=sha(path)
orders=[tuple('ABCDEFGH'),tuple('HCFAGBED')] if a.eight_sample else [('A','B','C','D','E'),('E','C','B','D','A')] if a.five_sample else [('A','B','C'),('C','B','A')]
if a.sample_count:
 names=tuple(bams);orders=[names,names[1::2][::-1]+names[::2]]
 reference_only={}
 with pysam.FastaFile(str(ref)) as fa:
  for name,path in bams.items():
   with pysam.AlignmentFile(str(path)) as src:
    observed=list(src);assert observed and all(x.cigartuples==[(0,x.query_length)] for x in observed)
    reference_only[name]=all(x.query_sequence==fa.fetch(src.get_reference_name(x.reference_id),x.reference_start,x.reference_end) for x in observed)
first='-'.join(orders[0])
diagnostic=a.record_blocker
r={'complete':False,'acceptance_complete':False,'sample_count':len(orders[0]),'combine_only':a.combine_only,'weak_evidence':a.weak_evidence,'weak_high_quality':a.weak_high_quality,'weak_single_contributor':a.weak_single_contributor,'both_sites_multiple':a.both_sites_multiple,'fast_callers':a.fast_callers,'caller_cache':{},'startup_counts':{},'oracle':{},'blockers':{},'inputs':lock['inputs'],'binary':sha(binary),'commands':{},'runs':{},'comparisons':{}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 engine='Rust' if cmd[0]==str(binary) else 'Broad';stage=next((x for x in ('HaplotypeCaller','CombineGVCFs','GenotypeGVCFs') if x in cmd),'other');key=engine+'-'+stage;r['startup_counts'][key]=r['startup_counts'].get(key,0)+1
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][label]=cmd;r['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(out/(label+'.log')).write_text(q.stdout+q.stderr);save()
 if q.returncode:assert not Path(cmd[cmd.index('-O')+1]).exists()
 return q
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def compare(label,x,y):
 a,b=rows(x),rows(y);r['comparisons'][label]={'equal':a==b,'counts':[len(a),len(b)],'Rust':a,'Broad':b,'first_difference':next(({'row':i+1,'Rust':u,'Broad':v} for i,(u,v) in enumerate(zip(a,b)) if u!=v),None)};save()
 if a!=b and diagnostic:return False
 assert a==b
 with pysam.VariantFile(str(x)) as vx,pysam.VariantFile(str(y)) as vy:assert list(vx.header.samples)==list(vy.header.samples);assert len(list(vx))==len(a)
 return True
def caller_path(tag,sample,impl):
 return out/((first if a.fast_callers else tag)+'.'+sample+'.'+impl+'.g.vcf')
def caller_command(impl,prefix,sample,dest):
 cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(bams[sample]),'-L','admissionSynthetic:400-1750','-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]
 if impl=='Rust':cmd+=['--rust-experimental','true']+(['--rust-reference-only','true'] if (reference_only[sample] if a.sample_count else sample not in ('A','B')) else [])
 return cmd
def verify_callers():
 if a.fast_callers:
  for path,entry in r['caller_cache'].items():
   assert sha(Path(path))==entry['sha256'],('Caller changed',path)
  r['caller_cache_verified']=True;save()
if a.fast_callers:
 for impl,prefix in [('Broad',['java','-Xmx512m','-jar',str(jar)]),('Rust',[str(binary)])]:
  for sample in orders[0]:
   dest=caller_path(first,sample,impl);cmd=caller_command(impl,prefix,sample,dest);q=run(first+'-'+sample+'-'+impl+'-Caller',cmd);assert q.returncode==0
   with pysam.VariantFile(str(dest)) as v:assert list(v.header.samples)==[sample]
   r['caller_cache'][str(dest)]={'engine':impl,'sample':sample,'sha256':sha(dest),'command':cmd};dest.chmod(0o444);save()
 for sample in orders[0]:compare(first+'-'+sample+'-Caller',caller_path(first,sample,'Rust'),caller_path(first,sample,'Broad'))
 verify_callers()
for order in orders:
 tag='-'.join(order)
 for impl,prefix in [('Broad',['java','-Xmx512m','-jar',str(jar)]),('Rust',[str(binary)])]:
  blocked_callers=[]
  for sample in order:
   dest=caller_path(tag,sample,impl);cmd=caller_command(impl,prefix,sample,dest)
   if a.fast_callers:
    assert cmd==r['caller_cache'][str(dest)]['command'];verify_callers();continue
   code=run(tag+'-'+sample+'-'+impl+'-Caller',cmd).returncode
   if code:
    assert a.record_blocker and impl=='Rust';blocked_callers.append(sample);r['blockers'][tag+'-'+sample]={'stage':'Caller','error':r['runs'][tag+'-'+sample+'-'+impl+'-Caller']['error']};save()
  for sample in order:
   if impl=='Rust' and sample not in blocked_callers:
    if not compare(tag+'-'+sample+'-Caller',caller_path(tag,sample,'Rust'),caller_path(tag,sample,'Broad')):
     blocked_callers.append(sample);r['blockers'][tag+'-'+sample]={'stage':'Caller','difference':r['comparisons'][tag+'-'+sample+'-Caller']['first_difference']};save()
  if blocked_callers:continue
  merged=out/(tag+'.'+impl+'.g.vcf');extra=['--rust-experimental','true']+(['--rust-cohort-size',str(len(order))] if a.five_sample or a.eight_sample or a.sample_count else ['--rust-three-sample','true'])+['--rust-input-mode','rust-pair'] if impl=='Rust' else []
  cmd=prefix+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(caller_path(tag,s,impl))] for s in order],[])+['-O',str(merged),'--create-output-variant-index','false']+extra
  code=run(tag+'-'+impl+'-Combine',cmd).returncode
  if code:
   assert a.record_blocker and impl=='Rust';r['blockers'][tag]={'stage':'Combine','error':r['runs'][tag+'-Rust-Combine']['error']};save();continue
  if impl=='Rust':
   if not compare(tag+'-Combine',merged,out/(tag+'.Broad.g.vcf')):
    r['blockers'][tag]={'stage':'Combine','difference':r['comparisons'][tag+'-Combine']['first_difference']};save();continue
  else:r['oracle'][tag]={'merged_rows':rows(merged)};save()
  if a.combine_only:continue
  cmd=prefix+['GenotypeGVCFs','-R',str(ref),'-V',str(merged),'-O',str(out/(tag+'.'+impl+'.vcf')),'--create-output-variant-index','false']+extra
  code=run(tag+'-'+impl+'-Genotype',cmd).returncode
  if code:
   assert a.record_blocker and impl=='Rust';r['blockers'][tag]={'stage':'Genotype','error':r['runs'][tag+'-Rust-Genotype']['error']};save()
  elif impl=='Broad':
   final=out/(tag+'.Broad.vcf');r['oracle'][tag]['final_rows']=rows(final)
   with pysam.VariantFile(str(final)) as v:r['oracle'][tag]['samples']=list(v.header.samples)
   save()
 verify_callers()
 if a.combine_only:continue
 if a.record_blocker and not (out/(tag+'.Rust.vcf')).exists():continue
 compare(tag+'-Genotype',out/(tag+'.Rust.vcf'),out/(tag+'.Broad.vcf'))
 if a.sample_count:continue
 with pysam.VariantFile(str(out/(tag+'.Rust.vcf'))) as v:
  records=list(v);assert len(records)==2;assert records[0].samples['C']['GT']==(0,0) and records[1].samples['C']['GT']==(None,None);assert records[0].info['AN']==(12 if a.eight_sample else 8 if a.five_sample else 6) and records[1].info['AN']==(12 if a.eight_sample else 8 if a.five_sample else 4)
if a.record_blocker:
 r['complete']=True;save();print(json.dumps(r['runs'],indent=2));raise SystemExit(0)
if a.combine_only:
 r['negative']={}
 sample_names=orders[0]
 ref_names=[n for n in sample_names if (reference_only[n] if a.sample_count else n not in ('A','B'))]
 first_ref=ref_names[0];last_ref=ref_names[-1]
 base=r['commands'][first+'-Rust-Combine']
 for label in ('duplicate-sample','missing-source','wrong-source','late-END','wrong-REF','truncated-PL','nonflat-zero','duplicated-coverage','wrong-count','missing-mode','compressed-output','bundle','existing-output') + (('different-ALT','multiallelic','unsupported-count') if a.weak_high_quality else ()):
  cmd=base.copy();dest=out/(label+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest)
  source=out/(first+'.A.Rust.g.vcf');text=source.read_text()
  if label=='duplicate-sample':cmd[cmd.index(str(out/(first+'.'+ref_names[1]+'.Rust.g.vcf')))]=str(out/(first+'.'+first_ref+'.Rust.g.vcf'))
  elif label=='unsupported-count':
   cmd[cmd.index('--rust-cohort-size')+1]='5';j=cmd.index('-V');del cmd[j:j+2]
  elif label=='wrong-count':cmd[cmd.index('--rust-cohort-size')+1]='5'
  elif label=='missing-mode':j=cmd.index('--rust-input-mode');del cmd[j:j+2]
  elif label=='compressed-output':dest=out/(label+'.g.vcf.gz');cmd[cmd.index('-O')+1]=str(dest)
  elif label=='bundle':j=cmd.index('--create-output-variant-index');del cmd[j:j+2];cmd+=['--rust-output-bundle','CSI']
  elif label=='existing-output':dest=out/(first+'.Rust.g.vcf');cmd[cmd.index('-O')+1]=str(dest);before=sha(dest)
  else:
   if label in ('duplicated-coverage','nonflat-zero'):
    source=out/(first+'.'+last_ref+'.Rust.g.vcf');text=source.read_text()
   if label=='duplicated-coverage':text=(out/(first+'.'+first_ref+'.Rust.g.vcf')).read_text().replace('\t'+first_ref+'\n','\t'+last_ref+'\n').replace(':0,0,0',':0,0,1',1)
   elif label=='missing-source':text='\n'.join(l for l in text.splitlines() if not l.startswith('##source='))+'\n'
   elif label=='wrong-source':text=text.replace('gatk-rust-snp-remote-reference-development-v1','gatk-rust-unknown-development')
   else:
    lines=text.splitlines();i=len(lines)-1 if label=='late-END' else next(i for i,l in enumerate(lines) if not l.startswith('#') and (label=='nonflat-zero' or l.split('\t')[4]!='<NON_REF>'));c=lines[i].split('\t')
    if label=='late-END':c[7]='END='+str(int(c[1])-1)
    elif label=='different-ALT':c[4]=next(b for b in 'ACGT' if b not in (c[3],c[4].split(',')[0]))+',<NON_REF>'
    elif label=='multiallelic':c[4]='C,G,<NON_REF>'
    elif label=='wrong-REF':c[3]=next(b for b in 'ACGT' if b!=c[3])
    else:
     keys=c[8].split(':');v=c[9].split(':');j=keys.index('PL');v[j]='0,0,1' if label=='nonflat-zero' else ','.join(v[j].split(',')[:-1]);c[9]=':'.join(v)
    lines[i]='\t'.join(c);text='\n'.join(lines)+'\n'
   bad=out/(label+'.input.g.vcf');bad.write_text(text);cmd[cmd.index(str(source))]=str(bad)
  if label=='existing-output':
   q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode and sha(dest)==before
  else:q=run(label,cmd);assert q.returncode and not dest.exists()
  r['negative'][label]=q.stderr.strip();save()
 if a.weak_high_quality:
  cmd=[str(binary),'GenotypeGVCFs','-R',str(ref),'-V',str(out/(first+'.Rust.g.vcf')),'-O',str(out/'multi-genotype.vcf'),'--create-output-variant-index','false','--rust-experimental','true','--rust-cohort-size',str(len(sample_names)),'--rust-input-mode','rust-pair'];q=run('multi-genotype',cmd);assert q.returncode;r['negative']['multi-genotype']=q.stderr.strip()
 # Out-of-budget Genotype remains explicitly closed.
 cmd=[str(binary),'GenotypeGVCFs','-R',str(ref),'-V',str(out/(first+'.Rust.g.vcf')),'-O',str(out/'unsupported-genotype.vcf'),'--create-output-variant-index','false','--rust-experimental','true','--rust-cohort-size','13','--rust-input-mode','rust-pair'];q=run('unsupported-genotype',cmd);assert q.returncode;r['negative']['unsupported-genotype']=q.stderr.strip()
 r['complete']=True;r['acceptance_complete']=True;save();raise SystemExit(0)
r['negative']={};original=(out/(first+'.Rust.g.vcf')).read_text()
for label in ('missing-source','wrong-source','duplicate-sample','late-END','wrong-REF','truncated-PL','zero-PL-nonflat','phase-field'):
 lines=original.splitlines();idx=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
 if label=='missing-source':lines=[l for l in lines if not l.startswith('##source=')]
 elif label=='wrong-source':lines=[l.replace('native-combine-remote-reference-dev-v1','native-combine-separated-dev').replace('native-combine-remote-multicontributor-dev-v1','native-combine-separated-dev') for l in lines]
 elif label=='duplicate-sample':lines=[l.rsplit('\t',1)[0]+'\tB' if l.startswith('#CHROM') else l for l in lines]
 else:
  i=len(lines)-1 if label=='late-END' else idx
  if label=='zero-PL-nonflat':i=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>' and any(s.endswith(':0:0:0:0,0,0,0,0,0') for s in l.split('\t')[9:]))
  c=lines[i].split('\t')
  if label=='late-END':c[7]='END='+str(int(c[1])-1)
  elif label=='wrong-REF':c[3]=next(b for b in 'ACGT' if b!=c[3])
  elif label=='phase-field':c[8]+=':PS';c[9]+=':'+c[1]
  else:
   keys=c[8].split(':');col=next(j for j in range(9,len(c)) if c[j].endswith(':0:0:0:0,0,0,0,0,0')) if label=='zero-PL-nonflat' else 9;v=c[col].split(':');j=keys.index('PL');v[j]='0,0,1,0,0,0' if label=='zero-PL-nonflat' else ','.join(v[j].split(',')[:-1]);c[col]=':'.join(v)
  lines[i]='\t'.join(c)
 bad=out/(label+'.input.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd=r['commands'][first+'-Rust-Genotype'].copy();cmd[cmd.index('-V')+1]=str(bad);dest=out/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest);q=run(label,cmd);assert q.returncode!=0 and not dest.exists();r['negative'][label]=q.stderr.strip()
for label,pair in [('same-contributor',(9,10)),('wrong-uncovered-sample',(9,11))]:
 lines=original.splitlines();indices=[i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>'];i=indices[1];c=lines[i].split('\t');u,v=pair;c[u],c[v]=c[v],c[u];lines[i]='\t'.join(c);bad=out/(label+'.input.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd=r['commands'][first+'-Rust-Genotype'].copy();cmd[cmd.index('-V')+1]=str(bad);dest=out/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest);q=run(label,cmd);assert q.returncode!=0 and not dest.exists();r['negative'][label]=q.stderr.strip()
if a.five_sample or a.eight_sample:
 # Keep per-site totals unchanged while making the same reference sample uncovered twice.
 lines=original.splitlines();indices=[i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>'];head=next(l for l in lines if l.startswith('#CHROM')).split('\t');i=indices[1];c=lines[i].split('\t');u,v=head.index('C'),head.index('E');c[u],c[v]=c[v],c[u];lines[i]='\t'.join(c);bad=out/'same-zero-track.input.g.vcf';bad.write_text('\n'.join(lines)+'\n');cmd=r['commands'][first+'-Rust-Genotype'].copy();cmd[cmd.index('-V')+1]=str(bad);dest=out/'same-zero-track.vcf';cmd[cmd.index('-O')+1]=str(dest);q=run('same-zero-track',cmd);assert q.returncode!=0 and not dest.exists();r['negative']['same-zero-track']=q.stderr.strip()
 # Malformed reference likelihood: duplicating coverage alone is now valid Combine input.
 source=out/(first+'.C.Rust.g.vcf');bad=out/'duplicate-coverage.input.g.vcf';bad.write_text(source.read_text().replace('\tC\n','\tE\n').replace(':0,0,0',':0,0,1',1));cmd=r['commands'][first+'-Rust-Combine'].copy();cmd[cmd.index(str(out/(first+'.E.Rust.g.vcf')))]=str(bad);dest=out/'duplicate-coverage.g.vcf';cmd[cmd.index('-O')+1]=str(dest);q=run('duplicate-coverage',cmd);assert q.returncode!=0 and not dest.exists();r['negative']['duplicate-coverage']=q.stderr.strip()
if a.sample_count and (not a.multi_contributor_joint or a.sample_count == 12):
 # Derive a contradiction from actual zero-depth columns, without sample-name rules.
 lines=original.splitlines();indices=[i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>'];left=lines[indices[0]].split('\t');right=lines[indices[1]].split('\t');dp=left[8].split(':').index('DP');u=next(i for i in range(9,len(left)) if left[i].split(':')[dp]=='0');v=next(i for i in range(9,len(right)) if right[i].split(':')[dp]=='0');assert u!=v;right[u],right[v]=right[v],right[u];lines[indices[1]]='\t'.join(right);bad=out/'same-zero-track.input.g.vcf';bad.write_text('\n'.join(lines)+'\n');cmd=r['commands'][first+'-Rust-Genotype'].copy();cmd[cmd.index('-V')+1]=str(bad);dest=out/'same-zero-track.vcf';cmd[cmd.index('-O')+1]=str(dest);q=run('same-zero-track',cmd);assert q.returncode and not dest.exists();r['negative']['same-zero-track']=q.stderr.strip()
 for label in ('wrong-count','above-budget','compressed-output','bundle'):
  cmd=r['commands'][first+'-Rust-Genotype'].copy();dest=out/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest)
  if label in ('wrong-count','above-budget'):cmd[cmd.index('--rust-cohort-size')+1]=str(13 if label=='above-budget' else a.sample_count-1)
  elif label=='compressed-output':dest=out/(label+'.vcf.gz');cmd[cmd.index('-O')+1]=str(dest)
  else:
   i=cmd.index('--create-output-variant-index');del cmd[i:i+2];cmd+=['--rust-output-bundle','CSI']
  q=run(label,cmd);assert q.returncode and not dest.exists();r['negative'][label]=q.stderr.strip()
for label,flag in [('missing-mode','--rust-cohort-size' if a.five_sample or a.eight_sample or a.sample_count else '--rust-three-sample'),('missing-experimental','--rust-experimental')]:
 cmd=r['commands'][first+'-Rust-Genotype'].copy();i=cmd.index(flag);del cmd[i:i+2];dest=out/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest);q=run(label,cmd);assert q.returncode!=0 and not dest.exists();r['negative'][label]=q.stderr.strip()
cmd=r['commands'][first+'-Rust-Genotype'];target=Path(cmd[cmd.index('-O')+1]);before=sha(target);q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode!=0 and sha(target)==before;r['negative']['existing-output']=q.stderr.strip()
verify_callers()
r['complete']=True;r['acceptance_complete']=True;save();print(json.dumps({'comparisons':{k:{x:y for x,y in v.items() if x not in ('Rust','Broad')} for k,v in r['comparisons'].items()},'seconds':r['seconds']}))
