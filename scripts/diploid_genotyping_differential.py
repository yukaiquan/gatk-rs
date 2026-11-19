#!/usr/bin/env python3
"""Original max marginalization, diploid GL, HTSJDK PL and bounded GT assignment."""
import hashlib,json,math,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/diploid-genotype';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['DiploidGenotypeProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','LikelihoodPostprocessProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')}
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
oracle=java('tools.walkers.genotyper.DiploidGenotypeProbe');binary=bins['diploid_genotype']
def row(groups,m):return ','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) or '.' for r in m)
profiles=[]
for delta in [0.,1e-12,.05,.1,.25,.301,.5,1.,3.,7.99995,8.,10.,1e8]:
 for d in [math.nextafter(delta,0),delta,math.nextafter(delta,math.inf)]:
  if d>1e8:continue
  for n in [1,2,16,128]:
   profiles.extend([row([0,1],[[-d]*n,[0.]*n]),row([0,1],[[0.]*n,[-d]*n])])
profiles.extend([row([0,1],[[],[]]),row([0,1],[[-math.inf,-1.],[-1.,-math.inf]]),row([0,1],[[-math.inf],[-1.]]),row([0,1],[[0.]*128,[-1e8]*128]),row([0,0,1],[[-1.,-3.],[-2.,-1.],[-1.,-1.]])])
rng=random.Random(470074)
for _ in range(600):
 h=rng.randrange(2,20);n=rng.randrange(1,60);groups=[0,1]+[rng.randrange(2) for _ in range(h-2)];rng.shuffle(groups)
 m=[[-rng.random()*30 for _ in range(n)] for _ in groups];profiles.append(row(groups,m))
profiles.append(row([i%2 for i in range(256)],[[-float(i%13)]*16 for i in range(256)]))
maxerr=0.;choices={}
def compare(actual,expected):
 global maxerr
 a=actual.split('\t');b=expected.split('\t');assert len(a)==len(b)==4,(a,b)
 # Require exact max-marginalized allele likelihoods, PLs and GT.
 parse=lambda s:[[] if r=='.' else list(map(float,r.split(','))) for r in s.split(';')]
 assert parse(a[0])==parse(b[0]),(a,b)
 assert a[2:]==b[2:],(a,b)
 for x,y in zip(map(float,a[1].split(',')),map(float,b[1].split(','))):
  if x==y:continue
  assert math.isfinite(x) and math.isfinite(y) and abs(x-y)<=1e-9,(a,b)
  maxerr=max(maxerr,abs(x-y))
 choices[a[3]]=choices.get(a[3],0)+1
for offset in range(0,len(profiles),150):
 data='\n'.join(profiles[offset:offset+150])+'\n';native=run([binary],data).splitlines();original=run(oracle,data).splitlines();assert len(native)==len(original)
 for a,b in zip(native,original):compare(a,b)
# Independent original graph + original events + original EXACT PairHMM -> genotype.
ref='AACGTTGCACTGATCGATGCTACGA';alts=[ref[:11]+'A'+ref[12:],ref[:11]+'AA'+ref[11:],ref[:11]+ref[12:]]
heads=[f'7\t{ref}\t{a},{a}\t0' for a in alts]
graphs=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\n'.join(heads)+'\n').splitlines()
flows=0;post_flows=0
for alt,head,graph in zip(alts,heads,graphs):
 candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
 events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'syn\t101\t{ref}\t{s}' for s in candidates)+'\n').splitlines()
 groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.');assert len(set(e for e in events if e!='.'))==1
 def read(s):return '\t'.join([s,','.join(['30']*len(s)),','.join(['40']*len(s)),','.join(['40']*len(s)),','.join(['10']*len(s))])
 for seqs in [[ref],[alt],[ref,alt],[ref,ref,alt],[ref,alt,alt]]:
  reads=[read(s) for s in seqs];values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in reads)+'\n').splitlines()));matrix=[values[i*len(reads):(i+1)*len(reads)] for i in range(len(candidates))]
  expected=run(oracle,row(groups,matrix)+'\n').strip()
  data='syn\t101\t'+head+'\n'+'\n'.join(reads)+'\n';actual=run([bins['candidate_genotype']],data).splitlines()
  assert actual[0].split('\t')[1:]==site.split(',')
  haprows={x.split('\t')[1]:(int(x.split('\t')[2]),list(map(float,x.split('\t')[3].split(',')))) for x in actual[1:-1]}
  assert set(haprows)==set(candidates)
  for c,g,m in zip(candidates,groups,matrix):
   assert haprows[c][0]==g
   for x,y in zip(haprows[c][1],m):assert abs(x-y)<1e-10
  # Raw matrix tolerance is checked above; compare marginalization within numeric tolerance here.
  result=actual[-1].split('\t',1)[1];a=result.split('\t');e=expected.split('\t')
  for x,y in zip(a[0].replace(';',',').split(','),e[0].replace(';',',').split(',')):assert abs(float(x)-float(y))<1e-10
  a[0]=e[0];compare('\t'.join(a),expected);flows+=1
  if len(seqs)==2:
   for rate in [0.,.02]:
    postrow='\t'.join([str(candidates.index(ref)),'-3.0','true',str(rate),','.join(str(len(s)) for s in seqs),row(groups,matrix).split('\t')[1]])
    processed=run(java('tools.walkers.haplotypecaller.LikelihoodPostprocessProbe'),postrow+'\n').strip().split('\t')[3]
    pm=[[] if r=='.' else list(map(float,r.split(','))) for r in processed.split(';')]
    expected_post=run(oracle,row(groups,pm)+'\n').strip()
    actual_post=run([bins['candidate_genotype'],'--fixed-postprocess','-3.0','true',str(rate)],data).splitlines()[-1].split('\t',1)[1]
    aa=actual_post.split('\t');ee=expected_post.split('\t')
    if aa[0]!='.;.':
     for x,y in zip(aa[0].replace(';',',').split(','),ee[0].replace(';',',').split(',')):assert abs(float(x)-float(y))<1e-10
    else:assert ee[0]=='.;.'
    aa[0]=ee[0];compare('\t'.join(aa),expected_post);post_flows+=1
bad=['0,1\t-inf;-inf','0,1\tnan;-1','0,1\t1;-1','0,1\t-100000001;-1','0,0\t-1;-2','0,2\t-1;-2','0,1\t-1,-2;-1','0\t-1','0,1,1\t-1;-2','0,1\t'+','.join(['-1']*129)+';'+','.join(['-1']*129)]
for s in bad:
 p=proc([binary],'0,1\t-1;-2\n'+s+'\n');assert p.returncode==2 and not p.stdout,(s,p)
# No variant and multiple event sites must fail before publishing any genotype.
for segments in ['.',ref[:10]+'AA'+ref[12:]]:
 data=f'syn\t101\t7\t{ref}\t{segments}\t0\n'+read(ref)+'\n'
 p=proc([bins['candidate_genotype']],data);assert p.returncode==2 and not p.stdout,(segments,p)
summary={'stage':74,'synthetic_matrix_profiles':len(profiles),'exact_marginal_likelihoods_PL_GT':True,'max_GL_absolute_error':maxerr,'genotype_choices':choices,'original_composed_site_flows':flows,'original_postprocessed_flows':post_flows,'invalid_matrix_output_protection':len(bad),'invalid_site_output_protection':2,'scope':'single sample biallelic diploid; max marginalization, quantized GL, PL and USE_PLS_TO_ASSIGN with fresh unannotated no-call GT; not full calling'}
(R/'docs/diploid-genotyping-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
