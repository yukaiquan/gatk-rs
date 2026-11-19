#!/usr/bin/env python3
"""Native BAI/CSI query with mandatory scan audit: equality, omissions and corruption."""
import hashlib,json,pathlib,struct,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-indexed-vcf';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['bam_experimental_vcf']
java=['java','-XX:-UsePerfData','-Xmx512m','-jar',J];py=R/'upstream/csi-oracle-venv/bin/python'
ref='AACGTTGCACTGATCGATGCTACGA';genome='A'*100+ref+'A'*875;text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample_A\n';h=header(text,(('syn',1000),))
policy='##gatk_rust_index_policy=Native_BAI_CSI_query_with_mandatory_full_scan_record_audit_no_speedup_claim\n'
def rec(seq=ref,cigar=((25,0),),**kw):return record(seq=seq,cigar=cigar,pos=kw.pop('pos',100),**kw)
alts={'snp':(ref[:11]+'A'+ref[12:],((25,0),)),'insertion':(ref[:11]+'AA'+ref[11:],((11,0),(2,1),(14,0))),'deletion':(ref[:11]+ref[12:],((11,0),(1,2),(13,0)))}
flows=0;counts=0
for kind,(alt,cigar) in alts.items():
 for split in [False,True]:
  for index in ['bai','csi']:
   folder=W/f'{kind}-{split}-{index}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)],width=7 if split else 60)
   # Duplicate physical reads must remain distinct evidence; chunks must not duplicate them.
   raw=h+rec(name='reference')+rec(alt,cigar,name='alternate')+rec(alt,cigar,name='alternate_duplicate')+rec(name='outside',pos=300)
   bam.write_bytes(bgzf(raw,31 if split else 60000));args=[bam,fa,'syn',101,125,7];expected=run([binary]+args)
   if index=='bai':run(java+['BuildBamIndex','-I',bam,'-O',str(bam)+'.bai'])
   else:run([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',bam])
   actual=run([binary]+args+['--indexed-audit']);assert actual.replace(policy,'')==expected
   out=folder/'result.vcf';out.write_text(actual)
   count=folder/'count.txt';run(java+['CountReads','-I',bam,'-L','syn:101-125','-O',count]);assert count.read_text()=='3';counts+=1
   # Field conformance is independently checked by original component regression;
   # GATK also decodes every indexed-mode output, including GT/PL.
   table=folder/'fields.tsv';run(java+['VariantsToTable','-V',out,'-O',table,'-F','CHROM','-F','POS','-F','REF','-F','ALT','-GF','GT','-GF','PL']);fields=table.read_text().splitlines()[1].split('\t');v=expected.splitlines()[-1].split('\t');assert fields[:4]==[v[0],v[1],v[3],v[4]] and fields[5]==v[9].split(':')[1]
   assert fields[4]=='/'.join({'0':v[3],'1':v[4],'.':'.'}[g] for g in v[9].split(':')[0].split('/'));flows+=1
# Controlled chunks expose duplicate normalization and stale omission behavior.
folder=W/'synthetic-index';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
# This owned fixture deliberately leaves both sidecars at the end; reset on rerun.
for kind in ['bai','csi']:
 pathlib.Path(str(bam)+'.'+kind).unlink(missing_ok=True)
r1=rec(name='reference');r2=rec(alts['snp'][0],name='alternate');raw=h+r1+r2;good=bgzf(raw);bam.write_bytes(good);args=[bam,fa,'syn',101,125,7];expected=run([binary]+args)
U=lambda n:struct.pack('<I',n);Q=lambda n:struct.pack('<Q',n)
def idx(kind,chunks):
 if kind=='bai':return b'BAI\1'+U(1)+U(1)+U(0)+U(len(chunks))+b''.join(Q(a)+Q(b) for a,b in chunks)+U(0)
 return b'CSI\1'+U(14)+U(5)+U(0)+U(1)+U(1)+U(0)+Q(0)+U(len(chunks))+b''.join(Q(a)+Q(b) for a,b in chunks)
failures=0;overlap=0
for kind in ['bai','csi']:
 side=pathlib.Path(str(bam)+'.'+kind)
 side.write_bytes(idx(kind,[(len(h),len(raw)),(len(h),len(raw)),(len(h)+len(r1),len(raw))]))
 assert run([binary]+args+['--indexed-audit']).replace(policy,'')==expected;overlap+=1
 tests={'omit_reference':idx(kind,[(len(h)+len(r1),len(raw))]),'omit_alternate':idx(kind,[(len(h),len(h)+len(r1))]),'empty':idx(kind,[]),'inside_record_end':idx(kind,[(len(h),len(raw)-1)]),'truncated':b'BAI\1' if kind=='bai' else b'CSI\1'}
 for name,data in tests.items():
  side.write_bytes(data);before={p.name:p.read_bytes() for p in folder.iterdir()};p=proc([binary]+args+['--indexed-audit']);assert p.returncode==2 and not p.stdout,(kind,name,p)
  if name.startswith('omit') or name=='empty':assert 'disagrees with full-scan' in p.stderr,(name,p.stderr)
  assert {p.name:p.read_bytes() for p in folder.iterdir()}==before;failures+=1
 side.write_bytes(idx(kind,[(len(h),len(raw))]));bam.write_bytes(good+block(b'\x01\x02'));p=proc([binary]+args+['--indexed-audit']);assert p.returncode==2 and not p.stdout;failures+=1;bam.write_bytes(good);side.unlink()
p=proc([binary]+args+['--indexed-audit']);assert p.returncode==2 and not p.stdout and 'missing BAM BAI/CSI' in p.stderr;failures+=1
for kind in ['bai','csi']:pathlib.Path(str(bam)+'.'+kind).write_bytes(idx(kind,[(len(h),len(raw))]))
p=proc([binary]+args+['--indexed-audit']);assert p.returncode==2 and not p.stdout and 'ambiguous BAM indexes' in p.stderr;failures+=1
assert run([binary]+args)==expected
summary={'stage':77,'GATK_BAI_HTSlib_CSI_indexed_VCF_flows':flows,'GATK_indexed_read_count_comparisons':counts,'GATK_VCF_field_reads':flows,'exact_default_vs_indexed_record_audit_and_VCF':True,'overlapping_duplicate_chunk_cases':overlap,'failure_no_partial_output_cases':failures,'scope':'mandatory full-scan audit for native BAI/CSI query, no speedup claim; exact-span single-site limits unchanged'}
(R/'docs/bam-indexed-vcf-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
