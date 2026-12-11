"""Hash-locked partial-annotation VCF verification; all expected data stays here."""
import argparse, hashlib, json, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for key in ('workdir','checker','output'):p.add_argument('--'+key,type=Path,required=True)
a=p.parse_args();w=a.workdir.resolve();out=a.output.resolve()
manifest=json.loads(Path(__file__).with_name('fields-fixture-sha256.json').read_text())
for name,h in manifest.items():
    with (w/name).open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==h,name
out.mkdir(exist_ok=False)
def run(source,target):
    q=subprocess.run([str(a.checker.resolve()),'--vcf',str(w/'fixture/ref.fa'),str(source),str(target)],capture_output=True,text=True)
    assert q.stdout==''
    return q
records=[];targets=[];literal=[]
for role in ('first','second'):
 for order in ('ABC','CBA'):
    name=f'{role}-{order}';source=w/'audit'/f'{name}.g.vcf';target=out/f'{name}.vcf'
    q=run(source,target);assert q.returncode==0,q.stderr;targets.append(target)
    with pysam.VariantFile(str(target)) as r,pysam.VariantFile(str(w/'audit'/f'{name}.vcf')) as b:
      assert list(r.header.samples)==list(b.header.samples)
      assert r.header.contigs['artificialHigh'].length==2000
      for x,y in zip(r,b,strict=True):
        assert (x.contig,x.pos,x.alleles,x.id,tuple(x.filter))==(y.contig,y.pos,y.alleles,y.id,tuple(y.filter))
        assert abs(x.qual-y.qual)<1e-5
        for k in x.info:
          xv=x.info[k];yv=y.info[k]
          xv=xv if isinstance(xv,tuple) else (xv,);yv=yv if isinstance(yv,tuple) else (yv,)
          for actual,expected in zip(xv,yv,strict=True):
            assert abs(actual-expected)<=(0.0005001 if k in ('AF','MLEAF') else 1e-5),(k,actual,expected)
        for s in x.samples:
          for k in ('GT','AD','DP','GQ','PL'):assert x.samples[s].get(k)==y.samples[s].get(k),(s,k)
        records.append({'file':name,'pos':x.pos,'matched_INFO':list(x.info),'missing_INFO':sorted(set(y.info)-set(x.info))})
    actual=[l for l in target.read_text().splitlines() if not l.startswith('#')]
    expected=[l for l in (w/'audit'/f'{name}.vcf').read_text().splitlines() if not l.startswith('#')]
    literal.append({'file':name,'equal':actual==expected,'different_columns':[[i+1 for i,(x,y) in enumerate(zip(a.split('\t'),b.split('\t'),strict=True)) if x!=y] for a,b in zip(actual,expected,strict=True)]})
    # HTSlib parses and serializes the entire independent output, including missing FORMAT.
    with pysam.VariantFile(str(target)) as r,pysam.VariantFile(str(out/f'{name}.htslib.vcf'),'w',header=r.header) as writer:
      for rec in r:writer.write(rec)
    before=target.read_bytes();q=run(source,target);assert q.returncode!=0 and target.read_bytes()==before
# Deliberately late malformed ordinary INFO: first row can render, but no VCF publishes.
text=(w/'audit/first-ABC.g.vcf').read_text();lines=text.splitlines();indices=[i for i,l in enumerate(lines) if not l.startswith('#') and 'RAW_MQandDP=' in l];i=indices[-1]
fields=lines[i].split('\t');fields[7]=';'.join('RAW_MQandDP=1,0' if k.startswith('RAW_MQandDP=') else k for k in fields[7].split(';'));lines[i]='\t'.join(fields)
bad=out/'late-info.g.vcf';bad.write_text('\n'.join(lines)+'\n');target=out/'must-not-exist.vcf'
q=run(bad,target);assert q.returncode!=0 and not target.exists();(out/'late-error.log').write_text(q.stderr)
# Rank sums are optional source annotations, not reconstructed read evidence.
rank_bad=out/'late-rank.g.vcf';rank_lines=text.splitlines();f=rank_lines[i].split('\t');f[7]=';'.join('ReadPosRankSum=NaN' if k.startswith('ReadPosRankSum=') else k for k in f[7].split(';'));rank_lines[i]='\t'.join(f);rank_bad.write_text('\n'.join(rank_lines)+'\n')
rank_target=out/'rank-must-not-exist.vcf';q=run(rank_bad,rank_target);assert q.returncode!=0 and not rank_target.exists()
missing=out/'missing-rank.g.vcf';missing_lines=text.splitlines()
for j,line in enumerate(missing_lines):
 if not line.startswith('#'):
  f=line.split('\t');f[7]=';'.join(k for k in f[7].split(';') if not k.startswith('ReadPosRankSum='));missing_lines[j]='\t'.join(f)
missing.write_text('\n'.join(missing_lines)+'\n');missing_target=out/'missing-rank.vcf';q=run(missing,missing_target);assert q.returncode==0,q.stderr
with pysam.VariantFile(str(missing_target)) as f:
 for r in f:assert 'ReadPosRankSum' not in r.info
# Late malformed SB must not publish a partially computed VCF.
sb_lines=text.splitlines();f=sb_lines[i].split('\t');keys=f[8].split(':');sb_index=keys.index('SB');sample=f[9].split(':');sample[sb_index]='1,2,3';f[9]=':'.join(sample);sb_lines[i]='\t'.join(f)
sb_bad=out/'late-sb.g.vcf';sb_bad.write_text('\n'.join(sb_lines)+'\n');sb_target=out/'sb-must-not-exist.vcf';q=run(sb_bad,sb_target);assert q.returncode!=0 and not sb_target.exists()
# Removing all SB is missing evidence, not a synthetic all-zero table.
no_sb=text.splitlines()
for j,line in enumerate(no_sb):
 if not line.startswith('#'):
  f=line.split('\t');keys=f[8].split(':')
  if 'SB' in keys:
   k=keys.index('SB')
   for c in range(9,len(f)):
    parts=f[c].split(':')
    if len(parts)>k:parts[k]='.'
    f[c]=':'.join(parts)
   no_sb[j]='\t'.join(f)
no_sb_input=out/'no-sb.g.vcf';no_sb_input.write_text('\n'.join(no_sb)+'\n');no_sb_output=out/'no-sb.vcf';q=run(no_sb_input,no_sb_output);assert q.returncode==0,q.stderr
with pysam.VariantFile(str(no_sb_output)) as f:
 for r in f:assert 'FS' not in r.info and 'SOR' not in r.info
# A nonexistent parent must fail without producing a result.
q=run(w/'audit/first-ABC.g.vcf',out/'absent'/'bad.vcf');assert q.returncode!=0 and not (out/'absent').exists()
assert not list(out.glob('.*gatk*'))
report={'htslib':pysam.__samtools_version__,'outputs':4,'records':records,'all_INFO_fields_present':all(not r['missing_INFO'] for r in records),'literal_data_rows':literal,'full_CLI_compatibility':False,'negative_checks':['existing target unchanged x4','late malformed MQ no VCF','missing parent no VCF','late NaN rank sum no VCF','missing rank sum remains absent','late malformed SB no VCF','absent SB omits FS/SOR'],'source':'gatkrs offline development; no copied Broad producer header'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({'outputs':4,'records':len(records),'remaining_INFO':records[0]['missing_INFO'],'htslib':pysam.__samtools_version__}))
