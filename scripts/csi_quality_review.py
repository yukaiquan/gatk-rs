#!/usr/bin/env python3
"""Focused VCF CSI transport, metadata and rename review; synthetic inputs only."""
import argparse,gzip,json,pathlib,subprocess
import pysam
from bam_fixtures import bgzf
assert pysam.__version__=='0.23.3' and pysam.__samtools_version__=='1.21'
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatkrs';B=R/'tests/work/csi-workflow-release';seed=(B/'long.vcf.gz').read_bytes();index=(B/'long.vcf.gz.csi').read_bytes()
def run(args):return subprocess.run([str(E),*map(str,args)],env={'PATH':''},capture_output=True,text=True)
def wf(src,out,extra=()):return ['RustVcfWorkflow','-V',src,'-O',out,'--sample','A','--sample','C','--rust-stream-output','true','--rust-index-format','CSI',*extra]
def case(name,data=seed,idx=index):
 src=O/(name+'.vcf.gz');src.write_bytes(data)
 if idx is not None:pathlib.Path(str(src)+'.csi').write_bytes(idx)
 return src
reports=[]
# Generated complete CSI minus only its empty terminal BGZF member.
assert gzip.decompress(index[-28:])==b''
src=case('index-no-eof',idx=index[:-28]);dest=O/'no-eof-result';q=run(wf(src,dest));assert q.returncode==0,q.stderr
with pysam.TabixFile(str(src),index=str(src)+'.csi') as t:
 hits=list(t.fetch('oatA',0,1600000000));assert len(hits)==5
reports.append({'case':'complete_CSI_without_empty_EOF_member','rust_accepts':True,'htslib_accepts':True,'htslib_hits':len(hits)})
for name,idx in [('partial-member',index[:-29]),('partial-structure',bgzf(gzip.decompress(index)[:-17]))]:
 src=case(name,idx=idx);dest=O/(name+'-result');q=run(wf(src,dest));assert q.returncode and not dest.exists()
 rejected=False
 try:
  with pysam.TabixFile(str(src),index=str(src)+'.csi') as t:list(t.fetch('oatA',0,1600000000))
 except (OSError,ValueError):rejected=True
 assert rejected;reports.append({'case':name,'rust_rejects':True,'htslib_rejects':True})
# Source VCF contract is deliberately stricter than optional index terminator.
src=case('source-no-eof',data=seed[:-28]);dest=O/'source-no-eof-result';q=run(wf(src,dest));assert q.returncode and 'EOF' in q.stderr and not dest.exists()
# Empty result has a readable zero-reference CSI.
src=case('empty-query');dest=O/'empty-result';q=run(wf(src,dest,['--interval','oatA:10-20']));assert q.returncode==0,q.stderr
with pysam.TabixFile(str(dest/'selected.vcf.gz'),index=str(dest/'selected.vcf.gz.csi')) as t:assert t.contigs==[] and list(t.fetch())==[]
# Signed-coordinate boundary: succeed at max, fail at max+1 without publishing.
text=gzip.decompress(seed).decode();head='\n'.join(l for l in text.splitlines() if l.startswith('#')).replace('1600000000','2147483647')+'\n';row=next(l for l in text.splitlines() if not l.startswith('#')).split('\t');row[1]='2147483647';src=case('max-position',data=bgzf((head+'\t'.join(row)+'\n').encode()),idx=None)
q=run(['IndexFeatureFile','-I',src,'--rust-index-format','CSI']);assert q.returncode==0,q.stderr;dest=O/'max-result';q=run(wf(src,dest));assert q.returncode==0,q.stderr
with pysam.TabixFile(str(dest/'selected.vcf.gz'),index=str(dest/'selected.vcf.gz.csi')) as t:assert len(list(t.fetch('oatA',2147483646,2147483647)))==1
row[1]='2147483648';bad=case('over-position',data=bgzf((head+'\t'.join(row)+'\n').encode()));dest=O/'over-result';q=run(wf(bad,dest));assert q.returncode and not dest.exists()
# Stat errors such as NAME_MAX are no longer turned into absence.
longname=O/('a'*245+'.vcf.gz');longname.write_bytes(seed);dest=O/'metadata-error';q=run(wf(longname,dest));assert q.returncode and 'cannot inspect index sidecar' in q.stderr and not dest.exists()
plain=O/('b'*248+'.vcf');plain.write_bytes(gzip.decompress(seed));dest=O/'plain-long-name';q=run(wf(plain,dest));assert q.returncode==0,q.stderr
# Broken sidecar symlinks are present, including ambiguity with valid TBI.
src=case('dangling',data=(B/'low.vcf.gz').read_bytes(),idx=None);pathlib.Path(str(src)+'.csi').symlink_to('not-present');dest=O/'dangling-result';q=run(wf(src,dest));assert q.returncode and not dest.exists();pathlib.Path(str(src)+'.tbi').write_bytes((B/'low.vcf.gz.tbi').read_bytes());q=run(wf(src,dest));assert q.returncode and 'ambiguous' in q.stderr and not dest.exists()
# New name is the single target; no executable old-name references in scripts.
q=run(['--version']);assert q.returncode==0 and q.stdout.startswith('gatkrs ')
for path in (R/'scripts').glob('*.py'):
 text=path.read_text();assert ('target/debug/'+'gatk-rust') not in text and ('target/release/'+'gatk-rust') not in text, str(path)
assert not list(O.glob('.gatk-*'))
(O/'results.json').write_text(json.dumps({'CSI_transport':reports,'source_missing_EOF_rejected':True,'empty_result_CSI_readable':True,'max_coordinate':2147483647,'max_plus_one_rejected':True,'metadata_error_propagated':True,'plain_long_name_unchanged':True,'dangling_and_dual_sidecar_rejected':True,'gatkrs_version_and_script_paths':True,'no_temporaries':True},indent=2)+'\n');print('PASS focused CSI/EOF/coordinate/metadata/rename review')
