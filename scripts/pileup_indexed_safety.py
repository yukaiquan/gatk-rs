#!/usr/bin/env python3
"""Indexed Pileup argument/index validation must preserve prior output."""
import json,pathlib,shutil,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-indexed-safety';work.mkdir(parents=True,exist_ok=True)
source0=root/'tests/work/bai/small_blocks.bam';index0=pathlib.Path(str(source0)+'.bai');empty=work/'empty.bed';empty.write_text('')
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
cases=[('missing_index',['-L','chr1:1-1'],2),('ambiguous_index',['-L','chr1'],2),('bad_bai',['-L','chr1'],2),('bad_csi',['-L','chr1'],2),('unknown_contig',['-L','absent'],2),('out_of_bounds',['-L','chr1:100001-100001'],2),('reversed',['-L','chr1:20-10'],2),('missing_interval',['-L'],1),('empty_collection',['-L',str(empty)],3),('exclude_unsupported',['-XL','chr1'],1),('padding_unsupported',['-L','chr1','-ip','1'],1),('intersection_unsupported',['-L','chr1','-isr','INTERSECTION'],1),('unmapped_unsupported',['-L','unmapped'],2)]
for name,args,expected in cases:
 source=work/(name+'.bam');shutil.copyfile(source0,source)
 for suffix in ['bai','csi']:
  pathlib.Path(str(source)+'.'+suffix).unlink(missing_ok=True);source.with_suffix('.'+suffix).unlink(missing_ok=True)
 if name!='missing_index':shutil.copyfile(index0,str(source)+'.bai')
 if name=='ambiguous_index':shutil.copyfile(index0,source.with_suffix('.bai'))
 if name=='bad_bai':pathlib.Path(str(source)+'.bai').write_bytes(b'BAI\1')
 if name=='bad_csi':pathlib.Path(str(source)+'.bai').unlink();pathlib.Path(str(source)+'.csi').write_bytes(b'CSI\1')
 out=work/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'Pileup','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=30);good=r.returncode==expected and not r.stdout and out.read_bytes()==b'old\n';report.append(dict(case=name,exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}));print(name,good,flush=True)
# Structurally corrupt offset in an independently generated CSI; earlier safety
# producer supplies the mutation, without requiring unsafe record decoding.
source=root/'tests/work/csi-safety/compressed_midblock.bam';out=work/'bad_offset.out';out.write_bytes(b'old\n');r=subprocess.run([binary,'Pileup','-I',str(source),'-O',str(out),'-L','chr1'],capture_output=True,timeout=30);good=r.returncode==2 and not r.stdout and out.read_bytes()==b'old\n';report.append(dict(case='invalid_csi_offset',exit=r.returncode,output_preserved=True,**{'pass':good}))
(root/'docs/pileup-indexed-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
