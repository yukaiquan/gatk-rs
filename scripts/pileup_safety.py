#!/usr/bin/env python3
import pathlib,json,subprocess
from bam_fixtures import header,bgzf,record,TEXT,block
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases={'multi_sample':(bgzf(header(TEXT+'@RG\tID:s\tSM:other\n')+record()),2),'missing_sample':(bgzf(header(TEXT.replace('SM:sample','SM:'))+record()),2),'unknown_group':(bgzf(header(TEXT)+record(aux=b'RGZunknown\0')),2),'duplicate_group':(bgzf(header(TEXT+'@RG\tID:r\tSM:sample\n')+record()),2),'unsorted':(bgzf(header(TEXT)+record(pos=20)+record(pos=10)),2),'late_truncation':(bgzf(header(TEXT)+record()+record()[:-1]),3),'late_bad_ref':(bgzf(header(TEXT)+record()+record(ref=2)),3),'start_deletion':(bgzf(header(TEXT)+record(cigar=((2,2),(4,0)))),2),'end_deletion':(bgzf(header(TEXT)+record(cigar=((4,0),(2,2)))),2),'beyond_contig':(bgzf(header(TEXT)+record(pos=998)),2),'late_crc':(block(header(TEXT)+record())+block(record())[:-8]+b'\0'*8,2),'budget':(bgzf(header(TEXT.replace('LN:1000','LN:3000000'),[('chr1',3000000)])+record(cigar=((2,0),(2000001,2),(2,0)))),2),'dictionary_mismatch':(bgzf(header(TEXT)+record()),2),'reference_m5':(bgzf(header(TEXT)+record()),2),'exclude_interval_option':(bgzf(header(TEXT)+record()),1),'verbose_option':(bgzf(header(TEXT)+record()),1),'downsample_option':(bgzf(header(TEXT)+record()),1)}
report=[]
for name,(data,code) in cases.items():
 source=work/(name+'.bam');source.write_bytes(data);out=work/(name+'.txt');out.write_bytes(b'old\n');args=[]
 if name in ['dictionary_mismatch','reference_m5']:
  ref=work/(name+'.fa');write_reference(ref,[('chr1','ACGT'*250)])
  if name=='dictionary_mismatch':write_reference(ref,[('chr1','ACGT'*249)])
  else:ref.with_suffix('.dict').write_text(ref.with_suffix('.dict').read_text().replace('M5:','M5:0'))
  args=['-R',str(ref)]
 if name=='exclude_interval_option':args=['-XL','chr1:1-20']
 if name=='verbose_option':args=['--show-verbose']
 if name=='downsample_option':args=['--max-depth-per-sample','1']
 r=subprocess.run([binary,'Pileup','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=30);assert r.returncode==code and out.read_bytes()==b'old\n' and not r.stdout,(name,r.returncode,r.stderr);report.append(dict(case=name,exit=r.returncode,output_preserved=True))
(root/'docs/pileup-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(len(report),'checks passed')
