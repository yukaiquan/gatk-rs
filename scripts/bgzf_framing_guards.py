#!/usr/bin/env python3
"""Late block framing, mismatched suffix and damaged TBI rejection."""
import argparse,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--source',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);raw=a.source.read_bytes();idx=pathlib.Path(str(a.source)+'.tbi').read_bytes();starts=[];i=0
while i<len(raw):starts.append(i);i+=int.from_bytes(raw[i+16:i+18],'little')+1
assert len(starts)>2;late=starts[-2];framing=bytearray(raw);framing[late+3]=0;size=bytearray(raw);size[late+16]^=1;index=bytearray(idx);index[-8]^=1
cases=[('late-framing.vcf.gz',framing,idx),('late-size.vcf.gz',size,idx),('late-truncation.vcf.gz',raw[:starts[-1]-3],idx),('disguised.vcf',raw,idx),('index-crc.vcf.gz',raw,index)];results=[]
for name,data,tbi in cases:
 src=O/name;src.write_bytes(data);pathlib.Path(str(src)+'.tbi').write_bytes(tbi)
 for mode in ['select','workflow']:
  dest=O/(mode+name+('.result' if mode=='workflow' else '.vcf'));opts=['--sample','S0000','--sample','S0127'] if mode=='workflow' else ['-sn','S0000','-sn','S0127','-OVI','false','--add-output-vcf-command-line','false'];q=subprocess.run([str(R/'target/debug/gatk-rust'),'RustVcfWorkflow' if mode=='workflow' else 'SelectVariants','-V',str(src),'-O',str(dest),*opts,'--rust-stream-output','true'],capture_output=True,text=True,env={'PATH':''});assert q.returncode and not dest.exists(),(name,mode,q.stderr);results.append({'case':name,'mode':mode,'exit':q.returncode,'stderr':q.stderr})
assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'));(O/'results.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS late framing, length, truncation, suffix and sidecar CRC guards')
