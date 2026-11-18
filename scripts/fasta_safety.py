#!/usr/bin/env python3
import pathlib,json,subprocess
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/fasta-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
names=['missing_fai','missing_dict','offset','line_bases','line_bytes','length','duplicate_fai','negative','overflow','empty','dict_length','dict_order','dict_m5','bad_base','short_middle','truncated','line_limit','metadata_limit','existing_sidecar','existing_fasta','same_input','width_limit','compressed_output']
report=[]
for name in names:
 directory=work/name;directory.mkdir(exist_ok=True);p=directory/'input.fa';write_reference(p,[('chr1','ACGT'*8),('chr2','NNNN')]);fai=pathlib.Path(str(p)+'.fai');dic=p.with_suffix('.dict');args=[]
 if name=='missing_fai':fai.unlink()
 elif name=='missing_dict':dic.unlink()
 elif name in ['offset','line_bases','line_bytes','length','negative','overflow']:
  rows=fai.read_text().splitlines();f=rows[0].split('\t');index={'offset':2,'line_bases':3,'line_bytes':4,'length':1,'negative':1,'overflow':2}[name];f[index]=('-1' if name=='negative' else '18446744073709551616' if name=='overflow' else str(int(f[index])+1));rows[0]='\t'.join(f);fai.write_text('\n'.join(rows)+'\n')
 elif name=='duplicate_fai':fai.write_text(fai.read_text()+fai.read_text().splitlines()[0]+'\n')
 elif name=='empty':fai.write_text('')
 elif name=='dict_length':dic.write_text(dic.read_text().replace('LN:32','LN:33'))
 elif name=='dict_order':dic.write_text('\n'.join(reversed(dic.read_text().splitlines()))+'\n')
 elif name=='dict_m5':dic.write_text(dic.read_text().replace('M5:','M5:0'))
 elif name=='bad_base':p.write_bytes(p.read_bytes().replace(b'ACGT',b'AC?T',1))
 elif name=='short_middle':p.write_bytes(p.read_bytes().replace(b'ACGTACG\n',b'ACG\n',1))
 elif name=='truncated':p.write_bytes(p.read_bytes()[:-3])
 elif name=='line_limit':p.write_bytes(b'>'+b'x'*(1024*1024)+b'\n')
 elif name=='metadata_limit':fai.write_bytes(b'x'*(8*1024*1024+1))
 elif name=='width_limit':args=['--line-width','1048577']
 out=directory/('out.fa.gz' if name=='compressed_output' else 'out.fa');paths=[out,pathlib.Path(str(out)+'.fai'),out.with_suffix('.dict')]
 for target in paths:target.unlink(missing_ok=True)
 if name=='existing_sidecar':paths[1].write_bytes(b'old\n')
 if name=='existing_fasta':paths[0].write_bytes(b'old\n')
 if name=='same_input':out=p;paths=[p,fai,dic]
 before=[x.read_bytes() if x.exists() else None for x in paths]
 r=subprocess.run([binary,'FastaReferenceMaker','-R',str(p),'-O',str(out)]+args,capture_output=True,timeout=30);after=[x.read_bytes() if x.exists() else None for x in paths];good=r.returncode==2 and before==after and not r.stdout;assert good,(name,r.returncode,r.stderr);report.append(dict(case=name,exit=r.returncode,all_outputs_preserved=True))
(root/'docs/fasta-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(len(report),'checks passed')
