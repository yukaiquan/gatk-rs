#!/usr/bin/env python3
"""Order-sensitive unsupported intersection groups must not overwrite output."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1]
work=root/'tests/work/intersection-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
source=root/'tests/work/intersection-tests/input.vcf'
report=[]
for name,bed in [('unsorted','1\t29\t40\n1\t19\t24\n'),('overlapping','1\t19\t30\n1\t24\t40\n'),('multiple_contigs','1\t19\t24\n2\t0\t30\n')]:
 path=work/(name+'.bed');path.write_text(bed)
 for command in ['CountVariants','VariantsToTable']:
  out=work/(name+'.'+command);out.write_text('old\n')
  r=subprocess.run([binary,command,'-V',str(source),'-O',str(out),'-L',str(path),'-L','1','-isr','INTERSECTION'],capture_output=True)
  good=r.returncode==2 and out.read_text()=='old\n';assert good,(name,r.stderr)
  report.append(dict(case=name,command=command,exit=r.returncode,output_preserved=True))
(root/'docs/intersection-safety-results.json').write_text(json.dumps(report,indent=2)+'\n')
print(len(report),'safety checks passed')
