"""Focused comparator fault injection and synthetic sample-identity relabel regression.
No scientific/runtime code is changed. Caller is NOT rerun in this transport test.
"""
import argparse,ast,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--binary',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
root=a.root.resolve();binary=a.binary.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);started=time.monotonic()
driver=Path(__file__).with_name('check_remote_reference_joint.py');tree=ast.parse(driver.read_text());nodes=[n for n in tree.body if (isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in n.targets)) or (isinstance(n,ast.FunctionDef) and n.name=='compare')];assert len(nodes)==2
state={'comparisons':{}};scope={'pysam':pysam,'r':state,'save':lambda:None,'diagnostic':False};exec(compile(ast.Module(body=nodes,type_ignores=[]),str(driver),'exec'),scope);compare=scope['compare']
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
report={'complete':False,'driver_sha256':sha(driver),'binary_sha256':sha(binary),'inputs':{},'negative':{},'identity':{},'commands':{}}
def save():report['seconds']=time.monotonic()-started;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
def record_compare(label,x,y):
 compare(label,x,y);report.setdefault('equal',[]).append(label);save()
def reject(label,text,oracle):
 bad=out/(label+'.vcf');bad.write_text(text)
 # Require format-readable corruption; rejection must come from exact comparison.
 with pysam.VariantFile(str(bad)) as v:list(v)
 try:compare(label,bad,oracle)
 except AssertionError:report['negative'][label]={'rejected':True,'file':str(bad)};save()
 else:raise AssertionError('comparator accepted '+label)
def rename(text,mapping):
 lines=text.splitlines();h=next(l for l in lines if l.startswith('#CHROM\t')).split('\t');names=h[9:];renamed=[mapping[n] for n in names];order=sorted(range(len(names)),key=lambda i:renamed[i]);result=[]
 for line in lines:
  if line.startswith('##'):result.append(line);continue
  c=line.split('\t');assert len(c)==9+len(names)
  result.append('\t'.join(c[:9]+([renamed[i] for i in order] if line.startswith('#CHROM') else [c[9+i] for i in order])))
 return '\n'.join(result)+'\n'
def run(label,cmd,rust):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if rust else {}));report['commands'][label]={'argv':cmd,'code':q.returncode};(out/(label+'.log')).write_text(q.stdout+q.stderr);save();assert q.returncode==0,(label,q.stderr)
for count,case in [(6,'multi-genotype-six-accepted'),(12,'multi-genotype-twelve-final')]:
 d=root/'evidence'/case;r=json.loads((d/'results.json').read_text());assert r['complete'] and r['acceptance_complete'];tags=[k.removesuffix('-Rust-Genotype') for k in r['commands'] if k.endswith('-Rust-Genotype')];assert len(tags)==2
 for index,tag in enumerate(tags):
  prefix=f'n{count}-order{index}';original=d/(tag+'.Rust.vcf');oracle=d/(tag+'.Broad.vcf');report['inputs'][str(original)]=sha(original);report['inputs'][str(oracle)]=sha(oracle);record_compare(prefix+'-control',original,oracle)
  text=original.read_text();lines=text.splitlines();head=next(l for l in lines if l.startswith('#CHROM')).split('\t');assert len(head)==9+count
  dropped=['\t'.join(l.split('\t')[:-1]) if not l.startswith('##') else l for l in lines];reject(prefix+'-drop-sample','\n'.join(dropped)+'\n',oracle)
  altered=lines.copy();i=next(i for i,l in enumerate(altered) if not l.startswith('#'));c=altered[i].split('\t');keys=c[8].split(':');j=next(j for j in range(9,len(c)) if len(c[j].split(':'))==len(keys));v=c[j].split(':');gt=v[keys.index('GT')];pl=[int(x) for x in v[keys.index('PL')].split(',')];pl[pl.index(max(pl))]+=1;v[keys.index('PL')]=','.join(map(str,pl));assert v[keys.index('GT')]==gt;c[j]=':'.join(v);altered[i]='\t'.join(c);reject(prefix+'-PL-only','\n'.join(altered)+'\n',oracle)
  names=head[9:];mapping=dict(zip(names,names[1:]+names[:1]));assert all(k!=v for k,v in mapping.items());report['identity'][prefix]={'mapping':mapping,'method':'cycle sample labels in retained synthetic Caller header copies; sort columns; no data or source-marker edits'}
  for impl in ('Broad','Rust'):
   original_cmd=r['commands'][tag+'-'+impl+'-Combine'];cmd=original_cmd.copy();cmd[0]=str(binary) if impl=='Rust' else cmd[0];inputs=[]
   for j,part in enumerate(cmd):
    if part!='-V':continue
    src=Path(cmd[j+1]);report['inputs'][str(src)]=sha(src);dest=out/(prefix+'-'+impl+'-caller'+str(len(inputs))+'.g.vcf');dest.write_text(rename(src.read_text(),mapping));inputs.append(dest);cmd[j+1]=str(dest)
   dest=out/(prefix+'.'+impl+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest);run(prefix+'-'+impl+'-Combine',cmd,impl=='Rust')
   cmd=r['commands'][tag+'-'+impl+'-Genotype'].copy();cmd[0]=str(binary) if impl=='Rust' else cmd[0];cmd[cmd.index('-V')+1]=str(dest);cmd[cmd.index('-O')+1]=str(out/(prefix+'.'+impl+'.vcf'));run(prefix+'-'+impl+'-Genotype',cmd,impl=='Rust')
  for suffix in ('g.vcf','vcf'):
   record_compare(prefix+'-'+suffix,out/(prefix+'.Rust.'+suffix),out/(prefix+'.Broad.'+suffix))
   expected=out/(prefix+'.expected.'+suffix);old=d/(tag+'.Rust.'+suffix);expected.write_text(rename(old.read_text(),mapping));record_compare(prefix+'-identity-'+suffix,out/(prefix+'.Rust.'+suffix),expected)
  assert out.joinpath(prefix+'.Rust.vcf').read_text()!=text
for path,digest in report['inputs'].items():assert sha(Path(path))==digest
report['complete']=True;save();print(json.dumps({'complete':True,'negative':len(report['negative']),'equal':len(report['equal']),'seconds':report['seconds']}))
