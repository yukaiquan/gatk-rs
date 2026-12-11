"""Hash-locked offline field comparison; not general producer admission or VCF CLI."""
import argparse, ast, hashlib, json, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for key in ('workdir','jar','checker','output'):
    p.add_argument('--'+key,type=Path,required=True)
a=p.parse_args(); w=a.workdir.resolve(); out=a.output.resolve()
def sha(path):
    with path.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
manifest=json.loads(Path(__file__).with_name('fields-fixture-sha256.json').read_text())
for name,digest in manifest.items():
    if sha(w/name)!=digest: raise ValueError('fixture identity mismatch: '+name)
if sha(a.jar)!='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365':
    raise ValueError('pinned oracle identity mismatch')
out.mkdir(exist_ok=False)
def run(cmd,name):
    q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True)
    (out/(name+'.tsv')).write_text(q.stdout); (out/(name+'.log')).write_text(q.stderr)
    if q.returncode: raise RuntimeError(q.stderr)
    return q.stdout
j=run(['java','-cp',a.jar.resolve(),Path(__file__).with_name('FrequencyProbe.java').resolve()],'java-frequency')
r=run([a.checker.resolve(),'--numeric'],'rust-frequency')
errors=[]
for x,y in zip(j.splitlines(),r.splitlines(),strict=True):
    x=x.split('\t'); y=y.split('\t'); assert x[:2]==y[:2]
    for expected,actual in zip(ast.literal_eval(x[2]),map(float,y[2].split(',')),strict=True):
        e=abs(expected-actual); assert e<1e-9; errors.append(e)
files=[w/'audit'/f'{s}-{o}.g.vcf' for s in ('first','second') for o in ('ABC','CBA')]
r=run([a.checker.resolve(),w/'fixture/ref.fa',*files],'rust-fields')
rows=iter(r.splitlines()); diffs=[]; checked=[]
for file in files:
    with pysam.VariantFile(str(file.with_name(file.name.replace('.g.vcf','.vcf')))) as f:
        for rec in f:
            row=next(rows).split('\t'); assert row[:4]==[file.name,str(rec.pos),rec.ref,','.join(rec.alts)]
            if row[4]!=f'{rec.qual:.2f}': diffs.append([file.name,rec.pos,'QUAL',row[4],rec.qual])
            info=dict(v.split('=',1) for v in row[5].split(';'))
            for key in ('AC','AN','MLEAC'):
                expected=rec.info[key]; expected=(expected,) if isinstance(expected,int) else expected
                if tuple(map(int,info[key].split(',')))!=expected: diffs.append([file.name,rec.pos,key])
            for key in ('AF','MLEAF'):
                # Broad stores three decimal places here; compare at that precision.
                for actual,expected in zip(map(float,info[key].split(',')),rec.info[key],strict=True):
                    if abs(actual-expected)>0.0005001: diffs.append([file.name,rec.pos,key,actual,expected])
            for sample,actual in zip(rec.samples.values(),row[6:],strict=True):
                gt='/'.join('.' if v is None else str(v) for v in sample['GT'])
                def val(key):
                    v=sample.get(key)
                    if v is None or isinstance(v,tuple) and all(x is None for x in v): return '.'
                    return ','.join(map(str,v)) if isinstance(v,tuple) else str(v)
                expected=':'.join([gt,*[val(k) for k in ('AD','DP','GQ','PL')]])
                if actual!=expected: diffs.append([file.name,rec.pos,'FORMAT',dict((k,{'rust':x,'broad':y}) for k,x,y in zip(('GT','AD','DP','GQ','PL'),actual.split(':'),expected.split(':')) if x!=y)])
            checked.append({'file':file.name,'pos':rec.pos,'an':int(info['AN']),
                            'computed_info':info,'unimplemented_info':sorted(set(rec.info)-set(info))})
assert next(rows,None) is None
report={'numeric_api_cases':3,'max_numeric_error':max(errors),'api_tolerance':1e-9,
        'records':checked,'remaining_differences':diffs,'compared_fields_match':not diffs,'full_record_match':False,
        'not_implemented':['remaining INFO listed per record','full header/filter/VCF writing','general producer admission','zero denominator','general no-output policy'],
        'input_gate':'exact existing fixture SHA-256 plus audited reference and bounded record parser'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
assert not diffs,diffs
print(json.dumps({'records':len(checked),'differences':len(diffs),'numeric_api_cases':3,'max_numeric_error':max(errors)},indent=2))
