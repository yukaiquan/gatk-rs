#!/usr/bin/env python3
"""Run after compressed_differential.py to exercise real and damaged TBI files."""
import concurrent.futures, gzip, hashlib, json, pathlib, subprocess
root=pathlib.Path(__file__).resolve().parents[1]
work=root/'tests/work/index';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
lock=json.loads((root/'docs/upstream-lock.json').read_text())
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==lock['local_jar_sha256']
source=root/'tests/work/compressed/bgzf_indexed.vcf.gz'
seed_index=pathlib.Path(str(source)+'.tbi').read_bytes()
raw=gzip.decompress(seed_index)
built=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in built.stdout.splitlines() if json.loads(l).get('executable'))
cases=[('missing',None,2,2),('empty',b'',0,3),('junk',b'junk',3,3),
       ('bad_magic',gzip.compress(b'NOPE'+raw[4:],mtime=0),3,3),
       ('truncated',gzip.compress(raw[:25],mtime=0),3,3),
       ('valid',seed_index,0,0),
       ('bad_crc',seed_index[:-8]+bytes([seed_index[-8]^1])+seed_index[-7:],0,3)]
def run_case(case):
    name,index,oracle_code,rust_code=case
    f=work/(name+'.vcf.gz');f.write_bytes(source.read_bytes())
    tbi=pathlib.Path(str(f)+'.tbi');tbi.unlink(missing_ok=True)
    if index is not None:tbi.write_bytes(index)
    results=[]
    for engine,cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
        output=work/(name+'.'+engine+'.txt');output.unlink(missing_ok=True)
        r=subprocess.run(cmd+['CountVariants','-V',str(f),'-O',str(output)],capture_output=True,timeout=60)
        (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
        results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(errors='replace'),'output_hex':output.read_bytes().hex() if output.exists() else None})
    a,b=results
    def expected(result,code):
        return result['exit']==code and result['stdout']==('Tool returned:\n2\n' if code==0 else '') and result['output_hex']==('32' if code==0 else None)
    preservation=True
    if rust_code:
        output=work/(name+'.preserve.txt');output.write_bytes(b'previous\n')
        r=subprocess.run([binary,'CountVariants','-V',str(f),'-O',str(output)],capture_output=True,timeout=30)
        preservation=r.returncode==rust_code and not r.stdout and output.read_bytes()==b'previous\n'
    extension_output=work/(name+'.extension.txt');extension_output.unlink(missing_ok=True)
    extension=subprocess.run([binary,'CountVariants','-V',str(f),'-O',str(extension_output),'--rust-allow-unindexed-compressed'],capture_output=True,timeout=30)
    extension_ok=extension.returncode==0 and extension.stdout==b'Tool returned:\n2\n' and extension_output.read_bytes()==b'2'
    exact=all(a[k]==b[k] for k in ['exit','stdout','output_hex'])
    result={'case':name,'index_sha256':hashlib.sha256(index).hexdigest() if index is not None else None,
            'results':results,'exact_match':exact,'classification':'exact' if exact else 'stricter_index_validation',
            'output_preserved_on_rust_error':preservation,'explicit_extension_pass':extension_ok,
            'pass':expected(a,oracle_code) and expected(b,rust_code) and preservation and extension_ok}
    print(name,result['pass'],result['classification'],flush=True)
    return result
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run_case,cases))
(root/'docs/index-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report),report
