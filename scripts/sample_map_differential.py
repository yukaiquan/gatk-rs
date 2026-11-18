#!/usr/bin/env python3
"""Actual Picard bridge outputs; explicitly distinguish unordered line equality."""
import concurrent.futures,gzip,hashlib,json,pathlib,struct,subprocess,zlib
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/sample-map';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
spec=json.loads((root/'tests/sample-map-cases.json').read_text())
for name,data in spec['fixtures'].items():(work/name).write_bytes(data.encode())
def block(d):
 c=zlib.compressobj(wbits=-15);c=c.compress(d)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(d),len(d))
data=spec['fixtures']['a.vcf'].encode();(work/'a.vcf.gz').write_bytes(gzip.compress(data,mtime=0));(work/'b.vcf.gz').write_bytes(block(data)+block(b''))
for name,source,extension in [('index-plain.vcf','a.vcf','.idx'),('index-gzip.vcf.gz','a.vcf.gz','.tbi'),('index-bgzf.vcf.gz','b.vcf.gz','.tbi')]:
 (work/name).write_bytes((work/source).read_bytes());pathlib.Path(str(work/name)+extension).write_bytes(b'bad-index')
indexed_data=data.replace(b'#CHROM',b'##contig=<ID=1,length=10>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM')+b'1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n'
indexed=work/'indexed.vcf.gz';indexed.write_bytes(block(indexed_data)+block(b''));pathlib.Path(str(indexed)+'.tbi').unlink(missing_ok=True)
p=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(indexed)],capture_output=True,timeout=60);assert p.returncode==0,p.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def arguments(c,out):
 paths=[str(pathlib.Path('tests/work/sample-map')/p) for p in c['inputs']];style=c.get('style','short')
 if style=='legacy':args=['INPUT='+p for p in paths]+['OUTPUT='+str(out)]
 else:args=sum(([('--INPUT' if style=='long' else '-I'),p] for p in paths),[])+([] if c['case']=='missing_output' else [('--OUTPUT' if style=='long' else '-O'),str(out)])
 return args+c.get('extra',[])
def run(c):
 results=[];name=c['case']
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.tsv');out.unlink(missing_ok=True)
  p=subprocess.run(cmd+['MakeVcfSampleNameMap']+arguments(c,out),cwd=root,capture_output=True,timeout=60);stderr=p.stderr.decode(errors='replace');(work/(name+'.'+engine+'.stderr')).write_bytes(p.stderr)
  diagnostic=next((l for l in stderr.splitlines() if l.startswith('ERROR:') or 'Exception' in l or 'was missing' in l or 'not a recognized' in l),None) if p.returncode else None
  results.append({'engine':engine,'exit':p.returncode,'stdout':p.stdout.decode(),'output':out.read_text() if out.exists() else None,'error':diagnostic,'duplicate_warning':'Duplicate sample:' in stderr})
 good=all(x['exit']==c['exit'] and x['stdout']==c['stdout'] and (not c['exit'] or bool(x['error'])) for x in results)
 expected=c['output'];expected_lines=sorted(expected.splitlines()) if expected is not None else None
 good=good and all((sorted(x['output'].splitlines()) if x['output'] is not None else None)==expected_lines for x in results)
 exact=all(results[0][k]==results[1][k] for k in ['exit','stdout','output'])
 order_only=(c['exit']==0 and len(set(c['inputs']))>1 and all(x['output'] is not None and x['output'].endswith('\n') for x in results) and sorted(results[0]['output'].splitlines(keepends=True))==sorted(results[1]['output'].splitlines(keepends=True)))
 good=good and (exact or order_only)
 if c['case'] in ['same_sample','repeat_path','many_paths']:good=good and all(x['duplicate_warning'] for x in results)
 protected=None
 if c['exit'] and name!='missing_output':
  out=work/(name+'.protected');out.write_bytes(b'old\n');p=subprocess.run([binary,'MakeVcfSampleNameMap']+arguments(c,out),cwd=root,capture_output=True,timeout=30)
  protected=p.returncode==c['exit'] and p.stdout.decode()==c['stdout'] and out.read_bytes()==b'old\n';good=good and protected
 row={'case':name,'results':results,'exact_match':exact,'classification':'exact' if exact else ('path_sort_order_difference' if order_only else 'unexpected_difference'),'output_preserved':protected,'pass':bool(good)};print(name,row['pass'],row['classification'],flush=True);return row
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,spec['cases']))
(root/'docs/sample-map-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
