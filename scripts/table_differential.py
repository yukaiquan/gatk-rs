#!/usr/bin/env python3
"""Pinned GATK comparison of table bytes, stdout, exit status; logs errors separately."""
import concurrent.futures, hashlib, json, pathlib, subprocess
root = pathlib.Path(__file__).resolve().parents[1]
work = root / 'tests/work/table'; work.mkdir(parents=True, exist_ok=True)
jar = root / 'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'), 'sha256').hexdigest() == json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b = subprocess.run([str(root/'scripts/cargo-local'), 'build', '--locked', '--message-format=json'], cwd=root, capture_output=True, text=True, check=True)
binary = next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
header = '##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n##FILTER=<ID=Low,Description="low">\n##FILTER=<ID=Other,Description="other">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
rows = '1\t1\t.\ta\tc,g\t.\t.\t.\n1\t2\tx\tA\t.\t20\tPASS\t.\n1\t3\ty\tG\tT\t30\tOther;Low\t.\n'
fields = sum((['-F', f] for f in ['CHROM','POS','ID','REF','ALT','FILTER']), [])
cases = [
 ('standard', rows, fields, 0),
 ('filtered', rows, fields + ['--show-filtered'], 0),
 ('filtered_false', rows, fields + ['--show-filtered','false'], 0),
 ('raw_true', rows, fields + ['-raw','true'], 0),
 ('order_duplicates', rows, ['--fields','ALT','-F','POS','-F','POS'], 0),
 ('empty', '', fields, 0),
 ('all_filtered', rows.splitlines(True)[2], fields, 0),
 ('symbolic', '1\t04\tsv\ta\t<DEL>,*\t.\tPASS\t.\n', fields, 0),
 ('duplicate_filters', '1\t4\tx\tA\tT\t.\tOther;Low;Low\t.\n', fields+['--show-filtered'], 0),
 ('sample_columns', rows, fields, 0),
 ('crlf', rows, fields, 0),
 ('bad_position', rows + '1\tbad\t.\tA\tT\t.\tPASS\t.\n', fields, 3),
 ('bad_ref', rows + '1\t4\t.\tZ\tT\t.\tPASS\t.\n', fields, 3),
 ('truncated', rows + '1\t4\t.\tA\n', fields, 3),
 ('missing_input', rows, fields, 2),
 ('missing_output', rows, fields, 1),
]
def run(case):
 name, rows, args, code = case
 data = header + rows
 if name == 'sample_columns':
  data = header.rstrip('\n') + '\tFORMAT\tsample\n' + ''.join(r+'\tGT\t0/1\n' for r in rows.splitlines())
 if name == 'crlf': data = data.replace('\n', '\r\n')
 source = work/(name+'.vcf'); source.write_bytes(data.encode())
 if name == 'missing_input': source.unlink(missing_ok=True)
 results=[]
 for engine, cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.tsv'); out.unlink(missing_ok=True)
  call=cmd+['VariantsToTable','-V',str(source)]+([] if name=='missing_output' else ['-O',str(out)])+args
  r=subprocess.run(call,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output':out.read_text() if out.exists() else None,'error_diagnostic':next((l for l in r.stderr.decode(errors='replace').splitlines() if l.startswith('ERROR:') or 'Exception' in l or 'A USER ERROR' in l), None) if r.returncode else None})
 exact=all(results[0][k]==results[1][k] for k in ['exit','stdout','output'])
 good=all(r['exit']==code and r['stdout']=='' and (not code or r['error_diagnostic']) for r in results)
 if code==0: good=good and exact
 preserved=None
 if code and name!='missing_output':
  out=work/(name+'.preserve');out.write_bytes(b'old\n')
  r=subprocess.run([binary,'VariantsToTable','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=30)
  preserved=r.returncode==code and out.read_bytes()==b'old\n';good=good and preserved
 row={'case':name,'results':results,'exact_match':exact,'classification':'exact' if exact else 'failure_output_preservation_difference','output_preserved':preserved,'pass':good}
 print(name,good,row['classification'],flush=True);return row
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool: report=list(pool.map(run,cases))
(root/'docs/table-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report), report
