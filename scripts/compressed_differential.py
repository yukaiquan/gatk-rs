#!/usr/bin/env python3
"""Deterministic synthetic gzip/BGZF tests against the pinned GATK oracle."""
import concurrent.futures, gzip, hashlib, json, pathlib, struct, subprocess, sys, zlib
root = pathlib.Path(__file__).resolve().parents[1]
work = root / 'tests/work/compressed'; work.mkdir(parents=True, exist_ok=True)
jar = root / 'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
lock = json.loads((root/'docs/upstream-lock.json').read_text())
assert hashlib.file_digest(jar.open('rb'), 'sha256').hexdigest() == lock['local_jar_sha256']
header = b'##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
body = b'1\t1\t.\tA\tC,G\t.\tPASS\t.\n1\t2\t.\tG\tT\t.\tPASS\t.\n'
data = header + body
def bgzf_block(data):
    co = zlib.compressobj(level=6, wbits=-15)
    compressed = co.compress(data) + co.flush()
    size = 18 + len(compressed) + 8
    assert size <= 65536
    return bytes.fromhex('1f8b08040000000000ff060042430200') + struct.pack('<H', size-1) + compressed + struct.pack('<II', zlib.crc32(data), len(data))
gz = gzip.compress(data, mtime=0)
bgz = bgzf_block(data[:103]) + bgzf_block(data[103:]) + bgzf_block(b'')
bad_crc = bytearray(gz); bad_crc[-8] ^= 1
cases = [
    ('gzip', gz, 2), ('gzip_empty_records', gzip.compress(header,mtime=0), 0),
    ('gzip_members', gzip.compress(data[:103],mtime=0)+gzip.compress(data[103:],mtime=0), 2),
    ('bgzf_split_record', bgz, 2), ('bgzf_no_eof', bgz[:-28], 2),
    ('bgzf_indexed', bgz, 2), ('bgzf_no_eof_indexed', bgz[:-28], 2),
    ('gzip_bad_crc', bytes(bad_crc), None), ('gzip_truncated', gz[:-5], None),
    ('gzip_trailing_junk', gz+b'junk', None),
    ('bgzf_truncated', bgz[:45], None),
]
large = header + b''.join(f'1\t{i}\t.\tA\tC\t.\tPASS\t.\n'.encode() for i in range(1,10001))
cases.append(('bgzf_large_indexed', b''.join(bgzf_block(large[i:i+60000]) for i in range(0,len(large),60000))+bgzf_block(b''), 10000))
# --probe runs only the reference before implementation.
probe = '--probe' in sys.argv
if not probe:
    built = subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
    binary = next(json.loads(l)['executable'] for l in built.stdout.splitlines() if json.loads(l).get('executable'))
def run_case(case):
    name, payload, expected = case
    source = work/(name+'.vcf.gz'); source.write_bytes(payload)
    pathlib.Path(str(source)+'.tbi').unlink(missing_ok=True)
    if name.endswith('_indexed'):
        index = subprocess.run(['java','-jar',str(jar),'IndexFeatureFile','-I',str(source)],capture_output=True,timeout=60)
        (work/(name+'.index.stderr')).write_bytes(index.stderr)
        assert index.returncode == 0, index.stderr.decode(errors='replace')
    results=[]
    commands=[('gatk',['java','-jar',str(jar)])]
    if not probe:
        commands.append(('rust',[binary]))
        commands.append(('rust_extension',[binary]))
    for engine, cmd in commands:
        output=work/(name+'.'+engine+'.txt'); output.unlink(missing_ok=True)
        r=subprocess.run(cmd+['CountVariants','-V',str(source),'-O',str(output)]+(['--rust-allow-unindexed-compressed'] if engine=='rust_extension' else []),capture_output=True,timeout=60)
        (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
        results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(errors='replace'),'output_hex':output.read_bytes().hex() if output.exists() else None})
    record={'case':name,'input_sha256':hashlib.sha256(payload).hexdigest(),'expected_count':expected,'results':results}
    if not probe:
        a,b,extension=results
        record['exact_match']= all(a[k]==b[k] for k in ['exit','stdout','output_hex'])
        # Explicit expected differences are recorded, never counted as exact parity.
        oracle_exit = 0 if name.endswith('_indexed') else (3 if name in ['gzip_bad_crc','gzip_truncated','bgzf_truncated'] else 2)
        rust_exit = oracle_exit
        record['classification'] = 'default_exact' if record['exact_match'] else 'unexpected_default_difference'
        def expected_result(result, code, count):
            return result['exit']==code and result['stdout']==(f'Tool returned:\n{count}\n' if code==0 else '') and result['output_hex']==(str(count).encode().hex() if code==0 else None)
        record['extension_pass'] = expected_result(extension, 0 if expected is not None else 3, expected)
        record['pass'] = record['exact_match'] and expected_result(a,oracle_exit,expected) and expected_result(b,rust_exit,expected) and record['extension_pass']
    print(name,results,flush=True)
    return record
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool: report=list(pool.map(run_case,cases))
target=work/'probe.json' if probe else root/'docs/compressed-differential-results.json'
target.write_text(json.dumps(report,indent=2)+'\n')
if not probe: sys.exit(0 if all(r['pass'] for r in report) else 1)
