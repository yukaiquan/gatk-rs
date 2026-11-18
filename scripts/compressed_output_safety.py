#!/usr/bin/env python3
"""Run after compressed_differential.py and cargo build --release --locked."""
import json, pathlib, subprocess
root = pathlib.Path(__file__).resolve().parents[1]
work = root/'tests/work/compressed'
report=[]
for name in ['gzip_bad_crc','gzip_truncated','bgzf_truncated','gzip_trailing_junk']:
    source=work/(name+'.vcf.gz')
    assert source.is_file(), 'Run scripts/compressed_differential.py first'
    for extension in [False, True]:
        output=work/(name+('.extension' if extension else '.default')+'.existing.txt'); output.write_bytes(b'previous result\n')
        args=[str(root/'target/release/gatk-rust'),'CountVariants','-V',str(source),'-O',str(output)]
        if extension: args.append('--rust-allow-unindexed-compressed')
        run=subprocess.run(args,capture_output=True,timeout=30)
        unchanged=output.read_bytes()==b'previous result\n'
        expected=2 if name=='gzip_trailing_junk' and not extension else 3
        ok=run.returncode==expected and not run.stdout and unchanged
        report.append({'case':name,'extension':extension,'exit':run.returncode,'no_stdout':not bool(run.stdout),'existing_output_unchanged':unchanged,'pass':ok})
(root/'docs/compressed-output-safety-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report), report
print('8 existing-output preservation checks passed')
