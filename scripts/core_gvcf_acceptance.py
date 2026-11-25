#!/usr/bin/env python3
"""Independent existing native merge/joint admission, with untouched synthetic gVCFs.

No new caller entrance, paired writes or multi-site BAM integration. Original Java
is an oracle only. Rust runs with empty PATH. Record equality is not header equality.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import pysam

R = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--fixture', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
F, O = a.fixture.resolve(), a.out.resolve()
O.mkdir(parents=True, exist_ok=False)
J = R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
PIN = json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(J) == PIN
report = {'jar_sha256': PIN, 'synthetic_only': True, 'rust_runtime_PATH': '', 'cases': [], 'guards': []}
def run(cmd, rust=False):
    q = subprocess.run(list(map(str, cmd)), capture_output=True, text=True,
                       env={'PATH': ''} if rust else None, timeout=180)
    return q

def java(tool, d, *args):
    cmd = ['java', '-XX:-UsePerfData', '-Xmx512m', '-jar', J, tool, '-R', F/'ref.fa', *args]
    q = run(cmd)
    (d/(tool+'.stderr')).write_text(q.stderr)
    assert q.returncode == 0, (tool, q.stderr[-3000:])
    return {'command': list(map(str, cmd)), 'exit': q.returncode}

def rows(path):
    return [x for x in path.read_text().splitlines() if not x.startswith('#')]

def header_difference(lines):
    return {'count': len(lines), 'sha256': hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
            'source_lines': [x for x in lines if x.startswith('##source=')]}

def compare(actual, original):
    ar, er = rows(actual), rows(original)
    first = next(({'row_index': i, 'rust': x, 'original': y} for i, (x, y) in enumerate(zip(ar, er)) if x != y), None)
    if not first and len(ar) != len(er):
        first = {'row_index': min(len(ar), len(er)), 'rust_rows': len(ar), 'original_rows': len(er)}
    ah = [x for x in actual.read_text().splitlines() if x.startswith('#')]
    eh = [x for x in original.read_text().splitlines() if x.startswith('#')]
    return {'all_data_rows_exact': ar == er, 'rust_rows': len(ar), 'original_rows': len(er),
            'rust_sha256': sha(actual), 'original_sha256': sha(original), 'first_difference': first,
            'headers_identical': ah == eh,
            'rust_only_headers': header_difference(sorted(set(ah)-set(eh))),
            'original_only_headers': header_difference(sorted(set(eh)-set(ah)))}

def native(cmd, dest, original):
    q = run(cmd, True)
    result = {'command': list(map(str,cmd)), 'exit': q.returncode, 'stderr': q.stderr.strip()}
    if q.returncode == 0:
        result.update(compare(dest, original))
    else:
        assert q.returncode == 2 and not dest.exists(), result
        result['output_absent'] = True
    return result

source_hashes = {str(F/n): sha(F/n) for n in ['ref.fa','A.bam','B.bam','A.g.vcf','B.g.vcf','joined.g.vcf','calls.vcf']}
for case in ['covered_reference', 'zero_depth_reference', 'coverage_gap_at_snp', 'coverage_gap_double_depth']:
    d = O/case
    d.mkdir()
    a_input = F/'A.g.vcf'
    b_bam, b_input = F/'B.bam', F/'B.g.vcf'
    if case != 'covered_reference':
        b_bam, b_input = d/'B.bam', d/'B.g.vcf'
        with pysam.AlignmentFile(str(F/'B.bam'), 'rb') as template:
            with pysam.AlignmentFile(str(b_bam), 'wb', header=template.header) as target:
                if case.startswith('coverage_gap'):
                    with pysam.FastaFile(str(F/'ref.fa')) as fa:
                        for i, pos in enumerate(list(range(340,352)) + list(range(490,502))):
                            r = pysam.AlignedSegment(template.header)
                            r.query_name = f'gap{i:03}'
                            r.flag = 0
                            r.reference_id = 0
                            r.reference_start = pos
                            r.mapping_quality = 60
                            r.cigarstring = '60M'
                            r.query_sequence = fa.fetch('chr1',pos,pos+60)
                            r.query_qualities = [40]*60
                            r.set_tag('RG','r')
                            target.write(r)
                            if case == 'coverage_gap_double_depth':
                                r.query_name += '_second'
                                target.write(r)
        pysam.index(str(b_bam))
        java('HaplotypeCaller', d, '-I', b_bam, '-L', 'chr1:300-560', '-ERC', 'GVCF', '-O', b_input)
    native_inputs = [a_input,b_input]
    untouched = {str(x): sha(x) for x in native_inputs}
    item = {'case': case, 'untouched_original_input_hashes': untouched,
            'original_sample_rows': [rows(x) for x in native_inputs], 'orders': []}
    # Existing isolated caller/reference components only. No combined BAM entrance.
    item['single_sample_components'] = []
    for i, (bam, original) in enumerate([(F/'A.bam',a_input),(b_bam,b_input)]):
        dest = d/f'rust-sample-{i}.g.vcf'
        cmd = [R/'target/debug/examples/isolated_snp_gvcf_dev',bam,F/'ref.fa','chr1:300-560',dest] if i == 0 else [R/'target/debug/examples/reference_only_bam_dev','blocks',bam,F/'ref.fa','chr1',300,560,dest]
        item['single_sample_components'].append(native(cmd,dest,original))
    for order in [(0,1),(1,0)]:
        od = d/('order'+''.join(map(str,order)))
        od.mkdir()
        inputs = [native_inputs[i] for i in order]
        merged, final = od/'original.g.vcf', od/'original.vcf'
        java('CombineGVCFs',od,*[v for x in inputs for v in ['-V',x]],'-O',merged)
        java('GenotypeGVCFs',od,'-V',merged,'-O',final)
        rm, rj = od/'rust.g.vcf', od/'rust.vcf'
        mc = [R/'target/debug/examples/native_combine_gvcfs_dev',F/'ref.fa',*inputs,rm]
        jc = [R/'target/debug/examples/native_joint_profiles_dev','snp',F/'ref.fa',*inputs,rj]
        m = native(mc,rm,merged)
        j = native(jc,rj,final)
        downstream = None
        if m['exit'] == 0:
            downstream_file = od/'rust-merge-original-genotype.vcf'
            java('GenotypeGVCFs',od,'-V',rm,'-O',downstream_file)
            downstream = compare(downstream_file,final)
        item['orders'].append({'order':order,'merge':m,'joint_from_original_gvcfs':j,
                               'original_on_rust_merge':downstream,'original_merged_rows':rows(merged),'original_final_rows':rows(final)})
        # These tests freeze present behavior, whether successful or explicit rejection.
        for label, cmd, dest in [('merge',mc,rm),('joint',jc,rj)]:
            guard = od/(label+'-existing.vcf' if label=='joint' else label+'-existing.g.vcf')
            guard.write_text('preserve\n')
            q=run([*cmd[:-1],guard],True)
            assert q.returncode==2 and guard.read_text()=='preserve\n'
            report['guards'].append({'case':case,'order':order,'kind':label+'_no_overwrite'})
    assert untouched == {str(x):sha(x) for x in native_inputs}
    assert all(x['exit'] == 0 and x['all_data_rows_exact'] for x in item['single_sample_components']), item
    for comparison in item['orders']:
        assert comparison['merge']['exit'] == 0 and comparison['merge']['all_data_rows_exact'], comparison
        assert comparison['original_on_rust_merge']['all_data_rows_exact'], comparison
        genotype = comparison['joint_from_original_gvcfs']
        if case == 'covered_reference':
            assert genotype['exit'] == 0 and genotype['all_data_rows_exact'], genotype
        else:
            assert genotype['exit'] == 2 and 'native joint requires DP 1..200' in genotype['stderr'], genotype
    report['cases'].append(item)
    (O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(case,[(x['merge']['exit'],x['joint_from_original_gvcfs']['exit']) for x in item['orders']],flush=True)
assert source_hashes == {x:sha(Path(x)) for x in source_hashes}
# Last input is malformed: neither earlier valid rows nor an existing result may be published/changed.
bad=O/'late-invalid.g.vcf'
bad.write_text((F/'B.g.vcf').read_text()+'chr1\t561\tbad\n')
for name, exe, args, suffix in [('merge','native_combine_gvcfs_dev',[],'.g.vcf'),('joint','native_joint_profiles_dev',['snp'],'.vcf')]:
    for existing in [False,True]:
        dest=O/f'bad-{name}-{existing}{suffix}'
        if existing:dest.write_text('preserve\n')
        before={str(x.relative_to(O)):sha(x) for x in O.rglob('*') if x.is_file()}
        q=run([R/'target/debug/examples'/exe,*args,F/'ref.fa',F/'A.g.vcf',bad,dest],True)
        after={str(x.relative_to(O)):sha(x) for x in O.rglob('*') if x.is_file()}
        assert q.returncode==2 and before==after,(name,q.stderr)
        report['guards'].append({'kind':name+'_late_invalid','existing':existing,'stderr':q.stderr.strip()})
# Perturb copies, never the original producer files. These are schema/shape
# counterexamples, separately labeled from untouched original end-to-end inputs.
gap = (O/'coverage_gap_at_snp/B.g.vcf').read_text()
last = [x for x in gap.splitlines() if not x.startswith('#')][-1]
assert last.endswith('0/0:6:0:2:0,0,0'), last
bad_tails = {
    'depth_over_budget': gap.replace(last,last.replace('0/0:6:0:2:', '0/0:201:0:2:')),
    'minimum_above_median': gap.replace(last,last.replace('0/0:6:0:2:', '0/0:6:0:7:')),
    'nonflat_zero_gq': gap.replace(last,last.replace(':0,0,0', ':0,1,0')),
    'flat_nonzero_gq': gap.replace(last,last.replace('0/0:6:0:2:', '0/0:6:1:2:')),
    'not_terminal': gap.replace(last,last.replace('END=560','END=559')) +
        'chr1\t560\t.\t' + (F/'ref.fa').read_text().split('\n',1)[1].replace('\n','')[559] +
        '\t<NON_REF>\t.\t.\tEND=560\tGT:DP:GQ:MIN_DP:PL\t0/0:0:0:0:0,0,0\n',
}
for label, text in bad_tails.items():
    bad = O/(label+'.g.vcf')
    bad.write_text(text)
    for exe, prefix, suffix in [('native_combine_gvcfs_dev',[],'.g.vcf'), ('native_joint_profiles_dev',['snp'],'.vcf')]:
        for existing in [False, True]:
            dest=O/(label+exe+str(existing)+suffix)
            if existing: dest.write_text('preserve\n')
            before={str(x.relative_to(O)):sha(x) for x in O.rglob('*') if x.is_file()}
            q=run([R/'target/debug/examples'/exe,*prefix,F/'ref.fa',F/'A.g.vcf',bad,dest],True)
            assert q.returncode==2, (label,q.stderr)
            assert before=={str(x.relative_to(O)):sha(x) for x in O.rglob('*') if x.is_file()}
            report['guards'].append({'kind':'mutated_original_tail','mutation':label,'entry':exe,'existing':existing,'stderr':q.stderr.strip()})
report['input_files_unchanged']=True
report['source_inputs_sha256']=source_hashes
report['scope']='Two original diploid synthetic gVCFs, one isolated SNP, reference coverage or zero/gap evidence. All-record comparisons, truthful nonidentical headers. No admission expansion or pending BAM integration.'
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print('complete',len(report['cases']),'cases',len(report['guards']),'guards')
