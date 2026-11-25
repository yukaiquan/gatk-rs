#!/usr/bin/env python3
"""Install the committed binary with cold Cargo caches; run detached, empty-PATH acceptance."""
import argparse, concurrent.futures, gzip, hashlib, io, json, os
import pathlib, shutil, subprocess, tarfile, tempfile
R = pathlib.Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('--toolchain-bin', type=pathlib.Path, required=True)
p.add_argument('--baseline', type=pathlib.Path, required=True)
p.add_argument('--out', type=pathlib.Path, required=True)
a = p.parse_args()
O = a.out.resolve(); O.mkdir(parents=True, exist_ok=False)
B = a.baseline.resolve(); tool = a.toolchain_bin.resolve()
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
report = {'source_commit': subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip(),
          'compiler_reused': True, 'cold_dependency_and_target': True, 'cases': [], 'guards': [], 'races': []}
try:
    with tempfile.TemporaryDirectory(prefix='gatk-workflow-install-') as tmp:
        root = pathlib.Path(tmp); source = root/'source'; source.mkdir()
        with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive',report['source_commit']],cwd=R))) as archive:
            archive.extractall(source, filter='data')
        assert not any((source/x).exists() for x in ['.cargo','.rustup','target'])
        for parent in [source,*source.parents]:
            assert not any((parent/'.cargo'/x).exists() for x in ['config','config.toml'])
        env = os.environ.copy()
        for name in ['RUSTC_WRAPPER','RUSTC_WORKSPACE_WRAPPER','RUSTFLAGS','CARGO_ENCODED_RUSTFLAGS']:
            assert not env.get(name), 'compiler override: '+name
        env.update(CARGO_HOME=str(root/'cargo-home'), CARGO_TARGET_DIR=str(root/'target'), PATH=str(tool)+':/usr/bin:/bin')
        report['cargo'] = subprocess.check_output([tool/'cargo','--version'],env=env,text=True).strip()
        report['rustc'] = subprocess.check_output([tool/'rustc','--version','--verbose'],env=env,text=True)
        report['lockfile_sha256'] = sha(source/'Cargo.lock')
        command = ['cargo','install','--path',str(source),'--locked','--root',str(root/'install'),'--bin','gatkrs']
        report['install_command'] = command
        q = subprocess.run(command,cwd=source,env=env,capture_output=True,text=True,timeout=300)
        report['install_exit'] = q.returncode; (O/'install.log').write_text(q.stdout+q.stderr)
        assert q.returncode == 0, 'cold install failed; no cache/network fallback'
        assert sha(source/'Cargo.lock') == report['lockfile_sha256']
        exe = root/'install/bin/gatkrs'; report['binary_sha256'] = sha(exe)
        assert sorted(x.name for x in (root/'install/bin').iterdir()) == ['gatkrs']
        report['sole_installed_binary'] = 'gatkrs'
        report['downloaded_crates'] = sorted(x.name for x in (root/'cargo-home/registry/cache').glob('*/*.crate'))
        runtime = root/'runtime'; runtime.mkdir(); inputs = runtime/'inputs'; inputs.mkdir()
        baseline = json.loads((B/'results.json').read_text())
        assert baseline['jar_sha256'] == json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
        for f in B.iterdir():
            if f.is_file() and f.name != 'results.json': shutil.copyfile(f,inputs/f.name)
        shutil.rmtree(source); shutil.rmtree(root/'target'); shutil.rmtree(root/'cargo-home')
        report['source_build_cache_removed_before_runtime'] = True
        def run(args):
            return subprocess.run([str(exe),*args],cwd=runtime,env={'PATH':''},capture_output=True,text=True,timeout=120)
        help_result=run(['--help']);version_result=run(['--version'])
        assert help_result.returncode==0 and help_result.stdout.startswith('gatkrs ') and 'Usage: gatkrs ' in help_result.stdout
        assert version_result.returncode==0 and version_result.stdout.startswith('gatkrs ')
        report['version']=version_result.stdout.strip();report['help_name_verified']=True
        profiles = {'overlap':(['chr2:8-12','chr2:10-21','chr1:9-11'],False), 'multi':(['chr2:10-20','chr1:10-30'],True), 'whole':([],False)}
        for i,c in enumerate(baseline['cases']):
            intervals,show = profiles[c['profile']]
            args = ['RustVcfWorkflow','-V','inputs/'+c['input'],'-O','result-'+str(i),'--sample','z','--sample','a']
            for interval in intervals: args += ['--interval',interval]
            if show: args += ['--show-filtered']
            q = run(args); assert q.returncode == 0, q.stderr
            out = runtime/('result-'+str(i))
            assert gzip.decompress((out/'selected.vcf.gz').read_bytes()).decode() == c['vcf']
            assert (out/'alleles.tsv').read_text() == c['tsv']
            q = run(['ValidateVariants','-V',str(out/'selected.vcf.gz'),'-Xtype','REF','-Xtype','IDS']); assert q.returncode == 0,q.stderr
            before = {x.name:sha(x) for x in out.iterdir()}
            assert run(args).returncode == 2
            assert before == {x.name:sha(x) for x in out.iterdir()}
            report['cases'].append({'case':c['input']+'/'+c['profile'],'original_vcf_tsv_exact':True,'indexed_validation':True,'no_overwrite':True})
        args = ['RustVcfWorkflow','-V','inputs/mixed.vcf.gz','--sample','a','--sample','z']
        for name in ['empty-directory','missing-sample','missing-parent']:
            out = runtime/name
            if name == 'empty-directory': out.mkdir()
            extra = ['--sample','absent'] if name == 'missing-sample' else []
            dest = str(out/'result') if name == 'missing-parent' else str(out)
            q = run([*args,'-O',dest,*extra]); assert q.returncode != 0 and not q.stdout
            if name == 'empty-directory': assert out.is_dir() and not list(out.iterdir())
            else: assert not out.exists()
            assert not list(runtime.glob('.gatk-workflow-stage-*'))
            report['guards'].append(name)
        for i in range(8):
            dest = runtime/('race-'+str(i))
            with concurrent.futures.ThreadPoolExecutor(2) as pool:
                runs = list(pool.map(lambda _:run([*args,'-O',str(dest)]),range(2)))
            assert sorted(q.returncode for q in runs) == [0,2]
            expected = next(c for c in baseline['cases'] if c['input']=='mixed.vcf.gz' and c['profile']=='whole')
            assert (dest/'alleles.tsv').read_text() == expected['tsv']
            assert not list(runtime.glob('.gatk-workflow-stage-*'))
            report['races'].append({'case':i,'one_winner':True,'cleanup':True})
        # Checked-in, human-runnable example; every stage uses the installed binary.
        shutil.copyfile(R/'tests/fixtures/workflow-demo/cohort.vcf', runtime/'demo.vcf')
        q = run(['VariantFiltration','-V','demo.vcf','-O','demo.vcf.gz','--filter-expression','QUAL < 0.1','--filter-name','BelowThreshold','-OVI','false','--add-output-vcf-command-line','false'])
        assert q.returncode == 0, q.stderr
        q = run(['IndexFeatureFile','-I','demo.vcf.gz']); assert q.returncode == 0, q.stderr
        q = run(['RustVcfWorkflow','-V','demo.vcf.gz','-O','demo-result','--sample','z','--sample','a','--interval','chr2:8-12','--interval','chr2:10-21','--interval','chr1:9-11'])
        assert q.returncode == 0, q.stderr
        assert (runtime/'demo-result/alleles.tsv').read_bytes() == (R/'tests/fixtures/workflow-demo/expected.tsv').read_bytes()
        report['checked_in_demo_empty_PATH'] = True
        q=run(['IndexFeatureFile','-I','demo.vcf.gz','-O','standalone.csi','--rust-index-format','CSI']);assert q.returncode==0,q.stderr
        assert gzip.decompress((runtime/'standalone.csi').read_bytes()).startswith(b'CSI\x01')
        q=run(['RustVcfWorkflow','-V','demo.vcf.gz','-O','csi-result','--sample','z','--sample','a','--interval','chr2:8-12','--interval','chr2:10-21','--interval','chr1:9-11','--rust-stream-output','true','--rust-index-format','CSI']);assert q.returncode==0,q.stderr
        assert {f.name for f in (runtime/'csi-result').iterdir()}=={'selected.vcf.gz','selected.vcf.gz.csi','alleles.tsv','run.txt'}
        assert (runtime/'csi-result/alleles.tsv').read_bytes()==(R/'tests/fixtures/workflow-demo/expected.tsv').read_bytes()
        report['installed_CSI_generation_and_workflow']=True
        report['success'] = True
        report['oracle_note'] = 'Stored pinned GATK 4.7.0.0 full ordered VCF/TSV; original not rerun in this installation audit'
        report['runtime_environment'] = {'PATH':''}
except Exception as e:
    report['success'] = False; report['failure'] = str(e)
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'success':report['success'],'cases':len(report['cases']),'guards':len(report['guards']),'races':len(report['races']),'failure':report.get('failure')}))
raise SystemExit(0 if report['success'] else 1)
