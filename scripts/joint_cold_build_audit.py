#!/usr/bin/env python3
"""Independent single-SNP cold-dependency/target build; never modifies caller admission."""
import argparse,pathlib,subprocess,os,json,hashlib,tarfile,io,tempfile
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--toolchain-bin',required=True,type=pathlib.Path);p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve();tool=a.toolchain_bin.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip();tree=subprocess.check_output(['git','rev-parse','HEAD^{tree}'],cwd=R,text=True).strip()
report={'source_commit':commit,'source_tree':tree,'scope':'single-SNP rust_joint_dev only; two-site joint integration untouched','compiler_reused':True,'compiler_note':'Existing installed standard compiler; no fresh toolchain installation claimed','dependency_cache_initially_empty':True,'target_initially_empty':True,'runtime_checks':[],'guards':[]}
success=False
try:
 with tempfile.TemporaryDirectory(prefix='gatk-single-joint-cold-') as tmp:
  root=pathlib.Path(tmp);source=root/'source';source.mkdir();cache=root/'cargo-home';cache.mkdir();target=root/'target';target.mkdir();runtime=root/'runtime';runtime.mkdir()
  with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive',commit],cwd=R))) as archive:archive.extractall(source,filter='data')
  assert not any((source/x).exists() for x in ['.cargo','.rustup','target'])
  for parent in [source,*source.parents]:assert not any((parent/'.cargo'/n).exists() for n in ['config','config.toml']), 'inherited Cargo configuration; audit stops'
  assert not list(cache.iterdir()) and not list(target.iterdir())
  env=os.environ.copy()
  for name in ['RUSTC_WRAPPER','RUSTC_WORKSPACE_WRAPPER','RUSTFLAGS','CARGO_ENCODED_RUSTFLAGS','CARGO_BUILD_RUSTC_WRAPPER']:
   assert not env.get(name),'nonstandard compiler wrapper/flags; audit stops'
  env.update(CARGO_HOME=str(cache),CARGO_TARGET_DIR=str(target),PATH=str(tool)+':/usr/bin:/bin')
  report['lockfile_sha256']=sha(source/'Cargo.lock');report['rustc']=subprocess.check_output([tool/'rustc','--version','--verbose'],env=env,text=True);report['cargo']=subprocess.check_output([tool/'cargo','--version'],env=env,text=True).strip()
  command=['cargo','build','--release','--locked','--example','rust_joint_dev'];report['build_command']=command
  # Keep inherited network/proxy/offline settings. No mirror/cache/vendor fallback.
  try:
   built=subprocess.run(command,cwd=source,env=env,capture_output=True,text=True,timeout=240);log=built.stdout+built.stderr;report['build_exit']=built.returncode
  except subprocess.TimeoutExpired as e:
   log='build exceeded 240s; no fallback attempted';report['build_exit']=None
  (O/'build.log').write_text(log);report['build_log']=log
  if report['build_exit']!=0:raise RuntimeError('cold build failed; registry/network settings not changed and no warm-cache fallback attempted')
  assert sha(source/'Cargo.lock')==report['lockfile_sha256'];exe=target/'release/examples/rust_joint_dev';report['binary_sha256']=sha(exe)
  report['downloaded_crates']=sorted(x.name for x in (cache/'registry/cache').glob('*/*.crate'))
  def run(args):return subprocess.run([str(exe),*map(str,args)],cwd=runtime,env={'PATH':''},capture_output=True,text=True,timeout=120)
  def snapshot():return {str(x.relative_to(runtime)):sha(x) for x in runtime.rglob('*') if x.is_file()}
  def reject(name,args):
   before=snapshot();q=run(args);assert q.returncode==2 and not q.stdout and snapshot()==before,(name,q.returncode,q.stderr);report['guards'].append({'case':name,'error':q.stderr.strip()})
  baseline=json.loads((F/'results.json').read_text())
  for contributors in [1,2]:
   f=F/f'n5_c{contributors}';ref=f/'ref.fa';bams=[f/(n+'.bam') for n in ['Z','M','H','D','A']];expected=next(x for x in baseline['families'] if x['case']==f'n5_c{contributors}')
   for path,digest in expected['hashes'].items():assert sha(pathlib.Path(path))==digest,'prepared input/oracle hash mismatch'
   native=f/'01234.original.joint.vcf';original_rows=[l for l in native.read_text().splitlines() if not l.startswith('#')];assert original_rows==expected['comparisons'][0]['final_rows']
   dest=runtime/f'c{contributors}.vcf';args=['bam',ref,dest,'chr1:301-750','--contributors',contributors,*bams];q=run(args);assert q.returncode==0,(contributors,q.stderr)
   rows=[l for l in dest.read_text().splitlines() if not l.startswith('#')];assert rows==original_rows,(contributors,rows,original_rows)
   report['runtime_checks'].append({'samples':5,'contributors':contributors,'runtime_environment':{'PATH':''},'working_directory_initially_empty':contributors==1,'rows':rows,'original_rows_exact':True,'original_vcf_sha256':sha(native),'input_hashes':{str(x):sha(x) for x in [ref,*bams]},'output_sha256':sha(dest)})
   reject(f'c{contributors}-existing',args)
   for suffix in ['.idx','.tbi','.csi']:
    out=runtime/f'c{contributors}{suffix}.vcf';pathlib.Path(str(out)+suffix).write_text('preserve\n');reject(f'c{contributors}{suffix}',['bam',ref,out,*args[3:]])
   reject(f'c{contributors}-missing-parent',['bam',ref,runtime/'absent'/f'c{contributors}.vcf',*args[3:]])
   reject(f'c{contributors}-gzip',['bam',ref,runtime/f'c{contributors}.vcf.gz',*args[3:]])
   bad=runtime/f'c{contributors}-bad.bam';bad.write_bytes(bams[-1].read_bytes()[:90])
   for existing in [False,True]:
    out=runtime/f'c{contributors}-bad-{existing}.vcf'
    if existing:out.write_text('preserve\n')
    reject(f'c{contributors}-late-bam-{existing}',['bam',ref,out,'chr1:301-750','--contributors',contributors,*bams[:-1],bad])
  report['runtime_uses_java_or_python']=False;report['oracle_note']='Complete rows from previously pinned GATK4.7.0.0 original commands; original commands are not rerun in this cold-build acceptance';success=True
 report['temporary_source_cache_target_removed']=not root.exists()
except Exception as e:report['failure']=str(e)
report['success']=success;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({'success':success,'build_exit':report.get('build_exit'),'runtime_checks':len(report['runtime_checks']),'guards':len(report['guards']),'failure':report.get('failure')}))
raise SystemExit(0 if success else 1)
