#!/usr/bin/env python3
"""Fresh official toolchain and dependency caches, then independent executable acceptance."""
import pathlib,tempfile,subprocess,os,json,tarfile,io,hashlib,sys
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';W.mkdir(exist_ok=True)
VERSION='1.100.0';BASE='2abea0b2c04694ff93ec1f320d7ab526580fb653'
result=dict(stage=112,source_tree=BASE,requested_rust=VERSION,initial_toolchain_cache_empty=True,initial_dependency_cache_empty=True,initial_target_empty=True,bootstrap='existing rustup executable only; no installed toolchain or crate cache copied',public_CLI_registered=False)
with tempfile.TemporaryDirectory(prefix='gatk-rs-cold-build-') as tmp:
 root=pathlib.Path(tmp);source=root/'source';source.mkdir();cargo_home=root/'cargo';rustup_home=root/'rustup';cargo_home.mkdir();rustup_home.mkdir()
 with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive',BASE],cwd=R))) as tar:tar.extractall(source,filter='data')
 assert not any((source/p).exists() for p in ['.cargo','.rustup','target'])
 for parent in source.parents:
  assert not any((parent/'.cargo'/p).exists() for p in ['config','config.toml']), 'ancestor Cargo configuration'
 result['outside_repository']=not source.is_relative_to(R)
 result['lockfile_sha256']=hashlib.sha256((source/'Cargo.lock').read_bytes()).hexdigest()
 env={k:v for k,v in os.environ.items() if not k.startswith(('CARGO_','RUST','GATK_RS_'))};env.update(CARGO_HOME=str(cargo_home),RUSTUP_HOME=str(rustup_home),CARGO_HTTP_TIMEOUT='30',CARGO_NET_RETRY='0')
 def execute(label,args,timeout=240):
  try:
   p=subprocess.run(list(map(str,args)),cwd=source,env=env,capture_output=True,text=True,timeout=timeout);code=p.returncode;out=p.stdout+p.stderr
  except subprocess.TimeoutExpired as e:code=None;out='wall timeout'
  (W/f'cold-build-{label}.log').write_text(out)
  result[label]=dict(exit=code,log=out[-12000:]);return code==0
 if execute('toolchain',[R/'.cargo/bin/rustup','toolchain','install',VERSION,'--profile','minimal','--no-self-update']):
  binaries=rustup_home/'toolchains'/f'{VERSION}-x86_64-unknown-linux-gnu/bin';assert (binaries/'cargo').is_file()
  env['PATH']=str(binaries)+':/usr/bin:/bin';env['CARGO_TARGET_DIR']=str(root/'target')
  result['rustc']=subprocess.check_output([binaries/'rustc','--version','--verbose'],env=env,text=True)
  result['cargo']=subprocess.check_output([binaries/'cargo','--version'],env=env,text=True).strip()
  if execute('build',['cargo','build','--release','--locked','--example','bounded_caller_dev']):
   exe=root/'target/release/examples/bounded_caller_dev';result['binary_sha256']=hashlib.sha256(exe.read_bytes()).hexdigest()
   report=R/'docs/developer-entry-results.json';before=report.read_bytes()
   try:
    p=subprocess.run([sys.executable,R/'scripts/developer_entry_audit.py','--executable',exe],cwd=R,capture_output=True,text=True,timeout=240)
    (W/'cold-build-acceptance.log').write_text(p.stdout+p.stderr);result['acceptance_exit']=p.returncode
    if p.returncode==0:result['acceptance']=json.loads(report.read_text())
    else:result['acceptance_error']=(p.stdout+p.stderr)[-4000:]
   finally:report.write_bytes(before)
result['temporary_tree_removed_after_run']=not root.exists()
(R/'docs/cold-build-results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['acceptance','rustc','toolchain','build']},indent=2))
if result.get('acceptance_exit')!=0:raise SystemExit(1)
