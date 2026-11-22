#!/usr/bin/env python3
"""Build the exact milestone-106 tree without touching the current working source."""
import pathlib,subprocess,tempfile,tarfile,io,json,hashlib,shutil
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';W.mkdir(exist_ok=True)
TREE='ff95a8a93572f7dac4d93a32ff5718ca4ac1fabc'
archive=subprocess.check_output(['git','archive',TREE],cwd=R)
with tempfile.TemporaryDirectory(prefix='caller-baseline-',dir=W) as tmp:
 tmp=pathlib.Path(tmp)
 with tarfile.open(fileobj=io.BytesIO(archive)) as tar:tar.extractall(tmp,filter='data')
 cmd=[R/'scripts/cargo-local','test','--manifest-path',tmp/'Cargo.toml','--target-dir',tmp/'target','--release','--locked','--test','bam_ownership_audit','--no-run','--message-format=json']
 p=subprocess.run(list(map(str,cmd)),cwd=R,text=True,capture_output=True,check=True)
 (W/'shared-caller-baseline-build.jsonl').write_text(p.stdout)
 b=next(x['executable'] for x in map(json.loads,p.stdout.splitlines()) if x.get('executable') and x['target']['name']=='bam_ownership_audit')
 out=W/'milestone106-ownership-audit';shutil.copy2(b,out)
 result=dict(remote_commit='300e0bf963b80fd02ffe8ec3adc035ab1a3ef9d9',source_tree=TREE,executable_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),isolated_build=True,toolchain=subprocess.check_output([R/'scripts/cargo-local','--version'],text=True).strip())
 (W/'shared-caller-baseline.json').write_text(json.dumps(result,indent=2)+'\n')
print('Built verified milestone-106 tree in isolated temporary directory')
