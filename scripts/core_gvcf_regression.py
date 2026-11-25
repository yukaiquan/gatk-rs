#!/usr/bin/env python3
"""Run unchanged independent file-mode profiles against hashed stored original rows.

No caller BAM integration; no Java rerun in this regression (the fresh core
acceptance suite separately regenerates its original comparisons).
"""
from pathlib import Path
import argparse, hashlib, json, subprocess
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
checks=[]
for folder in ['many-snp-expanded','simple-indel','overlap-native']:
    source=R/'tests/work'/folder
    manifest=json.loads((source/'prepared.json').read_text())
    for name,c in manifest.items():
        d=source/name
        for file,sha in c['hashes'].items():
            assert hashlib.sha256((d/file).read_bytes()).hexdigest()==sha,(name,file)
        profile='snp' if folder=='many-snp-expanded' else ('deletion-snp' if folder=='overlap-native' else name.split('_')[0])
        expected=[x for x in (d/'original.vcf').read_text().splitlines() if not x.startswith('#')]
        for order in ['AB','BA']:
            dest=O/(name+order+'.vcf')
            cmd=[R/'target/debug/examples/native_joint_profiles_dev',profile,d/'ref.fa',*[d/(s+'.g.vcf') for s in order],dest]
            q=subprocess.run(list(map(str,cmd)),env={'PATH':''},capture_output=True,text=True,timeout=120)
            assert q.returncode==0,(name,q.stderr)
            assert [x for x in dest.read_text().splitlines() if not x.startswith('#')]==expected,name
            before=dest.read_bytes()
            q=subprocess.run(list(map(str,cmd)),env={'PATH':''},capture_output=True,text=True,timeout=120)
            assert q.returncode==2 and dest.read_bytes()==before
            checks.append({'case':name,'profile':profile,'order':order,'rows':len(expected),'original_sha256':c['hashes']['original.vcf'],'no_overwrite':True})
(O/'results.json').write_text(json.dumps({'oracle':'Stored pinned original complete rows; all source hashes reverified; Java not rerun in this regression. Synthetic fixtures only.','checks':checks},indent=2)+'\n')
print('PASS',len(checks),'complete old profile comparisons and preservation checks')
