#!/usr/bin/env python3
"""Restore the pinned official reference binary; validate before extracting."""
import hashlib,json,pathlib,urllib.request,zipfile
p=pathlib.Path(__file__).resolve().parents[1]
lock=json.loads((p/'docs/upstream-lock.json').read_text())
d=p/'upstream';d.mkdir(exist_ok=True)
f=d/'gatk-4.7.0.0.zip'
if not f.exists():
    urllib.request.urlretrieve('https://github.com/broadinstitute/gatk/releases/download/4.7.0.0/gatk-4.7.0.0.zip',f)
assert hashlib.file_digest(f.open('rb'),'sha256').hexdigest()==lock['release_zip_sha256'], 'reference zip hash mismatch'
with zipfile.ZipFile(f) as z:
    z.extract('gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar',d)
print('Reference restored and archive hash verified')
