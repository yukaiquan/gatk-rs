#!/usr/bin/env python3
"""Materialize hash-pinned original sources under ignored test work directories."""
import pathlib,json,hashlib,urllib.request
R=pathlib.Path(__file__).resolve().parents[1]
for entry in json.loads((R/'docs/shared-domains-source.json').read_text())['sources']:
 path=R/entry['local']
 assert path.resolve().is_relative_to((R/'tests/work').resolve())
 if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest()==entry['sha256']:continue
 assert entry['url'].startswith('https://raw.githubusercontent.com/broadinstitute/gatk/4.7.0.0/')
 data=urllib.request.urlopen(entry['url'],timeout=60).read()
 assert hashlib.sha256(data).hexdigest()==entry['sha256'],entry['url']
 path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
print('pinned original source hashes verified')
