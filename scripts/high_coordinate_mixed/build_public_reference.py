"""Build a separately named artificial forward-reference sample for the public CLI."""
import argparse
import hashlib
import json
from pathlib import Path
import pysam

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--fixture', type=Path, required=True)
p.add_argument('--output', type=Path, required=True)
a = p.parse_args()
f, out = a.fixture.resolve(), a.output.resolve()
locks = json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name, expected in locks['inputs'].items():
    assert hashlib.sha256((f/name).read_bytes()).hexdigest() == expected, name
out.mkdir(exist_ok=False)
bam = out/'FWD.bam'
with pysam.AlignmentFile(str(f/'A.bam'), 'rb') as src, pysam.FastaFile(str(f/'ref.fa')) as ref:
    header = {'HD': {'VN':'1.6','SO':'coordinate'},
              'SQ': [{'SN':n,'LN':l} for n,l in zip(ref.references,ref.lengths)],
              'RG': [{'ID':'FWD','SM':'FWD','PL':'ILLUMINA'}]}
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as dst:
        for i, original in enumerate(src):
            r = pysam.AlignedSegment(dst.header)
            r.query_name = 'artificial_forward_' + str(i)
            r.reference_id, r.reference_start = original.reference_id, original.reference_start
            r.flag, r.mapping_quality = 0, 60
            r.cigartuples = [(0, original.query_length)]
            r.query_sequence = ref.fetch(ref.references[r.reference_id], r.reference_start,
                                         r.reference_start + original.query_length)
            r.query_qualities = [40] * original.query_length
            r.set_tag('RG', 'FWD')
            dst.write(r)
pysam.index(str(bam))
result = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
          for p in [bam, Path(str(bam)+'.bai')]}
assert result['FWD.bam'] == '6733d7aee95cd7c022b9152bcca1ed955986228c1cd2453cbc5b814bbe009238'
(out/'sha256.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result))
