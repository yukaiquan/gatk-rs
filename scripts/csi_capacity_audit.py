#!/usr/bin/env python3
"""Synthetic CSI record boundary and structure growth measurements."""
import argparse,gzip,json,pathlib,subprocess,sys
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--phase',choices=['before','after'],required=True);p.add_argument('--inputs',type=pathlib.Path);p.add_argument('--binary',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);I=a.inputs.resolve() if a.inputs else O
E=a.binary.resolve() if a.binary else R/'target/debug/gatkrs';h=b'##fileformat=VCFv4.2\n##contig=<ID=oat,length=1600000000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
def row(i):
 pos=(2**29-2 if i<3 else 800000000)+(i if i<3 else i-3)
 return f'oat\t{pos}\t.\tA\tC\t30\tPASS\t.\n'.encode()
reports=[]
for count in [999999,1000000,1000001]:
 src=I/f'n{count}.vcf.gz'
 if not src.exists():
  with pysam.BGZFile(str(src),'wb') as f:
   f.write(h)
   for i in range(count):f.write(row(i))
 out=O/f'n{count}.csi';m=O/f'n{count}.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(m),str(E),'IndexFeatureFile','-I',str(src),'-O',str(out),'--rust-index-format','CSI'],capture_output=True,text=True)
 expected=0 if a.phase=='after' or count<=1000000 else 1
 assert (q.returncode!=0)==bool(expected),(count,q.stderr)
 if expected:assert not out.exists()
 metric=json.loads(m.read_text());metric.update(records=count,compressed_source_bytes=src.stat().st_size)
 if out.exists():
  raw=gzip.open(out,'rb').read();metric['decoded_index_bytes']=len(raw)
  with pysam.TabixFile(str(src),index=str(out)) as t:
   for b,e in [(2**29-3,2**29+1),(800499995,800500005),(800000000+count-8,800000000+count),(700000000,700000010)]:
    expected_rows=[row(i).decode().rstrip('\n') for i in range(count) if b<=int(row(i).split(b'\t')[1])-1<e]
    assert list(t.fetch('oat',b,e))==expected_rows
 else: assert 'one million' in metric['stderr']
 reports.append(metric)
(O/'results.json').write_text(json.dumps(reports,indent=2)+'\n');print('PASS',a.phase,reports)
