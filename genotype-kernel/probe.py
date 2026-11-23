import argparse,hashlib,json,subprocess,pathlib
R=pathlib.Path(__file__).resolve().parents[1]
cli=argparse.ArgumentParser()
cli.add_argument('--fixture',type=pathlib.Path,default=R/'tests/work/joint-oracle/verified-ab')
cli.add_argument('--out',type=pathlib.Path,default=R/'tests/work/genotype-kernel')
a=cli.parse_args()
D=a.fixture.resolve()
O=a.out.resolve()
O.mkdir(exist_ok=False,parents=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(J.open('rb'),'sha256').hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
text=(D/'joined.g.vcf').read_text().splitlines()
headers=[r for r in text if r.startswith('#')]
source={r.split('\t')[1]:r for r in text if not r.startswith('#')}
def changed(row,sample,**edit):
    x=row.split('\t'); keys=x[8].split(':'); fields=dict(zip(keys,x[sample].split(':')))
    x[sample]=':'.join(edit.get(k,fields.get(k,'.')) for k in keys)
    return '\t'.join(x)
cases={
'covered':source['5'], 'explicit_zero':source['15'], 'absent':source['17'],
'weak_het':changed(source['5'],9,GQ='4',PL='4,0,12,90,100,120'),
'weak_ref':changed(source['5'],10,GQ='1',PL='0,1,2,1,2,2'),
'flat_ref':changed(source['5'],10,GQ='0',PL='0,0,0,0,0,0'),
'hom_alt':changed(source['5'],9,AD='0,12,0',GQ='65',PL='80,65,0,100,90,120'),
'non_ref_preferred':changed(source['5'],9,GQ='80',PL='100,90,80,0,110,120'),
}
def parsed(row):
    x=row.split('\t')
    return dict(pos=int(x[1]),ref=x[3],alt=x[4],qual=x[5],info=x[7],
      samples=[dict(zip(x[8].split(':'),r.split(':'))) for r in x[9:]])
observed={}
for name,row in cases.items():
    src=O/(name+'.g.vcf');dest=O/(name+'.vcf')
    src.write_text('\n'.join(headers+[row])+'\n')
    p=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',D/'ref.fa','-V',src,'-O',dest],capture_output=True,text=True,timeout=90)
    assert p.returncode==0,p.stderr[-5000:]
    output=[r for r in dest.read_text().splitlines() if not r.startswith('#')]
    assert len(output)<=1
    observed[name]={'input':parsed(row),'output':parsed(output[0]) if output else None}
(O/'observed.json').write_text(json.dumps(observed,indent=2)+'\n')
expected=json.loads((pathlib.Path(__file__).resolve().parent/'expected.json').read_text())
assert observed==expected, [k for k in observed if observed[k]!=expected[k]]
print('8 frozen original GATK cases matched (6 emitted, 2 withheld)')
