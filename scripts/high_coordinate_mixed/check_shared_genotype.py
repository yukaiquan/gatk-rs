"""Installed independent phased two-SNP Genotype comparison; requires real merge evidence."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import pysam

p = argparse.ArgumentParser(description=__doc__)
for key in ('fixture', 'merged-evidence', 'binary', 'jar', 'output'):
    p.add_argument('--'+key, type=Path, required=True)
a = p.parse_args()
f, m, binary, jar, out = (getattr(a,k).resolve() for k in ('fixture','merged_evidence','binary','jar','output'))
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
locks = json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name, value in locks['inputs'].items():
    assert sha(f/name) == value, name
assert sha(jar) == '882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
prior = json.loads((m/'results.json').read_text())
for order in ('A-R','R-A'):
    assert prior['comparisons'][order+'-Combine']['byte_equal']
    for impl in ('Rust','Broad'):
        assert len([l for l in (m/(order+'.'+impl+'.g.vcf')).read_text().splitlines() if not l.startswith('#')]) == 24
out.mkdir(exist_ok=False)
started = time.monotonic()
r = {'complete':False,'commands':{},'runs':{},'comparisons':{},'negative':{},'input_sha256':{},'binary_sha256':sha(binary),'jar_sha256':sha(jar)}
def save():
    r['seconds'] = time.monotonic()-started
    (out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label, cmd, rust=True):
    q = subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}))
    (out/(label+'.log')).write_text(q.stdout+q.stderr)
    r['commands'][label]=cmd
    r['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None}
    save()
    return q

def command(source,dest):
    return [str(binary),'GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(source),'-O',str(dest),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair']
def rows(path):
    return [l for l in path.read_text().splitlines() if not l.startswith('#')]
for order in ('A-R','R-A'):
    for impl in ('Rust','Broad'):
        source=m/(order+'.'+impl+'.g.vcf');dest=out/(order+'.'+impl+'.vcf')
        r['input_sha256'][source.name]=sha(source)
        cmd=command(source,dest) if impl=='Rust' else ['java','-Xmx512m','-jar',str(jar),'GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(source),'-O',str(dest),'--create-output-variant-index','false']
        assert run(order+'-'+impl,cmd,impl=='Rust').returncode==0
    x,y=rows(out/(order+'.Rust.vcf')),rows(out/(order+'.Broad.vcf'))
    r['comparisons'][order]={'rows':[len(x),len(y)],'data_bytes_equal':x==y,'first_difference':next(({'row':i+1,'Rust':u,'Broad':v} for i,(u,v) in enumerate(zip(x,y)) if u!=v),None)}
    save();assert x==y and len(x)==2
    with pysam.VariantFile(str(out/(order+'.Rust.vcf'))) as rv, pysam.VariantFile(str(out/(order+'.Broad.vcf'))) as bv:
        assert list(rv.header.samples)==list(bv.header.samples)
        assert len(list(rv))==2
    dest=out/(order+'.Rust.vcf');before=sha(dest)
    assert run(order+'-existing',command(m/(order+'.Rust.g.vcf'),dest)).returncode==2 and sha(dest)==before
original=(m/'A-R.Rust.g.vcf').read_text()
for label in ('missing-PGT','invalid-PGT','wrong-PS','wrong-PID','first-reversed','wrong-sample','missing-PS-declaration','unknown-source','duplicate-source','short-PL','missing-site','third-site','late-block','unphased','no-opt-in'):
    lines=original.splitlines(); seen=0
    for i,line in enumerate(lines):
        if label=='missing-PS-declaration' and line.startswith('##FORMAT=<ID=PS,'):lines[i]='';continue
        if label=='unknown-source' and line.startswith('##source='):lines[i]='##source=unknown';continue
        if label=='duplicate-source' and line.startswith('##source='):lines[i]=line+'\n'+line;continue
        if line.startswith('#'):continue
        c=line.split('\t')
        if c[4]=='<NON_REF>':
            if label=='late-block' and i==len(lines)-1:c[3]='N';lines[i]='\t'.join(c)
            continue
        seen+=1
        if label=='first-reversed' and seen==1:
            keys=c[8].split(':');v=c[9].split(':');v[keys.index('PGT')]='1|0';c[9]=':'.join(v);lines[i]='\t'.join(c)
        if seen!=2:continue
        if label=='missing-site':lines[i]='';continue
        if label=='third-site':
            extra=c.copy();extra[1]=str(int(c[1])+1);lines[i]=line+'\n'+'\t'.join(extra);continue
        keys=c[8].split(':');vals=c[9].split(':');sample=dict(zip(keys,vals))
        if label=='missing-PGT':sample['PGT']='.'
        elif label=='invalid-PGT':sample['PGT']='1|1'
        elif label=='wrong-PS':sample['PS']=str(int(sample['PS'])+1)
        elif label=='wrong-PID':sample['PID']='wrong_anchor'
        elif label=='short-PL':sample['PL']=','.join(sample['PL'].split(',')[:-1])
        elif label=='unphased':sample['GT']='./.'
        c[9]=':'.join(sample[k] for k in keys)
        if label=='wrong-sample':c[9],c[10]=c[10],c[9]
        lines[i]='\t'.join(c)
    source=out/(label+'.g.vcf');source.write_text('\n'.join(l for l in lines if l)+'\n');dest=out/(label+'.vcf')
    cmd=command(source,dest)
    if label=='no-opt-in':cmd=cmd[:-2]
    q=run(label,cmd);assert q.returncode==2 and not dest.exists(),label
    r['negative'][label]=q.stderr.strip();save()
r['complete']=True
r['scope']='Installed plain cis/trans two-SNP plus covered reference only. Broad independently genotypes Broad merge; Rust only reads Rust merge. No unresolved, arbitrary multisite, compressed shared input or output.'
save();print(json.dumps({'comparisons':r['comparisons'],'negative_count':len(r['negative']),'seconds':r['seconds']},indent=2))
