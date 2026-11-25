#!/usr/bin/env python3
"""Pinned original API vs Rust confidence gates; pure numbers, no variant files."""
import argparse
import hashlib
import json
import pathlib
import subprocess

R = pathlib.Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('--out', required=True)
O = pathlib.Path(p.parse_args().out).resolve()
O.mkdir(parents=True, exist_ok=False)
J = R / 'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
sha = hashlib.file_digest(J.open('rb'), 'sha256').hexdigest()
assert sha == json.loads((R / 'docs/upstream-lock.json').read_text())['local_jar_sha256']
java = O / 'ConfidenceProbe.java'
java.write_text('''import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
class ConfidenceProbe extends GenotypingEngine<StandardCallerArgumentCollection> {
 ConfidenceProbe(double t){super(config(t),new IndexedSampleList("A","B"),false);}
 static StandardCallerArgumentCollection config(double t){var c=new StandardCallerArgumentCollection();c.genotypeArgs.standardConfidenceForCalling=t;return c;}
 protected String callSourceString(){return "numeric";}
 protected boolean forceKeepAllele(Allele a){return false;}
 public static void main(String[] args){var in=new Scanner(System.in);while(in.hasNextDouble()){
 double t=in.nextDouble(),log=in.nextDouble(),q=in.nextDouble();boolean plausible=in.nextBoolean();
 var r=Allele.create("A",true);var a=Allele.create("T",false);
 var af=new AFCalculationResult(new int[]{1},List.of(r,a),-1.0,Map.of(a,log));
 var e=new ConfidenceProbe(t);
 System.out.println(af.passesThreshold(a,t)+" "+e.passesEmitThreshold(q,!plausible));
 }}
}''')
rs = O / 'probe.rs'
rs.write_text('#[path=' + json.dumps(str(R/'native-gvcf-oracle/call_confidence.rs')) + '] mod confidence;\n' + '''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let c=confidence::Confidence::new(v[0].parse().unwrap()).unwrap();println!("{} {}",c.retains(v[1].parse().unwrap()),c.emits(v[2].parse().unwrap(),v[3].parse().unwrap()));}}''')
cases = []
for t in [0.0, 29.999, 30.0, 30.001, 100.0]:
    for delta in [-2e-10, -1e-10, -5e-11, 0.0, 5e-11]:
        for q in sorted(set([max(0,t-1e-9), t, t+1e-9])):
            for plausible in [False, True]:
                log = min(0.0, -t / 10.0 + delta)
                cases.append([t, log, q, plausible])
text = ''.join(f'{t} {log} {q} {str(b).lower()}\n' for t, log, q, b in cases)
def run(cmd, **kw):
    v = subprocess.run(list(map(str, cmd)), text=True, capture_output=True, timeout=120, **kw)
    assert v.returncode == 0, v.stderr
    return v.stdout
rustc = next((R/'.rustup/toolchains').glob('*/bin/rustc'))
run([rustc, '--edition=2024', rs, '-o', O/'probe'])
gold = run(['java', '-XX:-UsePerfData', '--class-path', J, java], input=text).splitlines()
rust = run([O/'probe'], input=text, env={'PATH':''}).splitlines()
assert gold == rust, [(c,g,r) for c,g,r in zip(cases,gold,rust) if g!=r]
old_mismatches = sum(((-10*log >= t) != (g.split()[0]=='true')) for (t,log,q,b),g in zip(cases,gold))
assert old_mismatches > 0
report = dict(scope='pure numeric original API; no file/CLI admission extension', jar_sha256=sha,
              comparisons=len(cases), old_allele_gate_mismatches=old_mismatches,
              cases=[dict(threshold=c[0],log10_absent=c[1],site_qual=c[2],plausible=c[3],original=g,rust=r) for c,g,r in zip(cases,gold,rust)])
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS',len(cases),'original API comparisons; old gate differs',old_mismatches,'times')
