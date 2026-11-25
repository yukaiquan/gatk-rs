#!/usr/bin/env python3
"""Coordinate-only comparison; no sequence, read, variant, or Caller APIs."""
import argparse, hashlib, json, pathlib, subprocess
p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--require-match',action='store_true');a=p.parse_args()
r=pathlib.Path(__file__).resolve().parents[1];out=pathlib.Path(a.out).resolve();out.mkdir(parents=True,exist_ok=False)
jar=r/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((r/'docs/upstream-lock.json').read_text())['local_jar_sha256']
# Dictionary order deliberately differs from lexical order. No bases exist.
cases=[(0,['b:20-30','b:5-10','b:11-19','a:2-3']), (2,['b:10-10','b:14-14']), (10,['b:1-2','b:98-100']), (0,['b']), (3,['a','b:99-100']), (0,['b:1-1','b:3-3']), (1,['b:1-1','b:3-3']), (1000,['a:4-5']), (0,['b:100-100']), (2,['b:10-12','a:10-12','b:10-12'])]
j=out/'CoordinateProbe.java';j.write_text('''import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.*;
class CoordinateProbe {
 public static void main(String[] args) {
  var d=new SAMSequenceDictionary(List.of(new SAMSequenceRecord("b",100),new SAMSequenceRecord("a",50)));
  var p=new GenomeLocParser(d);
  var s=IntervalUtils.loadIntervals(Arrays.asList(args).subList(1,args.length),IntervalSetRule.UNION,IntervalMergingRule.ALL,Integer.parseInt(args[0]),p);
  for(var i:s) System.out.println(i.getContig()+":"+i.getStart()+"-"+i.getStop());
 }
}
''')
rs=out/'probe.rs';rs.write_text('''#![allow(dead_code)]
#[derive(Debug)] pub struct Failure(String);
impl From<&str> for Failure { fn from(s:&str)->Self {Self(s.into())} }
impl From<String> for Failure { fn from(s:String)->Self {Self(s)} }
impl Failure { fn cli(s:impl Into<String>)->Self {Self(s.into())} fn malformed(s:impl Into<String>)->Self {Self(s.into())} }
#[path="'''+str(r/'src/interval.rs')+'''"] mod interval;
fn main() {
 let args:Vec<_>=std::env::args().skip(1).collect();
 let d=std::collections::HashMap::from([("b".to_owned(),100),("a".to_owned(),50)]);
 let s=interval::IntervalSet::new(args[1..].iter().map(|s|interval::Interval::parse(s).unwrap()).collect()).with_padding(args[0].parse().unwrap()).resolve(&d).unwrap();
 for c in ["b","a"] { for (a,z) in s.ranges(c) {println!("{c}:{a}-{z}");} }
}
''')
rustc=next((r/'.rustup/toolchains').glob('*/bin/rustc'))
subprocess.run([str(rustc),'--edition=2024',str(rs),'-o',str(out/'probe')],check=True)
results=[]
for pad,ints in cases:
 args=[str(pad)]+ints
 def run(cmd):
  v=subprocess.run(cmd,capture_output=True,text=True,check=True);return v.stdout.splitlines()
 java=run(['java','-XX:-UsePerfData','--class-path',str(jar),str(j)]+args)
 rust=run([str(out/'probe')]+args)
 results.append(dict(padding=pad,intervals=ints,gatk=java,rust=rust,match=java==rust))
report=dict(scope='integer interval API only, no biological payload',dictionary=[['b',100],['a',50]],source_sha256=hashlib.sha256((r/'src/interval.rs').read_bytes()).hexdigest(),cases=results)
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print(f'{sum(x["match"] for x in results)}/{len(results)} matched')
if a.require_match: assert all(x['match'] for x in results)
