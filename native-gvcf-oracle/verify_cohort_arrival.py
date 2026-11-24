#!/usr/bin/env python3
"""Compare actual Rust start-key queue against pinned HTSJDK MergingIterator."""
import argparse,hashlib,itertools,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--prepared',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN

def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,timeout=120,env=env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
j=O/'Arrival.java';j.write_text('''import java.util.*;import htsjdk.samtools.util.*;
class Arrival {
 record Item(int start,int track,int row){}
 static class Track implements CloseableIterator<Item>{int t,i=0;int[] starts;Track(int t,int[] s){this.t=t;starts=s;}public boolean hasNext(){return i<starts.length;}public Item next(){int r=i++;return new Item(starts[r],t,r);}public void close(){}}
 public static void main(String[] args){Scanner in=new Scanner(System.in);while(in.hasNextInt()){int n=in.nextInt();int[][] starts=new int[n][];for(int t=0;t<n;t++){starts[t]=new int[in.nextInt()];for(int r=0;r<starts[t].length;r++)starts[t][r]=in.nextInt();}List<CloseableIterator<Item>> tracks=new ArrayList<>();for(int t=0;t<n;t++){int k=in.nextInt();tracks.add(new Track(k,starts[k]));}var it=new MergingIterator<Item>(Comparator.comparingInt(Item::start),tracks);StringJoiner result=new StringJoiner(",");while(it.hasNext()){var x=it.next();result.add(x.track()+":"+x.row());}System.out.println(result);it.close();}}
}''')
rs=O/'probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/cohort_arrival.rs'))+'] mod order;\n'+'''use std::io::{self,BufRead};fn main(){for line in io::stdin().lock().lines(){let l=line.unwrap();let mut xs=l.split_whitespace().map(|x|x.parse::<usize>().unwrap());let n=xs.next().unwrap();let starts:Vec<Vec<u32>>=(0..n).map(|_|{let len=xs.next().unwrap();(0..len).map(|_|xs.next().unwrap() as u32).collect()}).collect();let input:Vec<_>=xs.collect();println!("{}",order::cohort_arrival(&starts,&input).iter().map(|(t,r)|format!("{t}:{r}")).collect::<Vec<_>>().join(","));}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,j]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
cases=[];rng=random.Random(20261128)
def add(starts,order):cases.append(' '.join(map(str,[len(starts)]+sum([[len(s),*s] for s in starts],[])+list(order))))
for n in [3,4,5]:
 for k in range(100):
  starts=[sorted(rng.sample(range(1,31),rng.randrange(1,16))) for _ in range(n)]
  for order in [list(range(n)),list(reversed(range(n))),list(range(1,n))+[0]]:add(starts,order)
 # All initial ties, unequal exhaustion, only one record and repeated ties.
 for starts in [[[1] for _ in range(n)],[[1,2,3] if t%2 else [1] for t in range(n)]]:
  for order in itertools.permutations(range(n)):add(starts,order)
manifest=json.loads((a.prepared/'prepared.json').read_text())
for name,c in manifest.items():
 starts=[[int(l.split('\t')[1]) for l in (a.prepared/name/(s+'.g.vcf')).read_text().splitlines() if not l.startswith('#')] for s in c['samples']]
 for order in itertools.permutations(range(len(starts))):add(starts,order)
stdin='\n'.join(cases)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'Arrival'],stdin).splitlines();got=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(cases)
for i,(g,r) in enumerate(zip(gold,got)):assert g==r,(i,cases[i],g,r)
trace='\n'.join(c+'\t'+g+'\t'+r for c,g,r in zip(cases,gold,got))+'\n';(O/'trace.tsv').write_text(trace)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=len(cases),trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),comparison='exact full (source,record) sequence; random ties/exhaustion and all native source permutations',scope='ordering component only, not all full merge permutations'),indent=2)+'\n');print('PASS',len(cases),'exact arrival sequences')
