#!/usr/bin/env python3
"""Frozen region accessor tests: only saved approved inputs, no Java/BAM/caller."""
import argparse,json,os,pathlib,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
D=R/'tests/work/core-region-input-v3';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';oracle=json.loads((R/'docs/core-region-input-results.json').read_text());inputs=[D/f'extracted{i}.gvcf' for i in range(2)]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for i,f in enumerate(inputs):assert sha(f)==oracle['extraction'][i]['sha256']
assert sha(F)==oracle['input_hashes'][str(F)]
expected=oracle['cases'][0]['merged_rows'];(O/'expected.txt').write_text('\n'.join(expected)+'\n')
positions=sorted({int(l.split('\t')[1]) for f in inputs for l in f.read_text().splitlines() if not l.startswith('#')}|{int(l.split('\t')[1]) for l in expected})
code=r'''
#[allow(dead_code)] #[path=MODULE] mod native;
#[test]
fn frozen_orders_only_needed_positions_and_each_io_failure() {
    let reference=include_str!(REFERENCE);
    let bases=reference.lines().skip(1).collect::<String>();
    let sources=[include_str!(FIRST),include_str!(SECOND)];
    let expected=include_str!(EXPECTED);
    let allowed: &[u64]=&POSITIONS;
    for order in [[0,1],[1,0]] {
        let mut calls=Vec::new();
        let output=native::merge_region_indexed("chr1",bases.len() as u64,&mut |p| {
            assert!(allowed.contains(&p),"unexpected reference access {p}");
            calls.push(p); Ok(bases.as_bytes()[p as usize-1])
        },sources[order[0]],sources[order[1]]).unwrap();
        let rows=output.lines().filter(|l|!l.starts_with('#')).collect::<Vec<_>>().join("\n")+"\n";
        assert_eq!(rows,expected);
        assert!(calls.contains(&621)); // merge-created block start, outside requested 450–550
        assert!(calls.len()<bases.len());
        for fail in 0..calls.len() {
            let mut index=0;
            let error=native::merge_region_indexed("chr1",bases.len() as u64,&mut |p| {
                let current=index; index+=1;
                if current==fail { return Err(std::io::Error::other("injected accessor I/O").into()); }
                Ok(bases.as_bytes()[p as usize-1])
            },sources[order[0]],sources[order[1]]).unwrap_err();
            assert_eq!(error.to_string(),"injected accessor I/O");
            assert_eq!(index,fail+1);
        }
        println!("order {order:?}: {} necessary calls, {} injected failures",calls.len(),calls.len());
    }
    assert!(native::merge_region_indexed("chr1",4097,&mut |_|panic!("must reject before I/O"),sources[0],sources[1]).is_err());
}
'''
for key,value in [('MODULE',str(R/'examples/native_combine_gvcfs_dev.rs')),('REFERENCE',str(F)),('FIRST',str(inputs[0])),('SECOND',str(inputs[1])),('EXPECTED',str(O/'expected.txt'))]:code=code.replace(key,json.dumps(value))
code=code.replace('POSITIONS',repr(positions));(O/'lib.rs').write_text(code)
(O/'Cargo.toml').write_text('[package]\nname="region-access-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[lib]\npath="lib.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
q=subprocess.run([str(R/'scripts/cargo-local'),'test','--offline','--manifest-path',str(O/'Cargo.toml'),'--','--nocapture'],capture_output=True,text=True);assert q.returncode==0,q.stdout+q.stderr
(O/'unit.log').write_text(q.stdout+q.stderr)
# Full-scan ACGT rejection must persist even outside every queried position.
reftext=F.read_text();lines=reftext.splitlines();lines[1]='N'+lines[1][1:];f=O/'ambiguous.fa';f.write_text('\n'.join(lines)+'\n');pathlib.Path(str(f)+'.fai').write_bytes(pathlib.Path(str(F)+'.fai').read_bytes())
bases=''.join(lines[1:]);dictionary=F.with_suffix('.dict').read_text();import re
dictionary=re.sub(r'M5:[0-9a-fA-F]{32}','M5:'+hashlib.md5(bases.encode()).hexdigest(),dictionary);f.with_suffix('.dict').write_text(dictionary)
out=O/'must-not-exist.g.vcf';cmd=[R/'target/debug/gatkrs','CombineGVCFs','--rust-experimental','true','--rust-region-input','true','-R',f,'-V',inputs[0],'-V',inputs[1],'-O',out,'--create-output-variant-index','false'];q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''});assert q.returncode!=0 and 'ACGT' in q.stderr and not out.exists(),q.stderr
report={'orders':2,'allowed_positions':positions,'accessor_test_log':(O/'unit.log').read_text(),'outside_query_ambiguous_base_rejected':True,'input_sha256':{str(f):sha(f) for f in [F,*inputs]},'scope':'saved single-window SNP; callback unit I/O faults at every actual access; no new biological input or coordinate translation'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS two orders, every callback failure, sparse access and outside-query ACGT guard')
