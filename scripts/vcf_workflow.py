#!/usr/bin/env python3
"""Bounded local Rust select -> index -> validate -> TSV, Linux directory publication."""
import argparse, ctypes, json, os, pathlib, shutil, subprocess, sys, tempfile

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('-V','--variant',type=pathlib.Path,required=True)
 p.add_argument('-O','--output-directory',type=pathlib.Path,required=True)
 p.add_argument('--sample',action='append',required=True)
 p.add_argument('--interval',action='append',default=[])
 p.add_argument('--reference',type=pathlib.Path)
 p.add_argument('--known-sites',type=pathlib.Path)
 p.add_argument('--show-filtered',action='store_true')
 p.add_argument('--binary',type=pathlib.Path,default=pathlib.Path(__file__).resolve().parents[1]/'target/debug/gatk-rust')
 a=p.parse_args();target=a.output_directory.absolute();stage=None
 try:
  if os.path.lexists(target):raise ValueError('output directory must not already exist')
  if sys.platform!='linux':raise ValueError('atomic no-replace directory publication currently requires Linux')
  rename=ctypes.CDLL(None,use_errno=True).renameat2
  rename.argtypes=[ctypes.c_int,ctypes.c_char_p,ctypes.c_int,ctypes.c_char_p,ctypes.c_uint];rename.restype=ctypes.c_int
  stage=pathlib.Path(tempfile.mkdtemp(prefix='.'+target.name+'.stage-',dir=target.parent))
  binary=str(a.binary.resolve());vcf=stage/'selected.vcf.gz';table=stage/'alleles.tsv';commands=[]
  def run(args):
   commands.append([binary,*args]);q=subprocess.run(commands[-1],capture_output=True,text=True,timeout=300)
   (stage/(str(len(commands))+'.stderr.log')).write_text(q.stderr)
   if q.returncode:raise ValueError(f'{args[0]} exited {q.returncode}: {q.stderr.strip()}')
  select=['SelectVariants','-V',str(a.variant.resolve()),'-O',str(vcf),'-OVI','false','--add-output-vcf-command-line','false']
  for s in a.sample:select+=['-sn',s]
  for interval in a.interval:select+=['-L',interval]
  run(select);run(['IndexFeatureFile','-I',str(vcf)])
  validate=['ValidateVariants','-V',str(vcf)]
  validate+=['-R',str(a.reference.resolve())] if a.reference else ['-Xtype','REF']
  validate+=['--dbsnp',str(a.known_sites.resolve())] if a.known_sites else ['-Xtype','IDS']
  run(validate)
  export=['VariantsToTable','-V',str(vcf),'-O',str(table)]
  for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']:export+=['-F',f]
  for f in ['GT','DP','GQ']:export+=['-GF',f]
  export+=['-ASGF','AD','-SMA']
  if a.show_filtered:export+=['--show-filtered']
  run(export)
  (stage/'run.json').write_text(json.dumps({'commands':commands,'note':'Rust commands only; paths describe the staging execution. Final files are in this directory.'},indent=2)+'\n')
  if rename(-100,os.fsencode(stage),-100,os.fsencode(target),1)!=0:
   e=ctypes.get_errno();raise OSError(e,os.strerror(e))
  stage=None;print(target);return 0
 except (OSError,ValueError,AttributeError,subprocess.SubprocessError) as e:
  print('workflow failed: '+str(e),file=sys.stderr);return 2
 finally:
  if stage is not None:shutil.rmtree(stage)
if __name__=='__main__':sys.exit(main())
