"""Original synthetic plain FASTA, FAI and dictionary writer for tests."""
import hashlib,pathlib
def write_reference(path,refs,width=7,newline=b'\n',final_newline=True,md5=True):
 data=bytearray();index=[];dictionary=['@HD\tVN:1.6']
 for n,(name,seq) in enumerate(refs):
  data+=('>'+name+' synthetic').encode()+newline;offset=len(data)
  for i in range(0,len(seq),width):
   data+=seq[i:i+width].encode()
   if final_newline or n<len(refs)-1 or i+width<len(seq):data+=newline
  bases=min(width,len(seq));index.append(f'{name}\t{len(seq)}\t{offset}\t{bases}\t{bases+len(newline)}')
  dictionary.append(f'@SQ\tSN:{name}\tLN:{len(seq)}'+(f'\tM5:{hashlib.md5(seq.upper().encode()).hexdigest()}' if md5 else ''))
 path.write_bytes(data);pathlib.Path(str(path)+'.fai').write_text('\n'.join(index)+'\n');path.with_suffix('.dict').write_text('\n'.join(dictionary)+'\n')
