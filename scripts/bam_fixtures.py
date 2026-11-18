"""Independently authored synthetic BAM/BGZF encoder for format tests."""
import struct,zlib
I=lambda n:struct.pack('<i',n)
def block(data):
 c=zlib.compressobj(wbits=-15);c=c.compress(data)+c.flush()
 return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(data),len(data))
def bgzf(data,chunk=60000):return b''.join(block(data[i:i+chunk]) for i in range(0,len(data),chunk))+block(b'')
def header(text,refs=(('chr1',1000),)):
 t=text.encode() if isinstance(text,str) else text
 return b'BAM\1'+I(len(t))+t+I(len(refs))+b''.join(I(len(n.encode())+1)+n.encode()+b'\0'+I(l) for n,l in refs)
TEXT='@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample\n'
def record(name='read',flag=0,ref=0,pos=10,seq='ACGT',cigar=((4,0),),aux=b'RGZr\0',qual=None):
 n=name.encode()+b'\0';q=bytes([30]*len(seq)) if qual is None else qual
 packed=bytearray()
 for i in range(0,len(seq),2):packed.append('=ACMGRSVTWYHKDBN'.index(seq[i])*16+('=ACMGRSVTWYHKDBN'.index(seq[i+1]) if i+1<len(seq) else 0))
 core=struct.pack('<iiIIiiii',ref,pos,(4681<<16)|(60<<8)|len(n),(flag<<16)|len(cigar),len(seq),-1,-1,0)
 body=core+n+b''.join(struct.pack('<I',l<<4|op) for l,op in cigar)+packed+q+aux
 return I(len(body))+body
