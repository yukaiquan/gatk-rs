"""Test-only BAI/CSI chunk rewrites preserving all other index fields."""
import struct,gzip
from bam_fixtures import bgzf
def rewrite(path,transform):
 packed=path.read_bytes();compressed=packed.startswith(b'\x1f\x8b');data=gzip.decompress(packed) if compressed else packed
 at=4;csi=data[:4]==b'CSI\x01';assert csi or data[:4]==b'BAI\x01'
 def take(n):
  nonlocal at
  b=data[at:at+n];assert len(b)==n;at+=n;return b
 def u32():return struct.unpack('<I',take(4))[0]
 if csi:
  shift=u32();depth=u32();aux=u32();take(aux)
 else:depth=5
 out=bytearray(data[:at]);refs=u32();out+=struct.pack('<I',refs);changed=0
 for _ in range(refs):
  bins=u32();out+=struct.pack('<I',bins)
  for _ in range(bins):
   bin_id=u32();out+=struct.pack('<I',bin_id)
   if csi:out+=take(8)
   n=u32();chunks=[struct.unpack('<QQ',take(16)) for _ in range(n)]
   metadata=(((1<<(3*(depth+1)))-1)//7)+1
   if bin_id!=metadata:
    replacement=transform(chunks);changed+=int(replacement!=chunks);chunks=replacement
   out+=struct.pack('<I',len(chunks))
   for a,z in chunks:out+=struct.pack('<QQ',a,z)
  if not csi:
   linear=u32();out+=struct.pack('<I',linear)+take(8*linear)
 out+=data[at:];assert changed>0
 path.write_bytes(bgzf(bytes(out),31) if compressed else bytes(out));return changed

def repeated(path):return rewrite(path,lambda chunks:[v for c in chunks for v in (c,c)])
def omit(path,start,end):
 def transform(chunks):
  out=[]
  for a,z in chunks:
   if z<=start or a>=end:out.append((a,z));continue
   if a<start:out.append((a,start))
   if z>end:out.append((end,z))
  return out
 return rewrite(path,transform)

def data_chunks(path):
 """Return raw data chunks, retaining duplicates, for evidence assertions."""
 packed=path.read_bytes();data=gzip.decompress(packed) if packed.startswith(b'\x1f\x8b') else packed
 at=4;csi=data[:4]==b'CSI\x01';assert csi or data[:4]==b'BAI\x01'
 def take(n):
  nonlocal at
  b=data[at:at+n];assert len(b)==n;at+=n;return b
 def u32():return struct.unpack('<I',take(4))[0]
 if csi:
  shift=u32();depth=u32();take(u32())
 else:depth=5
 refs=u32();out=[];metadata=(((1<<(3*(depth+1)))-1)//7)+1
 for _ in range(refs):
  for _ in range(u32()):
   bin_id=u32()
   if csi:take(8)
   chunks=[struct.unpack('<QQ',take(16)) for _ in range(u32())]
   if bin_id!=metadata:out.extend(chunks)
  if not csi:take(8*u32())
 return out
