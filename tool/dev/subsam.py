#!/usr/bin/env python3
"""Subsample the dev BAM by fragment to a target coverage (dev helper)."""
import gzip, struct, sys, os, hashlib
sys.path.insert(0,'tmp')
from sim import BgzfWriter

src, dst, frac = sys.argv[1], sys.argv[2], float(sys.argv[3])
f = gzip.open(src,'rb')
def rd(n):
    b=f.read(n); assert len(b)==n; return b
magic=rd(4); lt,=struct.unpack('<i',rd(4)); txt=rd(lt); nr,=struct.unpack('<i',rd(4))
head = magic+struct.pack('<i',lt)+txt+struct.pack('<i',nr)
for i in range(nr):
    l,=struct.unpack('<i',rd(4)); head+=struct.pack('<i',l)+rd(l+4)
w=BgzfWriter(dst); w.write(head)
kept=0; tot=0
while True:
    d=f.read(4)
    if not d: break
    bs,=struct.unpack("<i",d); body=rd(bs)
    nl=body[8]; name=body[32:32+nl]
    tot+=1
    h=int(hashlib.md5(name).hexdigest()[:8],16) % 1000
    if h < int(frac*1000):
        w.write(struct.pack("<i",bs)+body); kept+=1
w.close()
print(f'subsampled {kept}/{tot} records ({kept/max(1,tot):.3f}) -> {dst} {os.path.getsize(dst)/1e6:.1f} MB')
