"""Exact bit-sliced pairwise verifier for M12 left-coset codes (standard library).
Usage: python verify_bitsliced_m12.py witness n d [workers]
Checks min_k d_H(r, s k) >= d for every pair by enumerating all 95040 group elements with Python big-int bitsets.
"""
import sys, hashlib
from pathlib import Path
from multiprocessing import Pool
from itertools import combinations

GEN=([1,2,3,4,5,6,7,8,9,10,0,11],[9,4,6,7,1,8,2,3,5,0,11,10],[0,9,3,2,8,6,5,7,4,1,10,11])
def build_group(n):
    idp=bytes(range(12))+bytes(range(12,n))
    gens=[bytes(g)+bytes(range(12,n)) for g in GEN]
    tabs=[bytes.maketrans(idp,g) for g in gens]
    grp=[idp]; seen={idp}
    for g in grp:
        for t in tabs:
            h=g.translate(t)
            if h not in seen: seen.add(h); grp.append(h)
    return grp
def geT(a,b,c,e,T): # a bit0, b bit2, c bit4, e bit8; big-int bitwise planes
    if T==7: return e|(c&b&a)
    if T==8: return e
    if T==9: return e&(c|b|a)
    if T==10: return e&(c|b)
    if T==11: return e&(c|(b&a))
    if T==12: return e&c
    if T==13: return e&c&(b|a)
    if T==14: return e&c&b
    raise ValueError(T)

GLOBAL={}
def init(n,d):
    G=build_group(n); GS=len(G); allbits=(1<<GS)-1
    # build masks via bytes bytearrays
    buf=[[bytearray((GS+7)//8) for _ in range(n)] for _ in range(n)]
    for j,g in enumerate(G):
        byte=j>>3; bit=1<<(j&7)
        for i in range(n): buf[i][g[i]][byte]|=bit
    masks=[[0]*n for _ in range(n)]
    for i in range(n):
        for v in range(n):
            if any(buf[i][v]): masks[i][v]=int.from_bytes(buf[i][v],'little')
    GLOBAL['n']=n; GLOBAL['d']=d; GLOBAL['T']=n-d+1; GLOBAL['allbits']=allbits; GLOBAL['masks']=masks; GLOBAL['GS']=GS
    # verify allbits
    for i in range(n):
        tot=0
        for v in range(n): tot |= masks[i][v]
        assert tot==allbits

def check_chunk(args):
    reps,start,end=args
    n=GLOBAL['n']; T=GLOBAL['T']; masks=GLOBAL['masks']; GS=GLOBAL['GS']
    for i in range(start,end):
        r=reps[i]
        for j in range(i+1,len(reps)):
            s=reps[j]; sinv=[0]*n
            for pos,val in enumerate(s): sinv[val]=pos
            a=b=c=e=0
            for k,x in enumerate(r):
                m=masks[k][sinv[x]]
                carry=m
                t=a&carry; a^=carry; carry=t
                t=b&carry; b^=carry; carry=t
                t=c&carry; c^=carry; carry=t
                e^=carry
            if geT(a,b,c,e,T): return (False,i,j)
    return (True,0,0)

def main():
    path=Path(__file__).resolve().parent / 'witness.txt'
    n=16; d=7; expected=2294; workers=int(sys.argv[1]) if len(sys.argv)>1 else 8
    raw=path.read_bytes(); print('witness sha256:',hashlib.sha256(raw).hexdigest(),flush=True)
    reps=[]
    for line in raw.decode().splitlines():
        if line.strip():
            r=tuple(int(x) for x in line.split()); assert len(r)==n and sorted(r)==list(range(n)); reps.append(r)
    k=len(reps); assert k==expected, (k,expected); print('cosets',k,'n',n,'d',d,'pairs',k*(k-1)//2,flush=True)
    init(n,d); print('group/masks ready',flush=True)
    if workers<=1:
        res=check_chunk((reps,0,k-1)); ok=res[0]
    else:
        chunks=[]; step=max(1,(k+workers*4-1)//(workers*4))
        for s in range(0,k-1,step): chunks.append((reps,s,min(k-1,s+step)))
        ok=True
        with Pool(workers,initializer=init,initargs=(n,d)) as pool:
            for res in pool.imap_unordered(check_chunk,chunks):
                if not res[0]: ok=False; print('FAIL',res[1],res[2],flush=True); break
    if ok: print('PASS reps',k,'pairs',k*(k-1)//2,'code size',k*95040,flush=True)
    else: print('FAIL',flush=True); sys.exit(1)
if __name__=='__main__': main()
