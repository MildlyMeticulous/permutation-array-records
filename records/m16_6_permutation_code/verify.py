"""Fast exact standard-library verifier for union of left cosets rG, G=M12 fixing symbols >=12.

Method:
  For left cosets rG,sG, min_{g,h} d(rg,sh) = min_{k in G} d(s^{-1}r, k).
  Since H_R (permutations moving <=R points) is conjugacy-invariant in S_n,
  min_k d(z,k) <= R  <=>  z in G H_R  <=>  zG is one of the left cosets hG (h in H_R).
  Canonicalize every coset zG via sharp 5-transitivity of M12; let bad = {canon(hG): h in H_R}.
  Then the code has minimum distance >= d=R+1 iff canon(s^{-1}r G) not in bad for every pair r!=s.
Usage: python verify_coset_fast.py witness.txt n d [num_workers]
"""
import sys, hashlib, itertools
from pathlib import Path
from multiprocessing import Pool

GEN = [
    [1,2,3,4,5,6,7,8,9,10,0,11],
    [9,4,6,7,1,8,2,3,5,0,11,10],
    [0,9,3,2,8,6,5,7,4,1,10,11],
]
FACTS = [1,1,2,6,24,120,720,5040]

def build_group():
    idp = bytes(range(12))
    gens = [bytes(g) for g in GEN]
    tables = [bytes.maketrans(idp, g) for g in gens]
    grp = [idp]; seen = {idp}
    for g in grp:
        for t in tables:
            h = g.translate(t)
            if h not in seen:
                seen.add(h); grp.append(h)
    return grp

def build_map5(grp):
    map5 = [-1]*(12**5)
    for j, g in enumerate(grp):
        key = g[0] + 12*(g[1] + 12*(g[2] + 12*(g[3] + 12*g[4])))
        map5[key] = j
    return map5

def build_tail_tables(n):
    """For each base-n encoded tail tuple (length m=n-12, distinct values), store
    (first5 tuple, rem7 tuple, rempos array). Table indexed by code 0..n^m-1."""
    m = n-12
    size = n**m
    first5 = [None]*size
    rem7 = [None]*size
    rempos = [None]*size
    for code in range(size):
        t = code; vals = []; ok = True
        arr = []
        for _ in range(m):
            arr.append(t % n); t //= n
        # digits reversed relative to generation below; we define tail_code = (((v12)*n+v13)*n+...)
        arr = arr[::-1]
        if len(set(arr)) < m: continue
        used = set(arr)
        V = [v for v in range(n) if v not in used]
        f = tuple(V[:5]); r = tuple(V[5:])
        first5[code] = f; rem7[code] = r
        rp = [0]*n
        for idx, val in enumerate(r): rp[val] = idx
        rempos[code] = rp
    return first5, rem7, rempos

def build_derangements(k):
    out = []
    for p in itertools.permutations(range(k)):
        if all(p[i] != i for i in range(k)): out.append(p)
    return out

def build_H(n, R):
    """All permutations of range(n) moving at most R points, as tuples of length n."""
    H = [tuple(range(n))]
    for k in range(2, R+1):
        for comb in itertools.combinations(range(n), k):
            for der in build_derangements(k):
                h = list(range(n))
                for t in range(k): h[comb[t]] = comb[der[t]]
                H.append(tuple(h))
    return H

def make_canon_fn(n, grp, map5):
    m = n-12
    first5, rem7, rempos = build_tail_tables(n)
    def canon(z):
        # z: tuple/list length n permutation
        tail_code = 0
        for i in range(12, n): tail_code = tail_code*n + z[i]
        f = first5[tail_code]
        pos = [0]*n
        for i in range(n): pos[z[i]] = i
        p0=pos[f[0]]; p1=pos[f[1]]; p2=pos[f[2]]; p3=pos[f[3]]; p4=pos[f[4]]
        key = p0 + 12*(p1 + 12*(p2 + 12*(p3 + 12*p4)))
        g = grp[map5[key]]
        rp = rempos[tail_code]
        vals = [rp[z[g[5+i]]] for i in range(7)]
        rank = 0
        for i in range(7):
            c = 0; vi = vals[i]
            for j in range(i+1,7):
                if vals[j] < vi: c += 1
            rank += c*FACTS[6-i]
        return tail_code*5040 + rank
    return canon

def worker_init(n, grp, map5, bad):
    global WN, WGRP, WMAP5, WBAD, WCANON
    WN=n; WGRP=grp; WMAP5=map5; WBAD=bad; WCANON=make_canon_fn(n,grp,map5)

def check_range(args):
    reps, invs, start, end = args
    n=WN; canon=WCANON; bad=WBAD
    pairs=0
    for i in range(start,end):
        r=reps[i]
        for j in range(i+1,len(reps)):
            # z = s^{-1} o r
            inv=invs[j]
            z=[inv[r[k]] for k in range(n)]
            if canon(z) in bad:
                return (False,i,j)
            pairs+=1
    return (True,pairs,0)

def main():
    path=Path(__file__).resolve().parent / 'witness.txt'
    n=16; d=6; expected=15632; workers=int(sys.argv[1]) if len(sys.argv)>1 else 12
    raw=path.read_bytes(); print('witness sha256:',hashlib.sha256(raw).hexdigest(),flush=True)
    reps=[]
    for line in raw.decode().splitlines():
        if line.strip():
            r=tuple(int(x) for x in line.split())
            assert len(r)==n and sorted(r)==list(range(n)), line
            reps.append(r)
    k=len(reps); assert k==expected, (k,expected); print('cosets',k,'n',n,'d',d,'pairs',k*(k-1)//2,flush=True)
    grp=build_group(); map5=build_map5(grp); print('group/map ready',flush=True)
    canon=make_canon_fn(n,grp,map5)
    R=d-1
    H=build_H(n,R); print('H size',len(H),flush=True)
    # identity coset canonical id
    bad=set()
    for h in H:
        bad.add(canon(h))
    print('bad set size',len(bad),flush=True)
    invs=[]
    for r in reps:
        inv=[0]*n
        for pos,val in enumerate(r): inv[val]=pos
        invs.append(tuple(inv))
    if workers<=1:
        worker_init(n,grp,map5,bad)
        res=check_range((reps,invs,0,k-1))
        ok=res[0]; checked=k*(k-1)//2 if ok else 'failed'
    else:
        # split by i ranges
        chunks=[]
        step=max(1,(k+workers*4-1)//(workers*4))
        for s in range(0,k-1,step): chunks.append((reps,invs,s,min(k-1,s+step)))
        ok=True; checked=0
        with Pool(workers, initializer=worker_init, initargs=(n,grp,map5,bad)) as pool:
            for res in pool.imap_unordered(check_range, chunks):
                if not res[0]:
                    ok=False; print('FAIL pair',res[1],res[2],flush=True); break
                checked+=res[1]
    if ok:
        print('PASS reps',k,'pairs',k*(k-1)//2,'code size',k*95040,flush=True)
    else:
        print('FAIL',flush=True); sys.exit(1)

if __name__=='__main__': main()
