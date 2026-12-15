"""Independent exact verifier for left-coset permutation code witness.
Reads 13-tuples (zero-based images) from path argument, checks pair distances via bit-sliced group masks."""
import sys, json
from pathlib import Path
from itertools import combinations
from collections import Counter

def load(path):
    reps=[]
    for line in Path(path).read_text().splitlines():
        if line.strip():
            r=[int(x) for x in line.split()]
            assert sorted(r)==list(range(13)), line
            reps.append(bytes(r))
    return reps

def group():
    identity=bytes(range(13))
    generators=[bytes(g) for g in (
        [1,2,3,4,5,6,7,8,9,10,0,11,12],
        [9,4,6,7,1,8,2,3,5,0,11,10,12],
        [0,9,3,2,8,6,5,7,4,1,10,11,12],
    )]
    tables=[bytes.maketrans(identity,g) for g in generators]
    grp=[identity]; seen={identity}
    for g in grp:
        for t in tables:
            h=g.translate(t)
            if h not in seen:
                seen.add(h); grp.append(h)
    return grp

def verify(path):
    reps=load(path)
    G=group()
    assert len(G)==95040
    internal=min(sum(x!=i for i,x in enumerate(g)) for g in G[1:])
    assert internal==8, internal
    buf=[[bytearray((len(G)+7)//8) for _ in range(13)] for _ in range(13)]
    for j,g in enumerate(G):
        for i,x in enumerate(g):
            buf[i][x][j//8] |= 1<<(j%8)
    masks=[[int.from_bytes(b,'little') for b in row] for row in buf]
    dist=Counter()
    # sanity: rep cosets distinct and pairwise d>=5
    for r,s in combinations(reps,2):
        a=b=c=d=0
        # agreements of r and s*g: use masks[i][s^{-1}(r[i])]? Prior verifier formula uses s? Let's replicate robustly by direct group action:
        # Instead compute min_g d(r, s g) directly: at pos i, agreement if s[g[i]] == r[i] => g[i]=s^{-1}[r[i]].
        # Precompute inverse s
        sinv=[0]*13
        for pos,val in enumerate(s): sinv[val]=pos
        a=b=c=d=0
        for i,x in enumerate(r):
            t=masks[i][sinv[x]]
            a,t=a^t,a&t
            b,t=b^t,b&t
            c,t=c^t,c&t
            d^=t
        assert not (d & (a|b|c)), (r,s,'distance<=4')
        candidates=(1<<len(G))-1
        best=0
        for weight,plane in [(8,d),(4,c),(2,b),(1,a)]:
            if candidates & plane:
                candidates &= plane; best+=weight
        dist[13-best]+=1
    print('PASS reps',len(reps),'G',len(G),'internal',internal,'pairs',sum(dist.values()),'distance counts',dict(sorted(dist.items())))
    return reps,dist

if __name__=='__main__':
    verify(sys.argv[1])
