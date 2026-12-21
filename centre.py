from itertools import combinations,combinations_with_replacement,permutations,product
def words(prefix=(),left=(6,6,6)):
    if len(prefix)==9:
        yield prefix
        return
    for i,j in combinations_with_replacement(range(3),2):
        new=tuple(v-(k==i)-(k==j) for k,v in enumerate(left))
        if min(new)>=0:yield from words(prefix+((i,j),),new)
def canonical(w):
    for p in permutations(range(3)):
        v=tuple(tuple(sorted((p[i],p[j]))) for i,j in w)
        for a in (v,v[::-1]):
            for k in range(9):
                if a[k:]+a[:k]<w:return False
    return True
def options(w):
    for cut in combinations(range(9),3):
        paths=[((cut[i-1]+1)%9,cut[i]) for i in range(3)]
        for turn in product((1,-1),repeat=3):
            P=[p[::t] for p,t in zip(paths,turn)]
            pairs=[(P[i-1][1],P[i][0]) for i in range(3)]
            for L in permutations(range(3)):
                if not all(c in w[x] and c in w[y] for c,(x,y) in zip(L,pairs)):continue
                # If a singleton path needs the same port twice it is unavailable.
                # Distinct colours at its two ends automatically use distinct ports.
                yield frozenset((c,min(x,y),max(x,y)) for c,(x,y) in zip(L,pairs) if w[x].count(c)==w[y].count(c)==1)
def block(opts,bad=()):
    if not opts:return bad
    for p in min(opts,key=len):
        c,x,y=p
        if any(c==d and (x in (a,b) or y in (a,b)) for d,a,b in bad):continue
        answer=block([o for o in opts if p not in o],bad+(p,))
        if answer is not None:return answer
    return None
if __name__=='__main__':
    n=k=0
    for w in words():
        if not canonical(w):continue
        n+=1
        opts=set(options(w))
        bad=block(opts)
        if bad is not None:
            k+=1
            if k<=8:print(w,bad,len(opts),flush=True)
    print(n,k)
