"""Check the compatibility identity in the proof of the six-port lemma."""
def match(s):
    if not s:
        yield []
        return
    for x in s[1:]:
        for m in match(s[1:].replace(x,'')):
            yield [s[0]+x]+m
ms=list(match('123456'))
def K(m,n):
    return int(not(set(m)&set(n)))
def z(m):
    return [K(m,n) for n in ms[:2]+ms[3:5]]
assert len(ms)==15
for m in ms:
    for n in ms:
        assert K(m,n)==sum(i*j for i,j in zip(z(m),z(n)[::-1]))%2
print("Compatibility identity verified on 225 ordered pairs")
