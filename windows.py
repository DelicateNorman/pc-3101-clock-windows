"""Local finite checks from our review #2358. Run with assertions enabled."""
if not __debug__: raise RuntimeError("assertions required")
from itertools import product
from math import log,sin,cos,pi
import numpy as np
from scipy.special import logsumexp
left=lambda i:int(i!=0)
right=lambda i:int(i==1)
def match(a,b):
    return right(a)==left(b)
words=list(product(range(3),repeat=2)) # 0, star, head
hc=np.diag([1-left(a)+right(b)+int((right(a),left(b))!=(0,0))
            for a,b in words]).astype(float)
edge=np.zeros(9)
edge[words.index((2,0))]=1
edge[words.index((1,2))]=-1
h=hc+np.outer(edge,edge)
assert abs(np.linalg.eigvalsh(h)[0]-(3-5**.5)/2)<1e-14
def logZ(h):
    return logsumexp(-12*np.linalg.eigvalsh(h))
assert logZ(hc)-logZ(h)>1
print('log ratio for a single cut',logZ(hc)-logZ(h))
# Windows with a neighbor on either side, two head colors.
def features(x):
    bad=next((j for j in range(l) if not match(x[j+1],x[j+2])),None)
    if bad is not None:
        return {(bad,right(x[bad+1])):1}
    z=sum(right(i) for i in x[1:l+1])
    out={}
    if z<l:out['last']=cos(pi*z/(2*l))
    if z>0:out['first']=sin(pi*z/(2*l))
    return out
def dist(a,b):
    return sum((a.get(i,0)-b.get(i,0))**2 for i in a.keys()|b.keys())
for l in range(1,6):
    words=list(product(range(4),repeat=l+3))
    rows={x:features(x) for x in words}
    worst=0
    for x,a in rows.items():
        assert abs(sum(v*v for v in a.values())-1)<1e-14
        for key in a:
            if key=='last':j,s,t=l,0,0
            elif key=='first':j,s,t=1,1,1
            else:j,s,t=key[0]+1,key[1],1-key[1]
            assert (right(x[j]),left(x[j+1]))==(s,t)
        cost=0
        for j,(i,k) in enumerate(zip(x,x[1:])):
            if i>=2 and k==0:y=(1,i)
            elif i==1 and k>=2:y=(k,0)
            else:continue
            alt=x[:j]+y+x[j+2:]
            distance=dist(a,rows[alt])
            if j==0 or j==l+1:assert distance==0
            cost+=distance/2
        worst=max(worst,cost)
    assert worst<=(pi/(2*l))**2+1e-14
    print(l,len(words),l*l*worst)
