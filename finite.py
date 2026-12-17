"""Independent finite controls for the two comparisons. Not a proof of the theorem."""
import numpy as np
from itertools import product
from scipy.special import logsumexp
rng=np.random.default_rng(31012358)
adj=lambda x:x.conj().T
def check(t):
    if not t:raise ArithmeticError("test failed")
def entropy(x):
    v=np.linalg.eigvalsh(x)
    check(min(v)>-1e-10 and abs(sum(v)-1)<1e-9)
    v=v[v>1e-15]
    return -v@np.log(v)
def gibbs(H,beta):
    v,U=np.linalg.eigh(H)
    z=logsumexp(-beta*v)
    return (U*np.exp(-beta*v-z))@adj(U),z
def path(n):
    k=np.zeros((2*n,2*(n-1)),complex)
    for j in range(n-1):
        a,b=rng.uniform(.2,1,2)
        for i in (0,1):
            k[2*j+i,2*j+i]=a
            k[2*j+i+2,2*j+i]=-b*np.exp(1j*rng.uniform(-3,3))
    H=k@adj(k)+np.diag(np.repeat(rng.uniform(-1,1,n),2))
    H[:2,:2]+=np.array([[1,1j],[-1j,1]])/2
    return H
def contacts():
    ratios=[]
    for n in [2,4,7,10]:
        a,b=path(n),path(n)
        H=np.kron(a,np.eye(2*n))+np.kron(np.eye(2*n),b)
        v=np.array([1,0,0,1])/np.sqrt(2)
        ids=[(2*n-2+i)*2*n+2*n-2+j for i,j in product(range(2),repeat=2)]
        G=H.copy()
        G[np.ix_(ids,ids)]+=4*(np.eye(4)-np.outer(v,v))
        W=np.linalg.eigvalsh(H)
        V=np.linalg.eigvalsh(G)
        for beta in (.125,1,12,120):
            delta=logsumexp(-beta*W)-logsumexp(-beta*V)
            bound=2*np.log(2)+2*beta*(np.pi/(n-1))**2
            check(-1e-10<=delta<=bound)
            ratios.append(delta/bound)
    print("contact cases",len(ratios),"maximum fraction of (2) with J <= 1",max(ratios))
def projected(labels,keep,x):
    outside=sorted(set(range(len(labels[0])))-set(keep))
    def part(ids):
        return [tuple(z[j] for j in ids) for z in labels]
    sub,rest=part(keep),part(outside)
    table={s:i for i,s in enumerate(sorted(set(sub)))}
    y=np.zeros((len(table),len(table)),complex)
    for i,j in product(range(len(labels)),repeat=2):
        if rest[i]==rest[j]:
            y[table[sub[i]],table[sub[j]]]+=x[i,j]
    return y
def window(L):
    h=2*L+3
    n=2*h
    H=path(n)
    # One-head sector of one arm, cuts at h. Labels retain all stars and blanks.
    pos=np.repeat(np.arange(n),2)
    labels=[(1,)*j+(k+2,)+(0,)*(n-j-1) for j in range(n) for k in (0,1)]
    U=rng.normal(size=(2*n,3))+1j*rng.normal(size=(2*n,3))
    rho=U@adj(U)
    rho/=np.trace(rho)
    beta=2
    _,logZ=gibbs(H,beta)
    S=entropy(rho)
    tr=lambda X,Y:float(np.trace(X@Y).real)
    D=beta*tr(H,rho)+logZ-S
    A,B=list(range(h)),list(range(h,n))
    cores=[[L+1],[h+L+1]]
    def mi(x,sides):
        return sum(entropy(projected(labels,g,x)) for g in sides)-entropy(projected(labels,sum(sides,[]),x))
    left=mi(rho,[A,B])
    dephased=np.zeros_like(H)
    total=mean=record=branch=0.
    for bits in product((0,1),repeat=4):
        weights=np.ones(len(pos))
        support=np.ones(len(pos),bool)
        for start,bit in zip([0,h-L-1,h,n-L-1],bits):
            z=np.clip(pos-start,0,L)
            ok=(z>0 if bit else z<L)
            weights*=np.where(ok,(np.sin if bit else np.cos)(np.pi*z/(2*L)),0)
            support&=ok
        w=weights[:,None]*weights[None,:]
        dephased+=w*H
        y=w*rho
        p=float(np.trace(y).real)
        if p==0:continue
        y/=p
        Z,small=gibbs(H[np.ix_(support,support)],beta)
        full=np.zeros_like(H)
        full[np.ix_(support,support)]=Z
        check(small<=logZ+1e-12 and abs(mi(full,cores))<1e-10)
        Dj=beta*tr(H,y)+small-entropy(y)
        check(mi(y,cores)<=Dj+1e-10)
        total+=p
        record-=p*np.log(p)
        mean+=p*sum(entropy(projected(labels,g,y)) for g in (A,B))
        branch+=p*(Dj+entropy(y))
    err=max(abs(np.linalg.eigvalsh(dephased-H)))
    check(err<=np.pi**2/L**2 and abs(total-1)<1e-10)
    check(left+S<=2*record+mean+1e-10)
    check(branch<=D+S+beta*err+1e-10)
    print("L",L,"initial MI",round(left,6),"energy norm times L^2",round(err*L*L,6))
contacts()
for l in [1,2,3,5,8]:window(l)
