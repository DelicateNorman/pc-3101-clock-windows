"""Exact two-qubit block controls for the fixed-pair compression."""
from sympy import Matrix, eye, zeros, diag, I, kronecker_product as kron

# Data on a bond has dimension four. Gates: entangling controlled phase
# and an exact mixing gate multiplied by the phase.
P=diag(1,1,1,I)
U=kron(Matrix([[3,4],[-4,3]]),Matrix([[4,3],[-3,4]]))*P/25
assert P.H*P==U.H*U==eye(4) and P*U!=U*P
def compare(gates):
    # Clock basis blank, star, h1, h2; both data registers last.
    delta=zeros(64)
    def start(x,y):return (4*x+y)*4
    for h,G in enumerate(gates,2):
        K=zeros(64,4)
        a,b=start(h,0),start(1,h)
        K[a:a+4,:]=2*eye(4)
        K[b:b+4,:]=-3*G
        delta+=K*K.H
    seen={}
    for r,l in [(0,0),(0,1),(1,0),(1,1)]:
        ids=[start(x,y)+v for x in range(4) for y in range(4)
             if int(x==1)==r and int(y!=0)==l for v in range(4)]
        got=delta.extract(ids,ids)
        target=zeros(len(ids))
        if (r,l)==(0,0):target=kron(diag(0,4,4),eye(4))
        if (r,l)==(1,1):target=kron(diag(0,9,9),eye(4))
        seen[r,l]=got==target
    return seen
assert all(compare([P,U]).values())
bad=compare([P,U*diag(1,1,1,2)])
assert not bad[1,1] and sum(bad.values())==3
print("All four bit compressions exact; nonunitary negative control detected.")
