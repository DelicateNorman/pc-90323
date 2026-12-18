"""Checks for the finite Bell-triangle bound. Not used to infer any limits."""
from itertools import product
from math import sqrt, log2, comb
from pathlib import Path
import json
import numpy as np

rng = np.random.default_rng(90323)
norm = np.linalg.norm
def close(x,y):
    np.testing.assert_allclose(x,y,rtol=2e-9,atol=2e-10)

def adj(x):
    return x.conj().T

def rand(a,b):
    return (rng.normal(size=(a,b))+1j*rng.normal(size=(a,b)))/sqrt(2*a)

def target(m):
    d=2**m
    w=np.zeros((d,d,d))
    for t in product(range(3),repeat=m):
        w[tuple(sum((i==j)<<k for k,i in enumerate(t)) for j in range(3))]=3**(-m/2)
    return w

def triangle(a,b,c):
    v=np.zeros((c*a,a*b,b*c))
    for i,j,k in product(range(a),range(b),range(c)):
        v[k*a+i,i*b+j,j*c+k]=1/sqrt(a*b*c)
    close(norm(v),1)
    return v

def phase(m):
    d=2**m
    wc=np.zeros((d,d,d),complex)
    gram=np.zeros((d,d),complex)
    omega=np.exp(2j*np.pi/3)
    for word in product(range(3),repeat=m):
        v=np.array([omega**sum(t*((u>>i)&1) for i,t in enumerate(word)) for u in range(d)])
        wc+=omega**(-sum(word))*np.einsum('i,j,k->ijk',v,v,v)
        gram+=np.outer(v,v.conj())
    close(wc/3**(1.5*m),target(m))
    close(gram/3**m,np.eye(d))
    # Signs instead of cube roots admit the forbidden 111 term.
    assert abs(np.mean([s**(-1)*s**3 for s in [-1,1]]))>0.9

def powpos(s,z):
    out=np.zeros_like(s,dtype=complex)
    mask=s>1e-11
    out[mask]=np.exp(z*np.log(s[mask]))
    return out

def strip(W,X,A):
    # SVD of W allows arbitrary, even rank-deficient, target matrices.
    u,s,_=np.linalg.svd(W,full_matrices=False)
    v,p,H=np.linalg.svd(A,full_matrices=False)
    U=v@np.diag((p>1e-11).astype(float))@H
    L=W@adj(X)
    def f(z):
        R=adj(H)@np.diag(powpos(p,2*z))@H
        S=u@np.diag(powpos(s,1-2*z))@adj(u)
        return np.trace(R@adj(U)@S@L)
    M0=np.linalg.svd((u*s)@adj(u)@L,compute_uv=False).sum()
    M1=norm(A)*norm(A@X)
    close(f(.5),np.vdot(A,L))
    for t in [-1.31,0,.87]:
        assert abs(f(t*1j))<=M0+1e-9
        assert abs(f(1+t*1j))<=M1+1e-9
    amp=np.vdot(W,A@X)
    close(f(.5),amp.conjugate())
    assert abs(amp)**2<=M0*M1+1e-9
    return M0,abs(amp)**2

def channel(m,dims):
    psi=triangle(*dims)
    D=np.prod(dims)
    d=2**m
    W=target(m).reshape(d,-1)
    def kraus(n):
        count=max(2,(n+d-1)//d)
        Q=np.linalg.qr(rand(count*d,n))[0]
        ks=Q.reshape(count,d,n)
        close(sum(adj(k)@k for k in ks),np.eye(n))
        return ks
    Bs=[kraus(k) for k in psi.shape]
    sums=np.zeros(3)
    for a,b,c in product(*Bs):
        X=psi.reshape(psi.shape[0],-1)@np.kron(b,c).T
        out=np.einsum('ai,bj,ck,ijk->abc',a,b,c,psi,optimize=True)
        close(out.reshape(d,-1),a@X)
        M0,prob=strip(W,X,a)
        assert M0<=norm(b)*norm(c)/sqrt(D*3**m)+1e-10
        sums+=np.array([norm(out)**2,(norm(a)*norm(b)*norm(c))**2,prob])
    close(sums[:2],[1,D*D])
    assert sums[2]<=sqrt(D/3**m)+1e-10
    return int(np.prod([len(b) for b in Bs]))

def types(n):
    # Three edges with distinct binary spectra. Direct microstates vs types.
    ps=(.27,.41,.62)
    weights=[]
    for p in ps:
        q=np.array([1.])
        for _ in range(n):
            q=np.kron(q,[p,1-p])
        weights.append(q)
    raw=np.einsum('i,j,k->ijk',*weights).ravel()
    vals=[]
    for t in product(range(n+1),repeat=3):
        size=np.prod([comb(n,j) for j in t])
        r=np.prod([p**i*(1-p)**(n-i) for i,p in zip(t,ps)])
        assert size*r<1+1e-12
        vals.append((size,r))
    close(sum(s*r for s,r in vals),1)
    for u in np.linspace(0,6*n,13):
        close(raw[-np.log2(raw)>u].sum(),sum(s*r for s,r in vals if -log2(r)>u))
    return len(vals)

if __name__=="__main__":
    for m in range(1,5):
        phase(m)
    print("Fourier expansion and covariance at m=1..4 OK; binary phases fail at 111")
    # Rank-deficient arbitrary targets and maps, including the zero matrix.
    for j in range(96):
        r,t=j%4+1,j%5
        W=rand(6,r)@rand(r,7)
        W/=norm(W)
        A=rand(6,t)@rand(t,5) if t else np.zeros((6,5))
        strip(W,rand(5,7),A)
    print("96 complex singular strips: both boundaries at three heights and midpoint OK")
    dims=[(1,1,1),(1,2,2),(2,2,2),(2,3,1),(3,2,2)]
    count=sum(channel(m,u) for u in dims for m in [1,2,3])
    print(f"{count} branches across 15 channels; matrix vs direct contractions, endpoint, sums and (1) OK")
    # Identity map on the uniform XOR tensor (GHZ in Hadamard bases).
    W=np.array([[1,0,0,1],[0,1,1,0]])/2
    bound,fid=strip(W,W,np.eye(2))
    close([bound,fid],[1/sqrt(2),1])
    close((1/sqrt(2))*sqrt(8/4),1)
    print("Uniform XOR target: saturation of (2) and generalized (4) by identity")
    q=np.array([sqrt(2/3),sqrt(1/3)])
    p=abs(np.einsum("ijk,i,j,k->",target(1),q,q,q))**2
    close(p,4/9)
    assert p>1/3
    print("A product output attains 4/9, ruling out replacing sqrt(1/3) by 1/3 for flat rank-one links.")
    print(f"{sum(map(types,range(1,6)))} type triples; 65 direct information tails OK")
    h=log2(3)-2/3
    c=log2(9/4)-h
    close(3/(2*h-c),3/log2(3))
    close(json.loads(Path("submission/rate.json").read_text())["rate"],3/log2(3))
    print(f"h={h:.12f}, reduced REE={c:.12f}, ceiling={3/log2(3):.12f}")
    R=3/log2(3)
    gap=2-R*h
    assert 3**5<2**8
    close(1-R*c,2*gap)
    assert (R-1)*c < gap
    # Pointwise lower and upper envelopes from the Lipschitz and chord bounds.
    t=np.unique(np.r_[np.linspace(0,2,1001),R*c,1,R])
    high=np.maximum(1-t,0)-np.maximum(R*c-t,0)
    low=np.maximum(1-t,0)-c*np.maximum(R-t,0)
    close(high.max(),2*gap)
    close(low.min(),-(R-1)*c)
    assert low.min()>-gap
    assert (low<=high+1e-12).all()
    print(f"Both envelopes at {len(t)} budgets: upper contact={2*gap:.12f}, lower slack={gap-(R-1)*c:.12f}")
    for n in [1,8,64]:
        print(f"n={n}, m={2*n}: F <= {(8/9)**(n/2):.12f}")
