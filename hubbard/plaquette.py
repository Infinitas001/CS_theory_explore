"""Independent strong-coupling predictions in the half-filled spin Hilbert space.

Number basis has site-major spin orbitals. Each singly occupied site is one
spin bit, 0 for up and 1 for down. All hopping energies are in units t=1.
"""
import os
import tempfile
from functools import lru_cache
from itertools import combinations
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from .r5_common import ROOT,write

FACE=((0,1,1),(1,2,-1),(2,3,1),(3,0,-1))
CORNER=FACE[:2]
SEPARATE=((0,1,1),(2,3,-1))
LADDER=((0,1,1),(1,2,1),(3,4,1),(4,5,1),(0,3,-1),(1,4,-1),(2,5,-1))
GEOMETRY={
    "square":(FACE,((0,1,2,3),)),
    "ladder":(LADDER,((0,1,4,3),(1,2,5,4))),
    "path":(FACE[:3],()),
}


def hopping(edges):
    """Project charge fluctuations through D^+; produce unnormalized antihermitian currents."""
    n=1+max(max(i,j) for i,j,_ in edges)
    states=[sum(1<<j for j in indices) for indices in combinations(range(2*n),n)]
    rows={x:i for i,x in enumerate(states)}
    low=[rows[sum(1<<(2*j+((s>>j)&1)) for j in range(n))] for s in range(2**n)]
    doubles=np.array([sum(((x>>(2*j))&3)==3 for j in range(n)) for x in states])
    inv=np.divide(1.,doubles,out=np.zeros(len(states)),where=doubles!=0)
    directed=[]
    for i,j,sgn in edges:
        a=np.zeros((len(states),)*2)
        for col,x in enumerate(states):
            for spin in (0,1):
                p,q=2*i+spin,2*j+spin
                if not (x>>q)&1 or (x>>p)&1:
                    continue
                y=x^(1<<q)
                factor=(-1)**((x% (1<<q)).bit_count()+(y%(1<<p)).bit_count())
                a[rows[y|(1<<p)],col]=factor
        directed.append(a)
    kin=np.stack([-a-a.T for a in directed])
    colors={0:1}
    # All input graphs are bipartite. The reference color for separate
    # components can be chosen independently for the cancellation check.
    for i,j,_ in edges:
        if i not in colors and j not in colors:
            colors[i]=1
        if i not in colors:
            colors[i]=-colors[j]
        colors.setdefault(j,-colors[i])
        if colors[j]==colors[i]:
            raise ValueError("non-bipartite or unordered path")
    current=np.stack([colors[i]*(a-a.T)/2 for (i,_,_),a in zip(edges,directed,strict=True)])
    s=current.sum(axis=0)
    d=sum(sign*a for (_,_,sign),a in zip(edges,current,strict=True))
    return kin,low,inv,s@s-d@d


def equal_operator(edges):
    """Coefficient of U^-2 in M(C_d(0)-C_s(0)). The direct spin-space block vanishes."""
    terms,low,inv,op=hopping(edges)
    t=terms.sum(axis=0)
    first=-inv[:,None]*t[:,low]
    second=-inv[:,None]*(t@first)
    if np.any(op[np.ix_(low,low)]) or np.any(op[low]@first):
        raise ArithmeticError("unexpected lower order")
    side=op[low]@second
    return first.T@op@first+side+side.T


def ring_operator():
    """Flux-odd difference at 0 and pi isolates the cos(phi) coefficient of H_eff."""
    terms,low,inv,_=hopping(FACE)
    def four(t):
        mid=t@(inv[:,None]*t[:,low])
        return -mid.T@(inv[:,None]*mid)
    t=terms.sum(axis=0)
    return (four(t)-four(t-2*terms[-1]))/2


@lru_cache(maxsize=None)
def dot(n,i,j):
    """S_i . S_j = permutation / 2 - I / 4."""
    state=np.arange(2**n)
    change=((state>>i)^(state>>j))&1
    p=state^((change<<i)|(change<<j))
    op=-np.eye(2**n)/4
    op[p,state]+=.5
    return op


def expand(op):
    """Real spin-rotation invariant, time-reversal even terms through four sites."""
    n=op.shape[0].bit_length()-1
    basis={():np.eye(2**n)}
    for i,j in combinations(range(n),2):
        basis[i,j]=dot(n,i,j)
    if n==4:
        for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
            basis[i,j,k,l]=dot(n,i,j)@dot(n,k,l)
    mats=np.stack(list(basis.values())).reshape(len(basis),-1)
    coef=np.linalg.lstsq(mats.T,op.ravel(),rcond=None)[0].round(10)
    np.testing.assert_allclose(coef@mats,op.ravel(),atol=1e-11,rtol=0)
    return {key:v for key,v in zip(basis,coef,strict=True) if v!=0}


def place(n,order,coef):
    result=np.zeros((2**n,2**n))
    for idx,value in coef.items():
        m=np.eye(2**n)
        for a,b in zip(idx[::2],idx[1::2],strict=True):
            m=m@dot(n,order[a],order[b])
        result+=value*m
    return result


@lru_cache(maxsize=1)
def local():
    corner=equal_operator(CORNER)
    whole=equal_operator(FACE)
    np.testing.assert_allclose(equal_operator(SEPARATE),0,rtol=0,atol=1e-13)
    for i in range(4):
        whole-=place(4,tuple((i+j)%4 for j in range(3)),expand(corner))
    return {"ring":ring_operator(),"corner":corner,"loop":whole}


def spin_ops(edges,faces):
    n=1+max(max(i,j) for i,j,_ in edges)
    h=sum(dot(n,i,j) for i,j,_ in edges)
    ops={k:np.zeros_like(h) for k in local()}
    for (a,b,x),(c,d,y) in combinations(edges,2):
        common={a,b}&{c,d}
        if x==y or len(common)!=1:
            continue
        i=common.pop()
        order=(a+b-i,i,c+d-i)
        ops["corner"]+=place(n,order,expand(local()["corner"]))
    for face in faces:
        for k in ("ring","loop"):
            ops[k]+=place(n,face,expand(local()[k]))
    return h,ops


def thermal(h,ops,theta):
    energy,vectors=np.linalg.eigh(h)
    p=np.exp(-(energy-energy.min())/theta)
    rho=(vectors*(p/p.sum()))@vectors.T
    return {name:np.sum(rho*op) for name,op in ops.items()}


def predict(graph,theta):
    edges,faces=GEOMETRY[graph]
    h,ops=spin_ops(edges,faces)
    v=thermal(h,ops,theta)
    return {"graph":graph,"theta":theta,"edges":len(edges),"faces":len(faces),
        "static":4*v["ring"]/len(edges),"end":(v["corner"]+v["loop"])/len(edges),
        "corner":v["corner"]/len(edges),"loop":v["loop"]/len(edges)}


def run(folder):
    rows=[]
    for name,m in local().items():
        for key,value in expand(m).items():
            rows.append({"operator":name,"sites":"".join(map(str,key)) or "I","coefficient":value})
        print(name,expand(m))
    pred=[predict(g,theta) for g in GEOMETRY for theta in (.15,.45,1.,4.)]
    write(folder/"operators.csv",rows)
    write(folder/"prediction.csv",pred)
    for r in pred:print(r)


if __name__=="__main__":
    root=ROOT/"runs"
    root.mkdir(exist_ok=True)
    folder=Path(tempfile.mkdtemp(prefix="r8-spin-",dir=root))
    print(folder,flush=True)
    run(folder)
