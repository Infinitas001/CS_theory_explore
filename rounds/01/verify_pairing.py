"""高温超导研究笔记 01 的可复算检验。Python 3.10+, numpy, scipy。无须联网。
运行  python3 verify_pairing.py     作图  python3 verify_pairing.py --plot
示例中能量以 t 为单位。输入的拉曼耦合比是从原论文图 3b 读取的近似量。
"""
import sys, os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
from functools import lru_cache

# 1. 四格点正方形，每条边计一次。自旋轨道编号 2*i + spin。
EDGES = [(0,1),(1,2),(2,3),(3,0)]
def apply_op(mask, actions):
    sign = 1
    for orbital, create in actions:  # 算符实际作用的先后顺序
        bit = 1 << orbital
        if bool(mask & bit) == create:
            return 0, 0
        if (mask & (bit-1)).bit_count() % 2:
            sign = -sign
        mask ^= bit
    return mask, sign

@lru_cache(None)
def basis(n):
    return {x:i for i,x in enumerate(m for m in range(256) if m.bit_count()==n)}

@lru_cache(None)
def blocks(n):
    B = basis(n)
    T,W,V = (np.zeros((len(B),len(B))) for _ in range(3))
    for m,j in B.items():
        V[j,j] = sum(((m>>(2*i)) & 3) == 3 for i in range(4))
        for mat,bonds in ((T,EDGES),(W,[(0,2),(1,3)])):
            for k,l in bonds:
                for a,b in ((k,l),(l,k)):
                    for s in (0,1):
                        v,sign = apply_op(m,[(2*b+s,False),(2*a+s,True)])
                        if sign:
                            mat[B[v],j] -= sign
    for mat in (T,W,V):
        assert np.array_equal(mat,mat.T)
    return T,W,V

def eig(n,U,tp=0):
    T,W,V = blocks(n)
    return np.linalg.eigh(T+tp*W+U*V)

def binding(U,tp=0):
    e2,e3,e4 = (eig(n,U,tp)[0][0] for n in (2,3,4))
    return 2*e3-e4-e2

@lru_cache(None)
def pair(op):
    B2,B4 = basis(2),basis(4)
    C = np.zeros((len(B2),len(B4)))
    for j,(a,b) in enumerate(EDGES):
        for spin in (0,1):
            for m,i in B4.items():
                v,sign = apply_op(m,[(2*a+spin,False),(2*b+1-spin,False)])
                if sign:
                    C[B2[v],i] += sign*(-1)**spin*(1 if op=="s" else (-1)**j)
    return C/np.sqrt(8)

def weights(U):
    e2,u2=eig(2,U)
    e4,u4=eig(4,U)
    assert min(e2[1]-e2[0],e4[1]-e4[0]) > 1e-8
    return [abs(u2[:,0] @ pair(sym) @ u4[:,0])**2 for sym in ('s','d')]

def check_plaquette():
    for n in (2,3,4):
        assert abs(eig(n,0)[0][0]+4)<1e-10
    print("U/t, B/t, Ws, Wd")
    for u in [.5,1,2,2.45,4,4.58,6,8,12]:
        s,d = weights(u)
        print(f'{u:6.2f} {binding(u): .8f} {s:.2e} {d:.7f}')
        assert s<1e-20
    peak=minimize_scalar(lambda u:-binding(u),bounds=(0.5,4.5),method='bounded')
    print("maximum",peak.x,-peak.fun)
    for tp in (-.2,0,.2):
        grid=np.linspace(.1,10,100)
        vals=[binding(u,tp) for u in grid]
        roots=[brentq(binding,x,y,args=(tp,)) for x,y,a,b in
               zip(grid,grid[1:],vals,vals[1:]) if a*b<0]
        print("tprime, B(U=4), zeros in scan",tp,binding(4,tp),roots)

# 2. 正方晶格，全布里渊区静态二阶顶角模型。每自旋一份 Lindhard 函数。
@lru_cache(2)
def bare(n,T,fill,tp):
    k = 2*np.pi*np.arange(n)/n
    X,Y = np.meshgrid(np.cos(k),np.cos(k),indexing='ij')
    en = -2*(X+Y)-4*tp*X*Y
    mu = brentq(lambda m: 2*expit((m-en)/T).mean()-fill,-9,9)
    xi = en-mu
    f = expit(-xi/T)
    iq = (-np.arange(n)) % n
    rev = lambda m: m[np.ix_(iq,iq)]
    chi=np.zeros_like(en)
    # 对称性仅用于节省 Lindhard 求和的时间
    for i in range(n//2+1):
        for j in range(i+1):
            d = np.roll(xi,(i,j),(0,1))-xi
            df = f-np.roll(f,(i,j),(0,1))
            z = np.divide(df,d,out=f*(1-f)/T,where=abs(d)>1e-11).mean()
            for a,b in ((i,j),(j,i)):
                for aa in (a,-a):
                    for bb in (b,-b):
                        chi[aa,bb]=z
    assert np.isclose(chi[0,0],(f*(1-f)/T).mean())
    P = np.divide(np.tanh(xi/(2*T)),2*xi,out=np.full_like(xi,1/(4*T)),where=abs(xi)>1e-12)
    w = np.sqrt(P)
    return mu,X,Y,chi,w

def lattice(n,T=.04,fill=.85,tp=-.25,U=1.0,rpa=False):
    mu,X,Y,chi,w = bare(n,T,fill,tp)
    iq = (-np.arange(n)) % n
    rev = lambda m: m[np.ix_(iq,iq)]
    v = U+U*U*chi
    if rpa:
        assert U*chi.max()<1.
        v=U+U**2*chi*(1.5/(1-U*chi)-.5/(1+U*chi))
    vk = np.fft.fft2(v)
    def mv(x):
        a = x.reshape(n,n)
        ax = w*(a+rev(a))*.5
        return (-w*np.fft.ifft2(vk*np.fft.fft2(ax)).real/(n*n)).ravel()
    rng=np.random.default_rng(221)
    vec0=rng.normal(size=n*n)
    if n<=16: # 独立的稠密矩阵
        ix,iy=np.indices((n,n)).reshape(2,-1)
        mat=-w.ravel()[:,None]*w.ravel()[None,:]*v[ix[:,None]-ix,iy[:,None]-iy]/(n*n)
        iv=vec0.reshape(n,n)
        assert np.allclose(mv(vec0),mat@((iv+rev(iv))/2).ravel(),atol=1e-12)
    mat=LinearOperator((n*n,n*n),matvec=mv,dtype=float)
    vals,vecs=eigsh(mat,k=4,which='LA',tol=1.e-10,v0=vec0)
    x=vecs[:,-1]
    err=np.linalg.norm(mv(x)-vals[-1]*x)
    assert err<1e-8
    psi=x.reshape(n,n)
    parity=(np.sum(psi*psi.T),np.sum(psi*psi[iq,:]))
    d=w*(X-Y)
    overlap=abs(np.sum(d*psi))/np.linalg.norm(d)
    return mu,chi.max(),vals[-1],vals[-2],*parity,overlap,err

def lattice_test():
    print("n T mu maxChi lambda1 lambda2 swap flip dOverlap residual")
    for n,T in [(16,.04),(32,.04),(64,.04),(96,.04),(128,.04),(192,.04),
                (128,.08),(128,.02),(192,.02),(256,.02)]:
        print(n,T,*[f"{v:.7g}" for v in lattice(n,T)], flush=True)

# 3. 四区模型。所有参数除以主 s 通道本征值。a 为同轨道，ap 为异轨道。
def four(a,ap,b,c,eps=0.,u=0.,v=0.):
    return -np.array([[u,c,a+eps,ap],[c,u,ap,a-eps],
                      [a+eps,ap,v,b],[ap,a-eps,b,v]])

def inverse(p,q,R,branch=1):
    assert 0<q<=p<1 and R>0 and abs(branch)==1
    S=p+q
    z=(R-1)/(R+1)
    b,c=(S+(2+S)*z)/2,(S-(2+S)*z)/2
    A=np.sqrt((1+b)*(1+c))
    if b*c<p*q-1.e-13:
        raise ValueError("incompatible spectral weights")
    D=branch*np.sqrt(max(0.,b*c-p*q))
    return (A+D)/2,(A-D)/2,b,c

def leading(K):
    ev,F=np.linalg.eigh(K)
    y=F[:,-1]
    return ev,np.dot(y[:2],y[:2])/np.dot(y[2:],y[2:])

def strain_numerical(args,h=1.e-6):
    def asym(eps):
        _,V=np.linalg.eigh(four(*args,eps=eps))
        y=np.log(np.abs(V[:,-1]))
        return (y[::2]-y[1::2])/2
    return (asym(h)-asym(-h))/(2*h)

def strain_prediction(p,q,R,args):
    a,ap,b,c=args
    D=a-ap
    return np.array([(1-b)/np.sqrt(R)+D,(1-c)*np.sqrt(R)+D])/((1-p)*(1-q))

def test_model():
    rng=np.random.default_rng(20261227)
    err=np.zeros(6)
    checks=0
    # 直接抽取原始相互作用，按谱筛选，并非仅由逆映射生成
    for _ in range(20000):
        a,ap,b,c=rng.uniform(.01,1.5,4)
        M=four(a,ap,b,c)
        ev,R=leading(M)
        s=ev[-1]
        if not (ev[1]>0 and abs(s-np.linalg.eigvalsh([[-c,-a-ap],[-a-ap,-b]])[1])<1e-10):
            continue
        p,q=ev[2]/s,ev[1]/s
        if p>=.9999: continue
        checks+=1
        inv=inverse(p,q,R,1 if a>=ap else -1)
        z=(R-1)/(R+1)
        w=(a-ap)/(a+ap)
        errors=[abs(z*z+(1-z*z)*w*w-((p-q)/(2+p+q))**2),
                abs(-ev[0]/s-1-p-q),np.max(np.abs(np.array(inv)-np.array([a,ap,b,c])/s)),0.,0.,0.]
        if p<.95:
            pred=strain_prediction(p,q,R,inv)
            obs=strain_numerical(inv)
            errors[3]=np.max(abs(pred-obs)/(1+abs(pred)))
            errors[4]=max(0.,z*(pred[0]-pred[1]))
        # 附加轨道区内的对角排斥，检查普适于该扩展的界
        u,v=rng.uniform(0,.2,2)
        Nd=np.array([[c-u,-a+ap],[-a+ap,b-v]])
        S=np.linalg.eigvalsh([[-c-u,-a-ap],[-a-ap,-b-v]])[1]
        Q,P=np.linalg.eigvalsh(Nd)
        if S>P>Q>0:
            errors[5]=max(0.,abs(w)-(P-Q)/(2*S+P+Q))
        err=np.maximum(err,errors)
    assert checks>500 and np.max(err)<1e-6
    print("accepted, max errors",checks,err)
    for side in [1,-1]:
        args=inverse(.86,.54,1.10,side)
        res=strain_numerical(args)
        print("example",args,"eigs,R",leading(four(*args)),
              "strains",res,"ratio",res[0]/res[1])
    # 同一 p、q 下增加局域对角排斥，构成 R 界的反例
    p,q=.86,.54
    u,v=.35,0.
    c,b=.60+u,.80+v
    D=np.sqrt((c-u)*(b-v)-p*q)
    A=np.sqrt((1+c+u)*(1+b+v))
    K=four((A+D)/2,(A-D)/2,b,c,u=u,v=v)
    print("diagonal counterexample",leading(K))
    assert leading(K)[1]<(1+q)/(1+p)

# 4. 数据取自 Böhm 等 arXiv:1703.07749, Table I 和 Fig.3a,b 的空心符号。
# 每行 x, Tc, transition width, p, q, PB/kTc, BS1/kTc, BS2/kTc
DATA=np.array([[.35,38.9,.9,.82,.45,6.34,3.15,5.45],
               [.40,38.6,.4,.86,.54,6.50,2.90,5.24],
               [.43,36.7,1.3,.92,.63,6.44,2.18,4.68],
               [.48,34.3,1.1,.96,.68,6.22,1.52,4.17]])
def tests_data():
    x,T,width,p,q,pb,o1,o2=DATA.T
    B=1+p+q
    d=(p-q)/(2+p+q)
    print("x B eta contrast Rmin Rmax T-bound growthmin growthmax")
    print(np.column_stack([x,B,1/B,d,(1+q)/(1+p),(1+p)/(1+q),
                           T[0]*B[0]/B,T*B/(T[0]*B[0]),B/B[0]]))
    for delta in [.01,.02,.03,.05]:
        print("per ratio stress",delta,T[1:]*(B[1:]-2*delta)/(T[0]*(B[0]+2*delta)))
    print("±half-width + ±.02", (T[1:]-width[1:]/2)*(B[1:]-.04)/((T[0]+width[0]/2)*(B[0]+.04)))
    alt=1+np.sqrt(1-o1/pb)+np.sqrt(1-o2/pb)
    print("alternate mapping B, common-scale ceilings",alt,T[0]*alt[0]/alt)
    print("equal per-ratio error to cross 1",(T[1:]*B[1:]-T[0]*B[0])/(2*(T[1:]+T[0])))
    # 固定截止、固定强度假设的有限截止数值独立检查，积分变量为 xi/(2 kB T)
    from scipy.integrate import quad
    def L(y):
        return quad(lambda z:np.tanh(z)/z if z else 1.,0,y,epsabs=1.e-11)[0]
    print("cutoff/kBT0, predicted T")
    for y in [.001,1,5,20,100]:
        calc=np.array([T[0]*brentq(lambda r:L(y/2/r)/L(y/2)-b/B[0],1e-4,1.1) for b in B])
        print(y,calc)
        assert (calc[1:]<T[0]*B[0]/B[1:]).all()

def rpa_test():
    print("RPA: n T U U*maxchi lambda, second and symmetry checks")
    for n,T in [(96,.04),(192,.04),(192,.02),(256,.02)]:
        ch=bare(n,T,.85,-.25)[3].max()
        for U in [1,1.5,1.7,1.8,1.85]:
            obs=lattice(n,T,U=U,rpa=True)
            print(n,T,U,*[round(z,7) for z in (ch*U,*obs[2:7])])
        threshold=brentq(lambda U:lattice(n,T,U=U,rpa=True)[2]-1,1.1,.995/ch)
        print("threshold, U*maxchi",threshold,threshold*ch)

def bilayer():
    print("cross-scattering, eigenvalues: s+-, d++, d+-")
    for j in [.2,.5,.8]:
        levels=[-.5+1.2+j,.5-1.2+j,.5+1.2-j]
        print(j,levels)
        assert np.allclose(sorted(levels),np.linalg.eigvalsh(four(1.2,j,.5,.5))[1:])

# 5. 恢复传递频率。全频率轴截断为 -nf,...,nf-1，n 是单边动量点数。
from scipy.fft import rfftn,irfftn
@lru_cache(1)
def spectrum(n,nf,T):
    mu,X,Y,chi0,_=bare(n,T,.85,-.25)
    xi=-2*(X+Y)+X*Y-mu
    f=expit(-xi/T)
    m=2*nf
    chi=np.zeros((m,n,n))
    chi[0]=chi0
    nu2=(2*np.pi*T*np.arange(1,m))[:,None]**2
    for i in range(n//2+1):
        for j in range(i+1):
            d=(np.roll(xi,(i,j),(0,1))-xi).ravel()
            df=(f-np.roll(f,(i,j),(0,1))).ravel()
            z=((df*d)[None,:]/(d[None,:]**2+nu2)).mean(axis=1)
            for a,b in ((i,j),(j,i)):
                for aa in (a,-a):
                    for bb in (b,-b):
                        chi[1:,aa,bb]=z
    ww=((2*np.arange(-nf,nf)+1)*np.pi*T)[:,None,None]
    return xi,chi,ww

def convolver(V):
    m,n,_=V.shape
    size=(2*m,n,n)
    # 负的频率差排在末端，中间留空，禁止频率环绕
    vv=np.concatenate([V,np.zeros_like(V[:1]),V[:0:-1]],axis=0)
    kernel=rfftn(vv)
    def conv(y):
        return irfftn(kernel*rfftn(y,s=size),s=size)[:m]
    return conv

def test_conv():
    rng=np.random.default_rng(173)
    shape=(6,4,4)
    z,w=(rng.normal(size=shape) for _ in range(2))
    ind=np.indices(shape).reshape(3,-1)
    i,j,k=ind[:,:,None]-ind[:,None,:]
    direct=z[np.abs(i),j,k]@w.ravel()
    e=max(abs(direct-convolver(z)(w).ravel()))
    print("frequency FFT absolute error",e)
    assert e<1.e-10

def dynamic(n,nf,T,U):
    xi,chi,w=spectrum(n,nf,T)
    assert U*chi.max()<1
    s,c=chi/(1-U*chi),chi/(1+U*chi)
    g=T/(n*n)
    W=U**2*(1.5*s+.5*c-chi)
    Z=1-g*convolver(W)(-w/(w*w+xi*xi))/w
    assert np.min(Z)>0 and np.allclose(Z,Z[::-1])
    pair=convolver(U+U**2*(1.5*s-.5*c))
    l=2*nf*n*n
    idx=(-np.arange(n))%n
    out=[]
    v0=np.random.default_rng(151).normal(size=l)
    for z in (1.,Z):
        r=1/np.sqrt((z*w)**2+xi**2)
        def mv(x):
            xx=x.reshape(r.shape)
            xx=(xx+xx[::-1])/2
            xx=(xx+xx[:,idx,:][:,:,idx])/2
            return (-g*r*pair(r*xx)).ravel()
        op=LinearOperator((l,l),matvec=mv,dtype=float)
        vals,X=eigsh(op,k=1,which='LA',tol=2e-9,v0=v0,ncv=12)
        v=X[:,0]
        assert np.linalg.norm(mv(v)-v*vals[0])<1.e-7
        vv=v.reshape(r.shape)
        exch=(vv*vv.swapaxes(1,2)).sum()
        refl=(vv*vv[:,idx,:]).sum()
        out.append((vals[0],exch,refl))
    return np.array(out),[Z[nf].min(),Z[nf].max()]

def test_dynamics():
    test_conv()
    print("n nf T U, dynamic lambda/exchange/reflection, dressed lambda/exchange/reflection, Z extremes at piT")
    for n,nf,T,us in [(32,16,.04,[1.7]),(48,16,.04,[1.7]),(64,8,.04,[1.7]),
            (64,16,.04,[1.7]),(64,32,.04,[1.5,1.7,1.85,1.92,1.95]),
            (96,32,.04,[1.7,1.95]),(64,48,.04,[1.7]),
            (64,48,.02,[1.7,1.85]),(96,48,.02,[1.7,1.85])]:
        for U in us:
            out,rng=dynamic(n,nf,T,U)
            print(n,nf,T,U,np.round(out.ravel(),7),np.round(rng,4),flush=True)

# 6. 宽带、固定频谱、相同正常与异常核。T 表示 kBT/Omega。
from scipy.linalg import eigvalsh as sev
def lorentz(T,m):
    n=np.arange(m)
    h=1/(1+(2*np.pi*T*np.arange(2*m))**2)
    H=h[np.abs(n[:,None]-n[None,:])]+h[n[:,None]+n[None,:]+1]
    # 自能部分的 Matsubara 求和不截断
    B=2*np.cumsum(h[:m])-1
    return H,B,2*n+1

def regular(T,g,m):
    H,B,y=lorentz(T,m)
    r=1/np.sqrt(y/g+B)
    return sev(H*r[:,None]*r[None,:],subset_by_index=[m-1,m-1])[0]

def transition(g,eta,m):
    return brentq(lambda T:eta*regular(T,g,m)-1,1.e-5,20.,xtol=2e-12)
def cap(g,eta):
    k=(1+1/g)/eta
    return .5/brentq(lambda z:z/np.tanh(z)-k,1e-8,2*k)
def test_bounds():
    rng=np.random.default_rng(80)
    # 随机非等度图，不预设方阵分块；可变号本征向量也不预设
    err=[]
    for _ in range(300):
        N=int(rng.integers(3,8))
        m=10
        T=10**rng.uniform(-1.8,.4)
        r=rng.random((N,N))*10**rng.uniform(-1.5,.6)
        W=r+r.T
        np.fill_diagonal(W,0.)
        d=W.sum(1)
        eta=-np.linalg.eigvalsh(W/np.sqrt(d[:,None]*d[None,:]))[0]
        H,B,y=lorentz(T,m)
        D=(y[None,:]+d[:,None]*B[None,:]).ravel()
        A=-np.kron(W,H)/np.sqrt(D[:,None]*D[None,:])
        eig=np.linalg.eigvalsh(A)[-1]
        lb=eta*regular(T,min(d),m)
        ub=eta*regular(T,max(d),m)
        X=.5/T
        loose=eta*max(d)/(1+max(d))*X/np.tanh(X)
        assert lb<=eig+1e-10 and eig<=ub+1e-10 and ub<=loose+1e-10
        err.append((eig-lb,ub-eig,loose-ub))
    print("minimum margins for 300 graphs",np.min(err,axis=0))
    # 用相同截断的求和验证文中差平方恒等式
    n=np.arange(m); h=lambda j:1/(1+(.7*j)**2)
    minus=np.kron(W,h(n[:,None]-n[None,:]))
    plus=np.kron(W,h(n[:,None]+n[None,:]+1))
    w0=np.tile(2*n+1,N)
    w=w0+(minus-plus).sum(axis=1)
    f=rng.normal(size=N*m)
    left=-f@(minus+plus)@f-w@(f*f)
    right=-w0@(f*f)-.5*np.sum(minus*(f[:,None]+f)**2)+.5*np.sum(plus*(f[:,None]-f)**2)
    print("quadratic form absolute error",abs(left-right))
    assert np.isclose(left,right,rtol=1e-12)
    for g,eta in [(2,1),(2,.8),(2,.5),(2,1/2.4),(6,1/2.4),(np.inf,1/2.4)]:
        vals=[transition(g,eta,m) for m in (64,128,256,512)]
        print("g eta ceiling, Tc/Omega @64,128,256,512, energy meV for 38.6 K",g,eta,cap(g,eta),vals,38.6*.08617333262/vals[-1])
        assert vals[-1]<cap(g,eta)+1.e-10
    print("single-mode test at 14 meV")
    for eta in (1/2.40,1/2.36):
        print("eta",eta,"Tmax at 14meV",14*cap(np.inf,eta)/.08617333262,
              "Omega floor",38.6*.08617333262/cap(np.inf,eta))

def graph_cap(p,q):
    A=np.sqrt((1+p)*(1+q))
    return max((1+p+q)/((A+p)*(A+q)),p/(A+q))

def two_scales(g,eta,high,weight,m=256):
    # 在目标温度处测试 lambda，二种洛伦兹谱的零频强度占比分别为 1-w 和 w
    T=.08617333262*38.6
    H1,B1,y=lorentz(T/14,m)
    H2,B2,_=lorentz(T/high,m)
    z=1/np.sqrt(y/g+(1-weight)*B1+weight*B2)
    H=(1-weight)*H1+weight*H2
    return eta*sev(H*z[:,None]*z[None,:],subset_by_index=[m-1,m-1])[0]

def energy_tests():
    for p,q in [(.86,.54),(.84,.52),(.88,.56)]:
        eta=graph_cap(p,q)
        print("graph limit",p,q,eta,14*cap(np.inf,eta)/.08617333262)
        for r in np.geomspace((1+q)/(1+p),(1+p)/(1+q),101):
            W=-four(*inverse(p,q,r))
            d=W.sum(1)
            assert -np.linalg.eigvalsh(W/np.sqrt(d[:,None]*d[None,:]))[0]<=eta+1e-11
    for g in [2.,6.,np.inf]:
        for high in [80,160]:
            def F(w): return two_scales(g,1/2.4,high,w)-1
            print("g,high,lambda(0),lambda(1),one root",g,high,1+F(0),1+F(1),
                  brentq(F,0,1) if F(0)*F(1)<0 else None)

def additional_checks():
    kbT=.08617333262*38.6
    print("single mode energy lower bound",kbT/cap(np.inf,graph_cap(.86,.54)))
    x1,x2=14/(2*kbT),80/(2*kbT)
    f1,f2=x1/np.tanh(x1),x2/np.tanh(x2)
    print("eq13 necessary w (g=6)",(2.4*(1+1/6)-f1)/(f2-f1))
    for g,high,w in [(2,160,.96049),(6,80,.82211),(6,160,.52818)]:
        err=abs(two_scales(g,1/2.4,high,w,512)-1)
        print("512-frequency root check",g,high,w,err)
        assert err<4.e-6
    # 不同散射矩阵、不同能标同时存在的情况。直接检查式 (13)。
    rng=np.random.default_rng(831)
    margins=[]
    for _ in range(120):
        m,n=12,5
        A=np.zeros((n*m,n*m))
        D=np.tile(2*np.arange(m)+1.,(n,1))
        denom=np.ones(n)
        numerator=np.zeros(n)
        for _ in range(3):
            r=rng.random((n,n))
            W=r+r.T
            np.fill_diagonal(W,0.)
            d=W.sum(1)
            eta=-np.linalg.eigvalsh(W/np.sqrt(d[:,None]*d[None,:]))[0]
            temp=10**rng.uniform(-1.,.5)
            h,b,_=lorentz(temp,m)
            A-=np.kron(W,h)
            D+=d[:,None]*b[None,:]
            x=.5/temp
            denom+=d
            numerator+=eta*d*x/np.tanh(x)
        v=D.ravel()**(-.5)
        eig=np.linalg.eigvalsh(A*v[:,None]*v[None,:])[-1]
        margins.append(np.max(numerator/denom)-eig)
    print("120 multi-mode bounds: minimum margin",min(margins))
    assert min(margins)>=-1.e-10

def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as fm
    import matplotlib.ticker as mt
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Noto Sans CJK SC","Noto Sans CJK JP","SimHei","Microsoft YaHei","DejaVu Sans"],"axes.unicode_minus":False,"font.size":11,"axes.labelsize":11,"mathtext.fontset":"dejavusans"})
    ink,sea,red,grey,light="#102F43","#08756F","#B94628","#4D6676","#DCE6E8"
    fig=plt.figure(figsize=(13.3,9.1),facecolor="white")
    fig.text(.057,.93,"配对的形状与转变温度，能否由同一个模型解释？",fontsize=22,weight="bold",color=ink)
    fig.text(.058,.883,"高温超导研究笔记  01     /     模型计算与条件性检验",color=grey,fontsize=12)
    ax1=fig.add_axes([.083,.555,.38,.227])
    ax2=fig.add_axes([.575,.555,.376,.227])
    ax3=fig.add_axes([.083,.16,.38,.226])
    ax4=fig.add_axes([.575,.16,.376,.226])
    for ax,title in zip([ax1,ax2,ax3,ax4],["A   四格点的双空穴结合能","B   同样选出 d 波，配对强度差多少？","C   相同总耦合下的配对温度","D   单一能标假设的检验"]):
        ax.set_title(title,loc='left',color=ink,fontweight='bold',fontsize=13,pad=15)
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color(light)
        ax.tick_params(length=0,colors=grey,pad=5,labelsize=10)
        ax.grid(axis='y',color=light,lw=.8)
        ax.set_axisbelow(True)
        ax.xaxis.label.set_color(grey)
        ax.yaxis.label.set_color(grey)
    us=np.linspace(.12,8,125)
    b=np.array([binding(u) for u in us])
    ax1.axhline(0,color=ink,lw=1)
    ax1.fill_between(us,b,0,where=b>0,color=sea,alpha=.12)
    ax1.plot(us,b,color=sea,lw=2.8)
    ax1.plot([4.584],[0],marker='o',color=red)
    ax1.text(4.81,.013,"4.584 处变号",color=red,fontsize=10)
    ax1.text(.2,-.102,"结合能转负时，d 波跃迁仍然存在",color=grey,fontsize=10)
    ax1.set(xlim=(0,8.1),ylim=(-.13,.054),xlabel=r"$U/t$",ylabel=r"$B/t$")
    ax1.yaxis.set_major_locator(mt.MultipleLocator(.05))
    ds=dynamic(96,32,.04,1.7)[0][:,0]
    vv=[lattice(96,.04,U=1.7,rpa=True)[2],*ds]
    ax2.bar([0,1,2],vv,color=[ink,sea,sea],width=.5)
    ax2.axhline(1,color=red,lw=1.2,ls='--')
    ax2.text(2.36,1.04,"配对阈值",color=red,ha='right',fontsize=10)
    ax2.set(ylim=(0,1.54),ylabel="最大本征值",xticks=[0,1,2],xticklabels=["静态 RPA","保留频率依赖","再加一次自能"])
    for i,v in enumerate(vv):
        ax2.text(i,v+.045,f"{v:.3f}",color=ink,ha='center',weight='bold')
    ax2.text(.98,.9,r"$U/t=1.7,\quad k_BT/t=0.04$",ha='right',transform=ax2.transAxes,color=grey,fontsize=10)
    eta=np.linspace(.4,1,39)
    ax3.plot(eta,[cap(2,e) for e in eta],ls='--',color=grey,lw=2,label='解析上界')
    ax3.plot(eta,[transition(2,e,96) for e in eta],color=sea,lw=2.8,label='频率矩阵计算')
    ax3.scatter([1/2.4,1],[.022493,.21174],color=sea,zorder=3)
    ax3.legend(frameon=False,loc='upper left',labelcolor=ink,fontsize=10)
    ax3.set(xlim=(.38,1.02),ylim=(0,.41),ylabel=r"$k_B T_{pair}/\Omega$",xlabel="符号匹配程度  η     （每区总耦合 g = 2）")
    ratios=np.linspace(.37,.56,110)
    ax4.plot(ratios,[14*cap(np.inf,e)/.08617333262 for e in ratios],color=sea,lw=2.8)
    ax4.axhline(38.6,color=red,lw=1.4,ls='--')
    ax4.text(.374,39.35,"样品转变温度 38.6 K",color=red,fontsize=10)
    ge=graph_cap(.86,.54)
    ax4.scatter(ge,14*cap(np.inf,ge)/.08617333262,s=44,color=ink,zorder=5)
    ax4.annotate("条件性上界 34.9 K", (ge,34.8677),(.448,32.1),color=ink,fontsize=10,arrowprops=dict(arrowstyle='-',lw=.9,color=ink))
    ax4.set(xlim=(.37,.56),ylim=(29,50),xlabel="符号匹配程度  η     （单一能标 14 meV）",ylabel="温度上界（K）")
    ax4.xaxis.set_major_locator(mt.MultipleLocator(.04))
    fig.text(.056,.041,"A、B 为不同近似层次的模型检验。C、D 使用同一个频率核。D 的黑点取自拉曼耦合比的条件性反演，14 meV 是待检验的假设。",color=grey,fontsize=10)
    fig.savefig('pairing_results.png',dpi=170,bbox_inches='tight',pad_inches=.24)
    plt.close(fig)

if __name__=="__main__":
    if "--plot" in sys.argv:
        figure()
    else:
        check_plaquette()
        lattice_test()
        rpa_test()
        test_dynamics()
        test_model()
        tests_data()
        bilayer()
        test_bounds()
        energy_tests()
    additional_checks()
