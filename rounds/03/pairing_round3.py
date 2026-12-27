"""研究笔记 03，Python >=3.10，需要 NumPy 和 SciPy，画图另需 Matplotlib。
python3 pairing_round3.py --full   重建数据表
python3 pairing_round3.py --plot   从已生成的表画图
"""
import os, sys, csv
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.fft import rfftn, irfftn
from functools import lru_cache
from math import pi, sqrt
KB=.08617333262
def write_table(fn,rows):
    with open(fn,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

# 通过每个动量的静态值、能量加权矩以及少量非零虚频重建正谱
def gauss(mom,k):
    ix=np.add.outer(np.arange(k),np.arange(k))
    H=mom[:,ix]; J=mom[:,ix+1]
    d=np.sqrt(H.diagonal(axis1=1,axis2=2))
    C=np.linalg.cholesky(H/(d[:,None,:]*d[:,:,None]))
    inv=np.linalg.inv(d[:,:,None]*C)
    op=inv@J@inv.swapaxes(1,2)
    x,v=np.linalg.eigh((op+op.swapaxes(1,2))*.5)
    assert x.min()>-1e-8
    return np.maximum(x,0.),mom[:,0,None]*v[:,0,:]**2

def quadrature(c0,A,T,samples,length,bracket=False):
    """samples 是 {正整数频率下标: 响应数组}。A 为高频系数。静态零能项独立处理。"""
    ell=np.array(sorted(samples))
    m=len(ell); k=m//2+1
    assert m>0 and m%2==0 and ell[0]>=1
    mask=(A>1e-14)&(c0>1e-14)
    r=np.array([samples[j][mask]/c0[mask] for j in ell],dtype=np.longdouble)
    a=ell.astype(np.longdouble)**2
    mu=(A[mask]/c0[mask])/(2*pi*T)**2
    den=np.array([np.prod(np.delete(a,u)-a[u]) for u in range(m)])
    s=[((1-r)/(a*den)[:,None]).sum(0)]
    # D(x)=prod(x+a_j)。用部分分式算 dP/D 的矩，最后一项用精确一阶矩
    s+=[(r*((-a)**(u-1)/den)[:,None]).sum(0) for u in range(1,m+1)]
    D=np.polynomial.polynomial.polyfromroots(-a)
    s.append(mu-sum(D[h-1]*s[h] for h in range(1,m+1)))
    s=np.array(s,dtype=float).T
    x,p=gauss(s,k)
    p*=np.prod(x[:,:,None]+a.astype(float),axis=-1)
    np.testing.assert_allclose(p.sum(1),1,atol=2e-8)
    np.testing.assert_allclose((p*x).sum(1),mu,rtol=1e-7,atol=1e-9)
    out=np.zeros((length,*c0.shape));out[0]=c0
    for h in range(1,length):out[h,mask]=c0[mask]*(p*x/(x+h*h)).sum(1)
    for h in ell: np.testing.assert_allclose(out[h],samples[h],atol=1e-9,rtol=1e-7)
    if not bracket:return out
    # 对 x dP/D 作 k-1 节点求积，构成另一侧界
    y,b=gauss(s[:,1:],k-1)
    b*=np.prod(y[:,:,None]+a.astype(float),axis=-1)
    other=np.zeros_like(out);other[0]=c0
    for h in range(1,length):other[h,mask]=c0[mask]*(b/(y+h*h)).sum(1)
    for h in ell:np.testing.assert_allclose(other[h],samples[h],atol=1e-9,rtol=1e-7)
    return out,np.minimum(out,other),np.maximum(out,other)

def poles(C,A,T,idx=(1,2,4,8),bracket=False):
    return quadrature(C[0],A,T,{j:C[j] for j in idx},len(C),bracket)

def audit(s,A,T):
    ix=np.unravel_index(np.argmax(s[0]),A.shape)
    mask=A>1.e-14
    mu=A/s[0]
    bound=mu/(mu+(2*pi*T)**2)
    print('peak',ix,'value, A, mu, r, Jensen',s[0][ix],A[ix],mu[ix],(s[1]/s[0])[ix],bound[ix])
    for label,r in [('shared',0*s[0]),('static8',s[0]/s[0].max()),('r8',s[1]/s[0])]:
        d=A.copy()
        v=s[1].copy()
        bins=np.minimum(7,(8*r).astype(int))
        for i in np.unique(bins[mask]):
            ss=(bins==i)&mask
            w=s[0,ss]/s[0,ss].sum()
            v[ss]=w*s[1,ss].sum()
            d[ss]=w*A[ss].sum()
        print(label,'normalised moment L1, peak ratio, overshoots',
              abs(d-A).sum()/A.sum(),d[ix]/A[ix],np.sum((v/s[0]>bound+1e-10)&mask))
    print('actual overshoots',np.sum((s[1]/s[0]>bound+1.e-10)&mask))

# 与第二轮相同的动量周期、频率补零约定
@lru_cache(2)
def bare(n,T,fill,tp):
    k = 2*np.pi*np.arange(n)/n
    X,Y = np.meshgrid(np.cos(k),np.cos(k),indexing='ij')
    en = -2*(X+Y)-4*tp*X*Y
    mu = brentq(lambda m: 2*expit((m-en)/T).mean()-fill,-9,9)
    xi = en-mu
    f = expit(-xi/T)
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

from scipy.fft import rfftn,irfftn
@lru_cache(1)
def spectrum(n,nf,T,fill,tp=-.25):
    mu,X,Y,chi0,_=bare(n,T,fill,tp)
    xi=-2*(X+Y)-4*tp*X*Y-mu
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
    A=4*(f*X).mean()*(2-X-Y)-8*tp*(f*X*Y).mean()*(X*Y-1)
    for i,j in [(0,0),(1,0),(n//2,n//2),(n//4,n//3)]:
        direct=(f*(np.roll(xi,(i,j),(0,1))+np.roll(xi,(-i,-j),(0,1))-2*xi)).mean()
        assert abs(A[i,j]-direct)<1e-11
    return xi,chi,ww,A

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

def vertices(C,U):
    assert U*C.max()<1.
    s=C/(1-U*C); c=C/(1+U*C)
    return U+U**2*(1.5*s-.5*c),U**2*(1.5*s+.5*c-C)
def eig_pair(vp,P,g):
    pair=convolver(vp)
    n=P.shape[1];idx=(-np.arange(n))%n
    def mv(x):
        xx=x.reshape(P.shape)
        xx=(xx+xx[::-1])/2
        xx=(xx+xx[:,idx,:][:,:,idx])/2
        return (-g*P*pair(P*xx)).ravel()
    L=P.size;op=LinearOperator((L,L),matvec=mv,dtype=float)
    vals,F=eigsh(op,k=1,which='LA',tol=1.e-9,v0=np.random.default_rng(151).normal(size=L),ncv=14)
    v=F[:,0]
    assert np.linalg.norm(mv(v)-v*vals[0])<5.e-8
    v=v.reshape(P.shape)
    return vals[0],v,(v*v.swapaxes(1,2)).sum(),(v*v[:,idx,:]).sum()

def solve_band(xi,w,C,U,T):
    vp,vn=vertices(C,U)
    g=T/xi.size
    z=1+g*convolver(vn)(w/(w*w+xi*xi))/w
    assert z.min()>0
    P=1/np.sqrt((z*w)**2+xi**2)
    l,v,a,b=eig_pair(vp,P,g)
    return l,a,b

def band_bound(xi,w,lo,hi,U,T):
    g=T/xi.size
    V1,N1=vertices(lo,U);V2,N2=vertices(hi,U)
    assert np.min(V2-V1)>-1e-10 and np.min(N2-N1)>-1e-10
    v=(V1+V2)*.5;vn=(N1+N2)*.5
    e=convolver(np.maximum(0,V2-V1)*.5)
    u=w/(w*w+xi*xi)
    z=1+g*convolver(vn)(u)/w
    dz=g*convolver(np.maximum(0,N2-N1)*.5)(abs(u))/abs(w)
    P=1/np.sqrt((z*w)**2+xi**2)
    hmin=(((np.maximum(z-dz,0)*w)**2+xi**2)*P**2).min()
    hmax=((z+dz)**2*w**2+xi**2)*P**2
    assert hmin>0
    l,v,_,_=eig_pair(v,P,g)
    # 非负误差包络的谱半径上界
    def env(x):return g*P*e(P*x)
    f=P.copy()
    for _ in range(9):
        t=env(f)
        if t.max()<1.e-16:break
        f=t/t.max()+1.e-9
    ub=(env(f)/f).max()
    low=l-(abs(v)*env(abs(v))).sum()
    return (low/(v*v*hmax).sum() if low>=0 else low/hmin),(l+ub)/hmin,l,ub,hmin

def test_case(n,nf,T,fill,U,tp=-.25,idx=(1,2,4,8)):
    xi,C,w,A=spectrum(n,nf,T,fill,tp)
    print('case',n,nf,T,fill,U,tp,'Stoner',U*C.max())
    v=solve_band(xi,w,C,U,T);print('reference',v,flush=True)
    for nodes in [(1,2),idx]:
        B,lo,hi=poles(C,A,T,nodes,True)
        s=C/(1-U*C)
        assert (lo-C).max()<1e-7 and (C-hi).max()<1e-7
        match=np.max(abs(poles(s,A,T,nodes)-B/(1-U*B)))
        ratio=solve_band(xi,w,B,U,T)
        bd=band_bound(xi,w,lo,hi,U,T)
        print(nodes,'err %',100*(ratio[0]/v[0]-1),'lambda',ratio,'range',bd,'commutation',match,flush=True)
        assert bd[0]-1e-7<v[0]<bd[1]+1e-7

def band_run():
    test_conv()
    n,nf=40,20
    rows=[]
    for tag,tps,fills,temps,st in [
          ('old',[-.25],[.60,.70,.80,.90,1.,1.10],[.03,.06],[.55,.80,.94]),
          ('new',[-.4,0.,.2],[.65,.90,1.07],[.018,.08],[.60,.94])]:
        for tp in tps:
            for fill in fills:
                for T in temps:
                    xi,C,w,A=spectrum(n,nf,T,fill,tp)
                    B=poles(C,A,T,(1,2))
                    H,lo,hi=poles(C,A,T,(1,2,4,8),True)
                    assert (lo-C).max()<1e-7 and (C-hi).max()<1e-7
                    for a in st:
                        U=a/C[0].max()
                        l,x,y=solve_band(xi,w,C,U,T)
                        b,x2,y2=solve_band(xi,w,B,U,T)
                        h,x3,y3=solve_band(xi,w,H,U,T)
                        v1,v2,_,_,_=band_bound(xi,w,lo,hi,U,T)
                        assert v1-1e-7<l<v2+1e-7
                        print(tag,tp,fill,T,a,'full,p2,p3,lo,hi',np.round([l,b,h,v1,v2],7),flush=True)
                        rows.append(dict(grid=tag,tp=tp,fill=fill,T=T,Stoner=a,U=U,ref=l,
                                     pole2=b,pole3=h,error2=100*abs(b/l-1),error3=100*abs(h/l-1),
                                     lower=v1,upper=v2,swap=x,reflection=y,change2=int(max(abs(x-x2),abs(y-y2))>.1),
                                     change3=int(max(abs(x-x3),abs(y-y3))>.1)))
        for k in ['error2','error3']:
            errors=np.array([a[k] for a in rows if a['grid']==tag])
            print(tag,k,'median,mean,max',np.median(errors),np.mean(errors),np.max(errors),flush=True)
    write_table('round3_band.csv',rows)
# 4 站点正方形 ED。各条边只计一次，k=0,X,Y,Q，t=1。全粒子数扇区。
from scipy.special import zeta
phase=np.array([[1,1,1,1],[1,-1,-1,1],[1,1,-1,-1],[1,-1,1,-1]],float)
ener=np.array([-2.,0.,0.,2.])
def plaquette_ops():
    c=np.zeros((4,2,256,256))
    for i in range(8):
        for m in range(256):
            if (m>>i)&1:c[i//2,i%2,m-(1<<i),m]=(-1)**((m%(1<<i)).bit_count())
    ck=np.einsum('ab,bsij->asij',.5*phase,c)
    site=np.array([[(np.arange(256)>>(2*i+s))&1 for s in range(2)] for i in range(4)])
    spin=phase@(site[:,0]-site[:,1])/np.sqrt(8.)
    num=site.sum((0,1))
    V=(site[:,0]*site[:,1]).sum(0)
    pair=(ck[1,1]@ck[1,0]-ck[2,1]@ck[2,0])/np.sqrt(2.)
    H0=sum(ener[k]*ck[k,s].T@ck[k,s] for k in (0,3) for s in (0,1))
    siteH=-sum(c[i,s].T@c[(i+1)%4,s]+c[(i+1)%4,s].T@c[i,s] for i in range(4) for s in (0,1))
    assert np.allclose(H0,siteH)
    return ck,spin,num,V,pair,H0
plaquette_ops=lru_cache(1)(plaquette_ops)

@lru_cache(2)
def transitions(U):
    ck,spin,num,V,pair,H0=plaquette_ops()
    E=np.zeros(256);B=np.zeros_like(H0)
    H=H0+np.diag(U*V)
    for n in range(9):
        ix=np.where(num==n)[0]
        E[ix],B[np.ix_(ix,ix)]=np.linalg.eigh(H[np.ix_(ix,ix)])
    assert np.max(abs(H@B-B*E))<3e-12
    def compact(w):
        i,j=np.where(abs(w)>5e-13)
        return i,j,w[i,j]**2
    Z=[compact(B.T@op@B) for op in ck[:,0]]
    S=[compact(B.T@(s[:,None]*B)) for s in spin]
    return E,num,(V@(B*B))/4,Z,S,compact(B.T@pair@B)
def state(E,N,T,fill):
    def weights(mu):
        a=E-mu*N
        p=np.exp(-(a-a.min())/T)
        return a,p/p.sum()
    mu=float(E[N==8][0])/8 if fill==1. else brentq(lambda x:N@weights(x)[1]/4-fill,-20.,35.,xtol=1.e-13)
    assert abs(N@weights(mu)[1]/4-fill)<1.e-10
    return mu,*weights(mu)

def ed_data(U,T,fill,M,checkfield=False):
    E,N,V,Z,S,D=transitions(U)
    mu,a,p=state(E,N,T,fill)
    double=p@V
    def boson(op):
        i,j,z=op; e=a[j]-a[i]
        v=np.divide(p[i]-p[j],e,out=.5*(p[i]+p[j])/T,where=abs(e)>1.e-9)*z
        return v,e
    v,e=boson(D)
    exact=v.sum()
    if checkfield:
        # 以实源场耦合 D+D†，巨势二阶差分检验静态配对响应的因子
        _,_,_,V0,op,H0=plaquette_ops()
        def grand(h):
            t=np.linalg.eigvalsh(H0+np.diag(U*V0-mu*N)-h*(op+op.T))
            return t.min()-T*np.log(np.exp(-(t-t.min())/T).sum())
        h=1.e-4
        fd=(2*grand(0)-grand(h)-grand(-h))/(2*h*h)
        assert abs(fd-exact)<3.e-6
        print('source test',U,T,fill,exact,fd,flush=True)
    w=pi*T*(2*np.arange(M)+1.)
    nw2=(2*pi*T*np.arange(1,2*M))**2
    G=np.zeros((4,M),complex); chi=np.zeros((4,2*M))
    nks=[];ms=[];et=[];A=[]
    for k,op in enumerate(Z):
        i,j,z=op;e=a[j]-a[i];r=z*(p[i]+p[j])
        assert abs(r.sum()-1)<1e-10
        nks.append(z@p[j])
        # 精确的费米子谱矩
        m1,m2=(r@(e**u) for u in (1,2))
        assert abs(m1-(ener[k]-mu+U*fill/2))<1e-9 and abs(m2-m1*m1-U**2*fill/2*(1-fill/2))<1.e-8
        ms.append((m1,m2))
        use=r>1.e-19
        G[k]=np.sum(r[use]/(1j*w[:,None]-e[use]),axis=1)
    nks=np.array(nks)
    assert abs(2*nks.mean()-fill)<1.e-10
    for q,op in enumerate(S):
        i,j,z=op;v,e=boson(op)
        et.append(z@p[i]);A.append(v@(e*e))
        kinetic=.5*nks@(ener[np.arange(4)^q]-ener)
        assert abs(kinetic-A[-1])<1e-9
        chi[q,0]=v.sum()
        use=(v>1e-19)&(abs(e)>1e-9)
        chi[q,1:]=(1/(nw2[:,None]+e[use]**2))@(v[use]*e[use]**2)
    assert np.max(abs(chi[0,1:]))<1.e-11
    assert abs(np.mean(et)-(fill/2-double))<1e-10
    assert np.max(abs(G[1]-G[2]))<1e-10
    m1,m2=ms[1]
    # 正负费米频率在截断外的 GG 尾和，保留至 omega^-4
    tail=2*T*(zeta(2,M+.5)/(2*pi*T)**2+(m1*m1-2*m2)*zeta(4,M+.5)/(2*pi*T)**4)
    return mu,double,exact,w,G,chi,tail,np.array(A),np.array(et),nks

def ladder_base(T,G,chi):
    M=G.shape[1]; n=np.arange(M)
    s=chi[3]-chi[0]
    H=s[abs(n[:,None]-n)]+s[n[:,None]+n+1]
    u=abs(G[1])
    return T*.25*H*u[:,None]*u,u
def low_g2(T,G,chi):
    M=G.shape[1]
    A=1j*pi*T-1/G[1,0]
    den=(T/4)*np.sum((chi[:,:M]-chi[:,1:M+1])*G[1^np.arange(4)].imag)
    return A.imag/den
def calc_ed(U,T,fill,M=128,checkfield=False):
    mu,double,exact,w,G,C,tail,A,et,occ=ed_data(U,T,fill,M,checkfield)
    K,u=ladder_base(T,G,C)
    val,b=eigh(K)
    wt=2*T*(b.T@u)**2
    P=wt.sum()+tail
    def response(g2):
        return (wt/(1.-g2*val)).sum()+tail if g2*val[-1]<1 else np.nan
    high=U**2*(fill/2)*(1-fill/2)/(fill/2-double)
    low=low_g2(T,G,C) if U else 0.
    if not U:assert abs(P-exact)<5.e-8
    lam0=val[-1]
    fit=brentq(lambda g:response(g)-exact,0,(1.-1e-10)/lam0) if P<exact and lam0>0 else np.nan
    return dict(U=U,T=T,fill=fill,M=M,mu=mu,D=double,C0=C[0,0],CQ=C[3,0],
       A_Q=A[3],r_Q=C[3,1]/C[3,0],S_Q=et[3],Gabs1=u[0],pair_exact=exact,bubble=P,
       enhancement=exact/P,g2_high=high,g2_low=low,g2_fit=fit,lambda_hi=lam0*high,
       lambda_lo=lam0*low,pair_hi=response(high),pair_lo=response(low))

def moment_test(U,T,fill,check=False):
    # 由 G 的四阶能量矩独立提取归一化自能的均值和方差，避免实频解析延拓
    E,N,V,ops,_,_=transitions(U)
    mu,a,p=state(E,N,T,fill)
    u=fill/2;v=u*(1-u);M=U**2*v
    first=[];var=[];G=[]
    for i,j,z in ops:
        e=a[j]-a[i];r=z*(p[i]+p[j])
        m1,m2,m3,m4=[r@(e**h) for h in range(1,5)]
        assert abs(m2-m1*m1-M)<5.e-10
        b=(m3-2*m1*m2+m1**3)/M
        c=(m4-2*m1*m3-m2*m2+3*m1*m1*m2-m1**4)/M
        first.append(b)
        var.append(c-b*b)
        G.append(r@(1./(1j*pi*T-e)))
    G=np.array(G);first=np.array(first);var=np.array(var)
    R=-(1j*pi*T-1/G).imag/(M*(-G.imag).max())
    if check:
        # 不用 Dyson 级数，直接把算符的 Lehmann 向量投影到 c 和 psi 的正交补
        var2=[]
        for k,(i,j,z) in enumerate(ops):
            e=a[j]-a[i];w=np.sqrt(z*(p[i]+p[j]))
            b=w*(e-ener[k]+mu-U*u)/np.sqrt(M)
            np.testing.assert_allclose([w@b,b@b],[0,1],atol=2e-9)
            y=e*b
            assert abs(b@y-first[k])<1.e-8
            y-=w*(w@y)+b*(b@y)
            var2.append(y@y)
        np.testing.assert_allclose(var,var2,atol=3e-7,rtol=1e-8)
        # 热平均中的局域算符范数，独立检查强耦合上界
        ck,spin,num,d,op,H0=plaquette_ops()
        h=H0+np.diag(U*d);B=np.zeros_like(h)
        for n in range(9):
            ind=np.where(num==n)[0]
            B[np.ix_(ind,ind)]=np.linalg.eigh(h[np.ix_(ind,ind)])[1]
        c0=ck.sum(0)/2
        psi=(c0[1].T@c0[1]-u*np.eye(256))@c0[0]
        Y=psi@H0-H0@psi
        norm=((Y@B)**2+(Y.T@B)**2).sum(0)@p
        assert abs(norm/v-np.mean((first-U*(1-u)+mu)**2)-var.mean())<1.e-7
        assert norm<=2*(1+np.sqrt(v))**2+1.e-7
    return M,first,var,R

def ed_run():
    rows=[]
    for U in [0,.05,.1,.5,1.,2.,4.,5.,6.,8.,12.]:
        for T in [.125,.25,.5]:
            for fill in [.65,.75,.85,.95,1.]:
                r=calc_ed(U,T,fill,M=128,checkfield=(U==4. and T==.125 and fill in [.85,1.]))
                if U>0:
                    M,b,var,R=moment_test(U,T,fill,check=(T==.125 and fill==.85))
                else:
                    M=0.;b=var=R=np.full(4,np.nan)
                r.update(Mass=M,SigMean0=b[0],SigMeanX=b[1],SigMeanQ=b[3],
                        Var0=var[0],VarX=var[1],VarQ=var[3],VarMean=var.mean(),
                        minVarianceRatio=min(var)/M if U else np.nan,
                        maxLowRatio=max(R),XLowRatio=R[1])
                rows.append(r)
        print('plaquette done U',U,flush=True)
    write_table('round3_plaquette.csv',rows)
    for U,fill in [(4.,1.),(4.,.85),(6.,.85),(8.,.85)]:
        for m in (64,128,256,512):
            r=calc_ed(U,.125,fill,m)
            print("ED convergence",U,fill,m,*(round(r[k],9) for k in
                    ('pair_exact','bubble','g2_high','g2_low','g2_fit','lambda_hi','lambda_lo','pair_lo')),flush=True)

# 四区图。每种路径各固定零频值、二阶能量矩和指定温度的等时权重
EDGE=np.array([93.,77.,70.])/240.
ELL=70./240
EPS=np.array([2.,60.,145.,300.])
T0=38.6
def weights_4():
    x=EPS
    A=np.array([np.ones(4),x*x/x[-1]**2,x/np.tanh(x/(2*KB*T0))/x[-1]])
    v=np.linalg.svd(A)[2][-1]
    if v[0]<0:v=-v
    a=np.maximum(v,0.);b=np.maximum(-v,0.)
    a/=a.sum();b/=b.sum()
    np.testing.assert_allclose(A@a,A@b,atol=1e-13)
    return a,b

@lru_cache(8)
def build_4(T,M):
    a,b=weights_4()
    n=np.arange(M)
    h=EPS[:,None]**2/(EPS[:,None]**2+(2*pi*KB*T*np.arange(2*M))**2)
    hh=h[:,np.abs(n[:,None]-n)]+h[:,n[:,None]+n+1]
    w=(2*n+1)/6+(ELL*a+(1-ELL)*b)@(2*np.cumsum(h[:,:M],axis=1)-1)
    k=hh/np.sqrt(w[:,None]*w[None,:])
    return np.einsum('i,ijk->jk',a,k),np.einsum('i,ijk->jk',b,k),k

def level(A):
    return eigvalsh(A,subset_by_index=[len(A)-1]*2,check_finite=False)[0]
def l4(T,M,j,y):
    a,b,_=build_4(T,M)
    return level((ELL-2*y)*a+(1-ELL-2*(EDGE[j]-y))*b)
def states4(T,M,y):
    return np.array([l4(T,M,j,y[j]) for j in [2,1,0]])
def full4(M,y):
    a,b=weights_4()
    w=a[:,None]*y+b[:,None]*(EDGE-y)
    assert w.min()>=-1e-13
    np.testing.assert_allclose(w.sum(1),ELL*a+(1-ELL)*b)
    np.testing.assert_allclose(w.sum(0),EDGE)
    np.testing.assert_allclose(EPS**2@w,((EPS**2)@a)*EDGE)
    c=EPS/np.tanh(EPS/(2*KB*T0))
    np.testing.assert_allclose(c@w,(c@a)*EDGE)
    _,_,K=build_4(T0,M)
    mat=np.zeros((4*M,4*M))
    for (z,p,r),F in zip(w,K):
        mat-=np.kron([[0,r,z,p],[r,0,p,z],[z,p,0,r],[p,z,r,0]],F)
    return level(mat)
def test4():
    a,b=weights_4()
    h=EPS**2/(EPS**2+(2*pi*KB*T0)**2)
    print('templates',a,b,'r1',h@a,h@b)
    for m in (64,128,256,512):
        for j in (2,1):
            c=brentq(lambda z:l4(T0,m,j,z)-1,0,ELL)
            # 其余两族平均分摊
            y=np.full(3,(ELL-c)/2)
            y[j]=c
            v=states4(T0,m,y)
            print('four',m,j,y,v, 'above and below', max(states4(T0+.2,m,y)),max(states4(T0-.2,m,y)))
            assert abs(max(v)-1)<1e-10 and np.argmax(v)==2-j
            if m<=128:assert abs(full4(m,y)-1)<1e-10
            if m==128:
                ts=np.geomspace(7.,350.,65)
                z=np.array([max(states4(t,m,y))-1 for t in ts])
                print('crossings',sum(z[1:]*z[:-1]<0))

def meshchecks():
    x,C,w,A=spectrum(96,32,.04,.85)
    audit(C/(1-1.7*C),A,.04)
    test_case(96,32,.04,.85,1.7)
    for tp,fill,T,st in [(-.4,.65,.018,.60),(.2,.65,.018,.94),(-.25,.60,.03,.55)]:
        U=st/bare(40,T,fill,tp)[3].max()
        for n,nf in [(40,20),(64,32),(96,48)]:
            x,C,w,A=spectrum(n,nf,T,fill,tp)
            if U*C.max()>=1:
                print('magnetic pole',n,tp,U*C.max());continue
            B=poles(C,A,T,(1,2))
            H=poles(C,A,T)
            L=np.array([solve_band(x,w,c,U,T) for c in (C,B,H)])
            print('mesh',tp,fill,T,st,U,n,nf,'Stoner',U*C.max(),'levels and sym',L.ravel(),
                  'err pct',abs(L[1:,0]/L[0,0]-1)*100,flush=True)

def noise_test():
    n,nf,T,fill=40,20,.04,.85
    xi,C,w,A=spectrum(n,nf,T,fill)
    rng=np.random.default_rng(762)
    U=1.7
    true=solve_band(xi,w,C,U,T)[0]
    for noise in [1e-6,1e-4,1e-3]:
        failed=[];r=[]
        for j in range(16):
            samples={h:C[h]*(1+noise*rng.uniform(-1,1)) for h in [1,2,4,8]}
            try:
                H=quadrature(C[0],A,T,samples,len(C))
            except (AssertionError,np.linalg.LinAlgError):
                failed.append(j);continue
            r.append(abs(solve_band(xi,w,H,U,T)[0]/true-1)*100)
        print('noise stress',noise,'failed',len(failed),'of 16, max error of accepted',max(r,default=None),flush=True)

# 独立实现。用自旋分解的粒子数扇区检查多种小晶格的正常态矩
from itertools import product
def independent_cluster(nx,ny,U,T,fills):
    sites=list(product(range(nx),range(ny)));n=len(sites)
    bonds=set()
    for i,(x,y) in enumerate(sites):
        for dst in [((x+1)%nx,y),(x,(y+1)%ny)]:
            j=sites.index(dst)
            if i!=j:bonds.add(tuple(sorted((i,j))))
    zdeg=2*len(bonds)/n
    phases=np.array([[np.exp(-2j*pi*(k*x/nx+h*y/ny)) for x,y in sites]
                     for k,h in sites])/np.sqrt(n)
    masks=[[x for x in range(1<<n) if x.bit_count()==m] for m in range(n+1)]
    hopping=[np.zeros((1,1))]
    ck=[None]
    for m in range(1,n+1):
        ann=np.zeros((n,len(masks[m-1]),len(masks[m])))
        for j,b in enumerate(masks[m]):
            for i in range(n):
                if (b>>i)&1:
                    r=masks[m-1].index(b-(1<<i))
                    ann[i,r,j]=(-1)**((b%(1<<i)).bit_count())
        h=-sum(ann[i].T@ann[j]+ann[j].T@ann[i] for i,j in bonds)
        hopping.append(h)
        ck.append(np.einsum('ki,iab->kab',phases,ann))
    ek=(phases@hopping[1]@phases.conj().T).diagonal().real
    vec={};ind={};ee=[];ns=[]
    for a,b in product(range(n+1),repeat=2):
        double=[(i&j).bit_count() for i in masks[a] for j in masks[b]]
        H=np.kron(hopping[a],np.eye(len(masks[b])))+np.kron(np.eye(len(masks[a])),hopping[b])+np.diag(U*np.array(double))
        e,v=np.linalg.eigh(H)
        ind[a,b]=slice(len(ee),len(ee)+len(e))
        vec[a,b]=v
        ee.extend(e);ns.extend([a+b]*len(e))
    E,N=np.array(ee),np.array(ns);assert len(E)==4**n
    data=[]
    for fill in fills:
        def thermo(mu):
            a=E-mu*N;p=np.exp(-(a-a.min())/T);return a,p/p.sum()
        mu=U/2 if fill==1. and (nx%2==0 and (ny==1 or ny%2==0)) else brentq(lambda x:N@thermo(x)[1]/n-fill,-25,35,xtol=1.e-13)
        assert abs(N@thermo(mu)[1]/n-fill)<1.e-10
        data.append((mu,*thermo(mu)))
    # 将全部动量的谱矩和 G(i pi T) 同时求出
    results=np.zeros((len(fills),n,7))
    for a,b in product(range(1,n+1),range(n+1)):
        idx,jdx=ind[a-1,b],ind[a,b]
        A=vec[a-1,b];B=vec[a,b]
        W=[]
        for C in ck[a]:
            op=(C@B.reshape(len(masks[a]),-1)).reshape(len(A),len(B))
            W.append(abs(A.T@op).ravel()**2)
        W=np.array(W)
        for r,(mu,eps,p) in enumerate(data):
            de=(eps[jdx][None,:]-eps[idx][:,None]).ravel()
            pp=(p[idx][:,None]+p[jdx][None,:]).ravel()
            gf=1/(1j*pi*T-de)
            k=np.stack([pp,pp*de,pp*de**2,pp*de**3,pp*de**4,pp*gf.real,pp*gf.imag])
            results[r]+=W@k.T
    out=[]
    for r,fill in enumerate(fills):
        mu=data[r][0];v=fill/2*(1-fill/2);M=U**2*v
        m0,m1,m2,m3,m4,gr,gi=results[r].T
        np.testing.assert_allclose(m0,1.,atol=2.e-10)
        np.testing.assert_allclose(m1,ek-mu+U*fill/2,atol=3.e-9)
        np.testing.assert_allclose(m2-m1*m1,M,atol=3.e-9)
        b=(m3-2*m1*m2+m1**3)/M
        var=(m4-2*m1*m3-m2*m2+3*m1*m1*m2-m1**4)/M-b*b
        R=-(1j*pi*T-1/(gr+1j*gi)).imag/(M*(-gi).max())
        assert var.mean()<=zdeg*(1+1/sqrt(v))**2+1e-7
        if nx==ny==2:
            _,b0,v0,r0=moment_test(U,T,fill)
            np.testing.assert_allclose(var,v0,atol=1e-8)
            np.testing.assert_allclose(R,r0,atol=1e-9)
        out.append(dict(nx=nx,ny=ny,U=U,T=T,fill=fill,mu=mu,M=M,Var_min=var.min(),
                 Var_mean=var.mean(),Var_max=var.max(),upper_bound=zdeg*(1+1/sqrt(v))**2,
                 minVarianceRatio=var.min()/M,maxLowRatio=R.max()))
    return out

def clusters():
    rows=[]
    for nx,ny in [(2,2),(6,1),(3,2)]:
        for U in [2.,4.,6.,8.,12.]:
            rr=independent_cluster(nx,ny,U,.125,[.75,.85,1.])
            rows.extend(rr)
            print('cluster',nx,ny,U,[[round(a[x],5) for x in ('fill','minVarianceRatio','maxLowRatio')] for a in rr],flush=True)
    write_table('round3_clusters.csv',rows)

# 由湮灭一个 d 波对时改变的双占据数分解静态响应
@lru_cache(1)
def occupation_basis(U):
    _,_,N,V,D,H0=plaquette_ops()
    H=H0+np.diag(U*V)
    E=np.zeros(256);B=np.zeros_like(H)
    for n in range(9):
        ix=np.where(N==n)[0]
        E[ix],B[np.ix_(ix,ix)]=np.linalg.eigh(H[np.ix_(ix,ix)])
    r=V[None,:]-V[:,None]
    Ds=np.array([D*(r==i) for i in range(3)])
    assert np.max(abs(Ds.sum(0)-D))<1e-13
    assert np.max(abs(D@H0-H0@D))<1e-13
    return np.array([B.T@op@B for op in Ds]),E,N

def occupation(U,T,fill,ref):
    Ds,E,N=occupation_basis(U)
    mu,a,p=state(E,N,T,fill)
    d=a[None,:]-a[:,None]
    w=np.divide(p[:,None]-p[None,:],d,out=.5*(p[:,None]+p[None,:])/T,where=abs(d)>1e-9)
    C=np.einsum('ijk,ljk,jk->il',Ds,Ds,w)
    assert abs(C.sum()-ref)<1e-11
    assert np.linalg.eigvalsh(C).min()>-1e-10
    _,_,_,ops,_,_=transitions(U)
    i,j,z=ops[1];occ=z@p[j]
    factor=U*np.arange(3)-2*mu
    assert abs(factor@C.sum(1)-(1-2*occ))<1.e-10
    return C,occ

def mixed_bubble(U,T,fill):
    # X 点拆成两种费米算符，湮灭时双占据数减 0 或 1
    E,N,_,ops,_,_=transitions(U)
    mu,a,p=state(E,N,T,fill)
    i,j,z=ops[1];r=z*(p[i]+p[j]); de=a[j]-a[i]
    h=(de+mu)/U
    keep=r>1e-16
    r,de,h=r[keep],de[keep],h[keep]
    # 等能跃迁合并以加速静态泡的双重 Lehmann 和
    _,ix=np.unique(np.round(de,10),return_inverse=True)
    w=np.bincount(ix,r);de=np.bincount(ix,r*de)/w;h=(de+mu)/U
    l=np.stack([1-h,h])
    z=np.einsum('an,bn,n->abn',l,l,w)
    np.testing.assert_allclose(z.sum(-1),np.diag([1-fill/2,fill/2]),atol=1e-10)
    s=de[:,None]+de[None,:]
    f=expit(-de/T)
    y=np.divide(1-f[None,:]-f[:,None],s,out=(f[:,None]*(1-f[:,None])/T)+np.zeros_like(s),where=abs(s)>1e-9)
    out=np.zeros((3,3))
    for a,b,c,d in product(range(2),repeat=4):
        out[a+b,c+d]+=z[a,c]@y@z[b,d]
    return out

def occupancy_table():
    rows=[]
    for U in [.05,.1,.5,1.,2.,4.,5.,6.,8.,12.]:
        for T in [.125,.25,.5]:
            for fill in [.65,.75,.85,.95,1.]:
                mu,_,ref,_,G,_,tail,*_=ed_data(U,T,fill,128)
                full,occ=occupation(U,T,fill,ref)
                bub=mixed_bubble(U,T,fill)
                assert abs(bub.sum()-(2*T*(abs(G[1])**2).sum()+tail))<2.e-6
                diff=full-bub
                r=diff.sum(1)
                error=r[1]+2*r[2]-2*mu*diff.sum()/U
                assert abs(error)<1.e-8
                row=dict(U=U,T=T,fill=fill,mu=mu,occ_X=occ,chi_d=ref,bubble_exact=bub.sum(),
                         delta=diff.sum(),delta0=r[0],delta1=r[1],delta2=r[2],residual=error)
                for k,a in zip(['C','B','D'],(full,bub,diff)):
                    for i,j in zip(*np.triu_indices(3)):
                        row[k+str(i)+str(j)]=a[i,j]
                rows.append(row)
    print('pair identity max residual',max(abs(r['residual']) for r in rows))
    write_table('round3_pair_channels.csv',rows)

def draw():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','SimHei','Microsoft YaHei','DejaVu Sans'],
       'font.size':11,'axes.unicode_minus':False,'mathtext.fontset':'dejavusans'})
    def loadcsv(name):
        return np.genfromtxt(name,delimiter=',',names=True,dtype=None,encoding='utf-8')
    c=loadcsv('round3_clusters.csv');p=loadcsv('round3_plaquette.csv');b=loadcsv('round3_band.csv')
    navy='#132F46';red='#AE3E2F';teal='#007969';purple='#6753A2';gray='#506879';line='#DCE4EA'
    fig=plt.figure(figsize=(14.6,10.9),facecolor='white')
    fig.text(.06,.937,'强关联下，正谱涨落交换能否解释全部电子自能？',size=23,weight='bold',color=navy)
    fig.text(.06,.893,'高温超导研究笔记 03     /     A–C 为有限晶格的精确对角化检验，D 为二维能带近似的误差',size=13,color=gray)
    panels=[fig.add_axes([x,y,.367,.236]) for y in [.538,.147] for x in [.103,.582]]
    for ax,x,y,title in zip(panels,[.06,.545,.06,.545],[.831,.831,.438,.438],
         ['A   自能谱方差比，填充数 0.85','B   最低虚频自能比，半填充','C   只用正常态定参，能否预言配对增强？','D   少量虚频输入下的配对本征值误差']):
        fig.text(x,y,title,weight='bold',size=14,color=navy)
        ax.spines[['left','right','top']].set_visible(False)
        ax.spines['bottom'].set_color(line)
        ax.set_axisbelow(True);ax.grid(axis='y',color=line);ax.tick_params(which='both',length=0,pad=6,colors=gray)
        ax.yaxis.label.set_color(navy);ax.xaxis.label.set_color(gray)
    a,d,e,h=panels
    for ax,f,field,limits,yt,txt in [(a,.85,'minVarianceRatio',(.08,23),[.1,.3,1,3,10],'低于 1 即违反必要条件'),
                                  (d,1.,'maxLowRatio',(.055,280),[.1,1,10,100],'高于 1 即违反必要条件')]:
        ax.set_yscale('log');ax.set_ylim(*limits)
        ax.set_yticks(yt);ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
        ax.set_xlim(1.55,12.45);ax.set_xticks([2,4,6,8,12])
        ax.set_xlabel(r'$U/t$')
        ax.axhline(1,ls='--',color=red,lw=1.3)
        if ax is a:ax.axhspan(limits[0],1,color='#FCF0EC',zorder=-2)
        else:ax.axhspan(1,limits[1],color='#FCF0EC',zorder=-2)
        ax.text(.57 if ax is d else .97,.91 if ax is d else .065,txt,ha='right',va='center',transform=ax.transAxes,color=red,fontsize=10)
        for n,col,name,marker in [(2,navy,'四格点方形','o'),(6,teal,'六格点环','s'),(3,purple,'六格点三棱柱','^')]:
            sl=c[(c['fill']==f)&(c['nx']==n)]
            ax.plot(sl['U'],sl[field],label=name,c=col,marker=marker,lw=1.85,ms=6,mfc='white',mew=1.5)
    a.set_ylabel('最小方差比（对数刻度）');d.set_ylabel('最大低频比（对数刻度）')
    for ax in [a,d]:
        ax.legend(loc='upper left' if ax is d else 'upper right',fontsize=9.6,frameon=False,
                  labelcolor=navy,borderpad=.08,handlelength=1.7)
    z=p[(p['T']==.125)&(p['fill']==.85)&(p['U']>=.5)&(p['U']<=8)]
    e.plot(z['U'],z['enhancement'],marker='o',color=navy,lw=2.3,label='精确配对响应')
    e.plot(z['U'],z['pair_lo']/z['bubble'],marker='s',color=teal,lw=2,label='用最低虚频自能定参')
    e.set_xticks([.5,1,2,4,5,6,8]);e.set_ylim(.96,2.06)
    e.set_xlabel(r'$U/t$');e.set_ylabel('静态 d 波响应 / 传播子泡')
    e.text(.98,.065,'四格点，填充数 0.85',color=gray,ha='right',transform=e.transAxes,fontsize=10)
    e.legend(loc='upper left',frameon=False,fontsize=10,labelcolor=navy)
    h.set_yscale('log');h.set_ylim(.001,170)
    h.set_yticks([.001,.01,.1,1,10,100])
    h.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
    h.set_ylabel('绝对相对误差（%，对数刻度）')
    h.set_xticks([0,1,2.4,3.4],['两极点','三极点','两极点','三极点'])
    h.set_xlim(-.48,4.24)
    rng=np.random.default_rng(1776)
    for group,base in [('old',0.),('new',2.4)]:
        s=b[b['grid']==group]
        for x,k,color in [(base,'error2',gray),(base+1,'error3',teal)]:
            val=s[k];med=np.median(val)
            h.scatter(x+rng.uniform(-.135,.135,len(val)),val,alpha=.44,c=color,s=18)
            h.plot([x-.18,x+.18],[med,med],color=color,lw=3)
            h.text(x+.19,med*1.2,f'{med:.2f}%',fontsize=10,weight='bold',color=color,va='center')
    h.axvline(1.75,color=line,lw=1)
    h.text(.205,-.206,'原 36 组',transform=h.transAxes,ha='center',color=gray)
    h.text(.744,-.206,'新增 36 组',transform=h.transAxes,ha='center',color=gray)
    fig.text(.06,.046,'A–C 取温度 kBT/t = 0.125。A、B 的红色区域排除正文指定的模型，落在其余区域仅表示通过了这项必要条件。',color=gray,fontsize=10)
    fig.text(.06,.022,'D 中横线为中位数，比较基准是同一网格的完整动态 RPA 计算。小系统配对增强不能直接换算成材料的转变温度。',color=gray,fontsize=10)
    fig.savefig('round3_results.png',dpi=170,bbox_inches='tight',pad_inches=.23)
    plt.close(fig)

def main():
    if '--plot' in sys.argv:
        draw();return
    test4()
    ed_run()
    clusters()
    occupancy_table()
    if '--full' in sys.argv:
        band_run()
        meshchecks()
        noise_test()

if __name__=='__main__':
    main()
