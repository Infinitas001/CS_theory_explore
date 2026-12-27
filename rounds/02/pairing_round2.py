"""高温超导研究 02。运行 python3 pairing_round2.py 或使用 --plot 生成图。
除图外仅依赖 Python 3.10+、NumPy、SciPy。图模型用 meV、K，方格电子带以 t 为单位。
"""
import os,sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
from math import pi,sqrt
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from scipy.linalg import eig, eigh
from scipy.optimize import brentq
KB=0.08617333262
EDGE=np.array([93.,77.,70.])/240   # a,a',b=c，均除以每区总耦合
LOW=EDGE[2]
CASES={"shared":LOW*EDGE,"slow_b":LOW*np.eye(3)[2],
       "slow_ap":LOW*np.eye(3)[1],"slow_a":LOW*np.eye(3)[0]}
MODE=['s+-','d1','d2']

def graph(a,ap,b,c):
    return np.array([[0,c,a,ap],[c,0,ap,a],[a,ap,0,b],[ap,a,b,0.]])
W0=graph(*EDGE,EDGE[-1])
def graphs(v,g=2.,asym=0.):
    a,ap,b=v
    slow=graph(a,ap,b-asym,b+asym)
    fast=W0-slow
    assert min(fast.min(),slow.min())>=-1.e-13
    return g*slow,g*fast

def HBY(u,m):
    n=np.arange(m)
    h=np.ones(2*m)
    h[1:]=u/(np.arange(1,2*m)**2+u)
    H=h[np.abs(n[:,None]-n)]+h[n[:,None]+n+1]
    return H,2*np.cumsum(h[:m])-1,2*n+1.
def hz(Om,T,m):
    return HBY((Om/(2*pi*KB*T))**2,m)
def top(A,vec=False):
    i=A.shape[0]-1
    val,y=eigh(A,subset_by_index=(i,i),driver='evr',check_finite=False)
    return (val[0],y[:,0]) if vec else val[0]

# 标量约化解。允许每条边拥有自己的两能标比例。
@lru_cache(4)
def blocks(T,g=2.,m=96,slow=14.,fast=80.,ell=LOW):
    H0,B0,Y=hz(slow,T,m)
    H1,B1,_=hz(fast,T,m)
    w=Y+g*(ell*B0+(1-ell)*B1)
    z=1/np.sqrt(w)
    return g*H0*z[:,None]*z,g*H1*z[:,None]*z

def branch(T,j,x,g=2.,m=96,slow=14.,fast=80.,ell=LOW):
    L,R=blocks(T,g,m,slow,fast,ell)
    return top((ell-2*x)*L+(1-ell-2*(EDGE[j]-x))*R)
def levels(T,v,g=2.,m=96,slow=14.,fast=80.):
    return np.array([branch(T,j,v[j],g,m,slow,fast,float(sum(v))) for j in [2,1,0]])
def full(T,Mats,Oms,m,vec=False):
    # 未使用四面片对称性，所有区和正频率一起显式求解。 
    k=len(Mats[0])
    A=np.zeros((m*k,m*k))
    Z=np.tile(2.*np.arange(m)+1,(k,1))
    for mat,om in zip(Mats,Oms,strict=True):
        H,B,Y=hz(om,T,m)
        A-=np.kron(mat,H)
        Z+=mat.sum(1)[:,None]*B
    z=Z.ravel()**(-.5)
    val,h=top(A*z[:,None]*z,True)
    if vec: return val,(h*z).reshape(k,m),Z
    return val
def crossing(v,m,slow=14.,fast=80.,g=2.):
    def f(T):return np.max(levels(T,v,g,m,slow,fast))-1
    return brentq(f,5.,175.,xtol=1.e-8)

def fixed_cases():
    print('Temperature, layout, eigenvalues at 38.6 K, root in K, leading channel')
    for m in [32,64,128,256]:
        for name,v in CASES.items():
            val=levels(38.6,v,m=m)
            tc=crossing(v,m)
            if m<=64:
                assert abs(full(38.6,graphs(v),[14,80],m)-max(val))<2e-12
            print(m,name,np.round(val,7),round(tc,6),MODE[np.argmax(levels(tc,v,m=m))])
    # 用对数温度扫描检查根的次序；不凭此断言任意外推都单调
    for name,v in CASES.items():
        grid=np.geomspace(5.,200.,70)
        y=np.array([max(levels(t,v,m=48)) for t in grid])
        print(name,"bracket count",sum((y[1:]-1)*(y[:-1]-1)<0))
    # 两个能标相同或总图不变的退化极限
    ref=levels(38.6,CASES['slow_a'],slow=80)
    for v in CASES.values():
        np.testing.assert_allclose(levels(38.6,v,slow=80),ref,atol=5e-14)

def swap_rule():
    # 共同谱附近交换低能权重，三个通道的一阶变化之和为零。
    for m in (64,128,256):
        L,R=blocks(38.6,m=m)
        t,y=top(LOW*L+(1-LOW)*R,True)
        c=2*y@(R-L)@y
        v=CASES["shared"]
        base=levels(38.6,v,m=m)
        assert abs(sum(base)-t)<1e-11 and c>0
        for w in CASES.values():
            assert sum(levels(38.6,w,m=m))>=t-1e-11
        for h in (1.e-5,.001,.01):
            delta=levels(38.6,v+h*np.array([0.,-1.,1.]),m=m)-base
            print("swap M, slope, step, change, sum",m,c,h,delta,sum(delta))
            assert sum(delta)>-1e-11 and abs(delta[2])<1e-11
            if h<1.e-4:
                assert np.max(abs(delta/h-[c,-c,0]))<2e-5

def inverse(T=38.6,m=128,g=2.,slow=14.,fast=80.):
    # 每个通道的最大本征值是一个凸函数。由端点判定是否能达到阈值。
    roots=[]
    for j in [2,1,0]:
        F=lambda x:branch(T,j,x,g,m,slow,fast)-1
        lower=max(0.,LOW+EDGE[j]-1.)
        upper=min(LOW,EDGE[j])
        assert F(lower)<0
        roots.append(brentq(F,lower,upper) if F(upper)>0 else np.nan)
    return np.array(roots)

def test_inverse():
    print("threshold, slow fraction within edge, share of all slow scattering")
    for m in [64,128,256]:
        x=inverse(m=m)
        print(m,x,x/EDGE[::-1],x/LOW)
    for g in [1.5,2.,2.5,3.,6.]:
        print('g',g,'cut',inverse(m=96,g=g)/LOW)
    for om in [50,65,80,100,150]:
        print('high',om,'cut',inverse(m=96,fast=om)/LOW)
    z=inverse(m=96)
    for j in [2,1]:
        amount=z[2-j]
        tail=LOW-amount
        # 选择一种未用到另一通道阈值的分配
        v=tail*EDGE/(1-EDGE[j])
        v[j]=amount
        print("same threshold",v, levels(38.6,v,m=96),crossing(v,96))
    print("sum of two required slow fractions",sum(z[:2])/LOW)

def mixed(T,v,asym=.06,m=96,om=(14.,80.),g=2.):
    L,R=graphs(v,g,asym)
    val,F,Z=full(T,[L,R],om,m,True)
    # 以原始的 F 为坐标，在同一表示的两份拷贝内看频率旋转
    x=np.array([F[0]-F[1],F[2]-F[3]])/np.sqrt(2)
    norm=np.linalg.norm(x,axis=0)
    if np.linalg.norm(x)<.5*np.linalg.norm(F):
        return np.array([val,0,0,0,0,0,0])
    sv=np.linalg.svd(x,compute_uv=False)
    relative=sv[1]/np.linalg.norm(sv)
    # 给出 n=0 和 n=2 的轨道向量夹角，均对整体符号不敏感
    theta=np.degrees(np.arccos(min(1.,abs(x[:,0]@x[:,2])/(norm[0]*norm[2]))))
    return np.array([val,relative,theta,norm[2]/norm[0],x[1,0]/x[0,0],x[1,2]/x[0,2],np.linalg.norm(L@R-R@L)])

# 整个半无限频率轴的界限。Q 是任意精度有理数。
def minors(A):
    a,b,c=A[0]
    _,d,e=A[1]
    _,_,f=A[2]
    return a,a*d-b*b,a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b

@lru_cache(None)
def schur_data(u):
    # n=0,1,2；与 n=3..42 的耦合显式计算，余项以迹控制
    inv=[Q(0)]+[1/(j*j+u) for j in range(1,46)]
    F=[[inv[abs(i-j)]+inv[i+j+1]+(2*sum(inv[1:i+1]) if i==j else 0)
        for j in range(43)] for i in range(3)]
    K=[row[:3] for row in F]
    P=[[sum(F[i][k]*F[j][k] for k in range(3,43)) for j in range(3)] for i in range(3)]
    return K,P

def certify_A():
    # 区间 [0,2] 的连续覆盖。检查 3x3 下界的顺序主子式。
    lows=[Q(100)]*3
    pts=[Q(0)]
    for end,step in [(Q(1),Q(1,40)),(Q(9,5),Q(1,100)),
                     (Q(19,10),Q(1,200)),(Q(2),Q(1,500))]:
        while pts[-1]<end: pts.append(pts[-1]+step)
        assert pts[-1]==end
    tail=Q(4,40**3)
    for left,right in zip(pts,pts[1:]):
        A,P=schur_data(left)
        B,R=schur_data(right)
        t=4/(4+right)
        M=[[B[i][j]-P[i][j]/t for j in range(3)] for i in range(3)]
        for i in range(3):
            M[i][i]-=sum(A[i])-sum(B[i])+(sum(P[i])-sum(R[i])+tail)/t
        mm=minors(M)
        assert min(mm)>0
        lows=list(map(min,lows,mm))
    print("exact Schur intervals",len(pts)-1,"min leading minors",list(map(float,lows)))

def b_float(u,beta=0.,m=96):
    H,B,Y=HBY(u,m)
    return top(H-np.diag(B+beta*Y))
def b_certificate(u,beta=Q(0),M=48,length=256):
    """上界用常尾正序列作 Schur 检验，下界用截断 Rayleigh 商。
    浮点向量只用来寻找正试探序列，所有不等式都由有理数重新检验。
    """
    assert isinstance(u,Q) and isinstance(beta,Q) and u>0 and beta>=0
    H,B,Y=HBY(float(u),M+1)
    x=pi*sqrt(float(u))
    H[:,-1]=x/np.tanh(x)-H[:,:-1].sum(axis=1)
    d,F=eig(H-np.diag(B+float(beta)*Y))
    z=abs(F[:,d.real.argmax()].real)
    z=[int(round(a*1.e12)) for a in z/z[0]]
    assert min(z)>=z[-1]>0
    h=[u/(u+k*k) for k in range(max(length+1,2*M+2))]
    # 对 l>length 的尾和用 u/length 上界
    S=1+2*sum(h[1:length+1])+2*u/length
    upper=[]
    low=Q(0)
    for n in range(M+1):
        row=[h[abs(n-j)]+h[n+j+1] for j in range(M)]
        shift=1+2*sum(h[1:n+1])+beta*(2*n+1)
        head=sum(row[j]*z[j] for j in range(M))-shift*z[n]
        upper.append((head+(S-sum(row))*z[M])/z[n])
        if n<M: low+=z[n]*head
    return low/sum(a*a for a in z[:M]),max(upper)

def check_certificates():
    certify_A()
    eta=Q(4212,10000)
    # 第一轮 p=0.86,q=0.54 对应的 eta* 严格小于此有理数
    p,q=Q(86,100),Q(54,100)
    root=Q(1692453,1000000)
    assert root**2 < (1+p)*(1+q)
    assert max((1+p+q)/((root+p)*(root+q)),p/(root+q))<eta
    target=2*(1-eta)/(1+eta)
    print("target",float(target))
    for g,l,r in [(0,711,712),(6,1378,1379)]:
        beta=2/((1+eta)*g) if g else Q(0)
        left,right=Q(l,1000),Q(r,1000)
        L=b_certificate(left,beta)
        R=b_certificate(right,beta)
        print("g reciprocal limit if zero",g,"u",float(left),float(right),"beta",float(beta))
        print("b interval",list(map(float,L)),list(map(float,R)))
        assert L[1]<target<R[0]
        print("Omega strict threshold",2*pi*KB*38.6*sqrt(float(left)),"upper K for 14",14/(2*pi*KB*sqrt(float(left))))
    bl,bu=b_certificate(Q(45,100))
    print("b(0.45)",float(bl),float(bu),"eta necessary",float((2-bu)/(2+bu)))
    # 最简单的 A>=2 推论不能延伸到很高能标
    H,B,_=HBY(3.,100)
    print("minimum of H+B at u=3",np.linalg.eigvalsh(H+np.diag(B))[0])

# 二维电子带的对照。沿用第一轮的色散、显式 Lindhard 求和、补零卷积。
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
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
def spectrum(n,nf,T,fill):
    mu,X,Y,chi0,_=bare(n,T,fill,-.25)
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

def compare_band(n,nf,T,U,fill=.85,protect=0,compress=False,short=False):
    xi,chi,w=spectrum(n,nf,T,fill)
    assert U*chi.max()<1.
    s,c=chi/(1-U*chi),chi/(1+U*chi)
    L=2*nf*n*n
    idx=(-np.arange(n))%n
    q=np.minimum(np.arange(n),idx)*2./n
    mask=q[None,:]**2+q[:,None]**2>protect**2
    if protect>=1: raise ValueError("q cutoff in units of pi")
    sep=s.copy()
    sep[:,mask]=s[0,mask][None,:]*s[:,mask].mean(axis=1)[:,None]/s[0,mask].mean()
    assert np.allclose(sep[0],s[0]) and np.allclose(sep.sum((1,2)),s.sum((1,2)))
    assert np.max(abs(sep[1:,0,0]))==0
    g=T/(n*n)
    def normal(S):
        N=U**2*(1.5*S+.5*c-chi)
        return 1-g*convolver(N)(-w/(w*w+xi**2))/w
    Z0=normal(s); Z1=normal(sep)
    assert min(Z0.min(),Z1.min())>0
    v0=np.random.default_rng(151).normal(size=L)
    def solve(S,z):
        pair=convolver(U+U**2*(1.5*S-.5*c))
        r=1/np.sqrt((z*w)**2+xi**2)
        def mv(x):
            xx=x.reshape(r.shape)
            xx=(xx+xx[::-1])/2
            xx=(xx+xx[:,idx,:][:,:,idx])/2
            return (-g*r*pair(r*xx)).ravel()
        op=LinearOperator((L,L),matvec=mv,dtype=float)
        vals,X=eigsh(op,k=1,which='LA',tol=1.e-8,v0=v0,ncv=12)
        v=X[:,0]
        assert np.linalg.norm(mv(v)-v*vals[0])<2.e-7
        vv=v.reshape(r.shape)
        exch=(vv*vv.swapaxes(1,2)).sum()
        refl=(vv*vv[:,idx,:]).sum()
        return [vals[0],exch,refl]
    if compress:
        assert protect==0
        outputs=[]
        methods=['full','single','r8','static8'] if short else ['full','single','r2','r4','r8','r16','static8','pole']
        for method in methods:
            v=s.copy()
            r=s[1]/s[0]
            if method=='pole':
                l=np.arange(1,len(s))[:,None,None]
                v[1:]=s[0]*r/(r+(1-r)*l*l)
                assert np.allclose(v[1],s[1]) and np.max(v[1:]-s[1:])<1.e-8
            elif method!='full':
                if method=='single': index=np.zeros_like(s[0],dtype=int)
                elif method=='static8': index=np.minimum(7,(8*s[0]/s[0].max()).astype(int))
                else:
                    count=int(method[1:])
                    index=np.minimum(count-1,(count*r).astype(int))
                for b in np.unique(index[mask]):
                    subset=mask & (index==b)
                    v[:,subset]=s[0,subset]*s[:,subset].sum(axis=1)[:,None]/s[0,subset].sum()
                assert np.allclose(v[0],s[0]) and np.allclose(v.mean((1,2)),s.mean((1,2)))
            result=solve(v,normal(v))
            outputs.append(result)
        outputs=np.array(outputs)
        return outputs[:,0],outputs[:,1:]
    out=np.array([solve(s,Z0),solve(sep,Z0),solve(sep,Z1)])
    ix=np.unravel_index(np.argmax(s[0]),s[0].shape)
    freq=s[1][ix]/s[0][ix],sep[1][ix]/sep[0][ix]
    return np.r_[out[:,0],freq,np.max(np.abs(Z0-Z1)),out[:,1],out[:,2]]

def band_suite():
    test_conv()
    print("n nf T U filling q0 | native sepPair sepBoth chi1/chi0 chi1sep/chi0 MaxDZ swap[3] refl[3]")
    for a in [(48,16,.04,1.7,.85,0),(64,16,.04,1.7,.85,0),
              (64,32,.04,1.7,.85,0),(64,32,.04,1.7,.85,.25),(64,32,.04,1.7,.85,.5),
              (64,32,.04,1.4,.85,0),(64,32,.04,1.85,.85,0),
              (96,32,.04,1.7,.85,0),(64,48,.02,1.7,.85,0),(96,48,.02,1.7,.85,0)]:
        print(*a,np.round(compare_band(*a),7),flush=True)

def compression_test():
    print('n nf T U filling | full common L2 L4 L8 L16 static8 pole | possible changes of symmetry')
    for pars in [(48,24,.04,1.7,.85),(64,32,.04,1.7,.85),(64,32,.04,1.4,.85),
                 (64,32,.04,1.85,.85),(64,32,.02,1.7,.85),(64,32,.04,1.7,.75),
                 (64,32,.04,1.45,.95),(64,32,.04,1.4,1.05),(96,32,.04,1.7,.85)]:
        out,sym=compare_band(*pars,compress=True)
        diff=np.where(np.max(np.abs(sym-[-1,1]),axis=1)>1e-6)[0]
        print("test",*pars,np.round(out,7),diff,flush=True)

# 扩展检验。定义网格后固定分箱数，不以新结果调整它。
def transfer():
    rows=[]
    for f in (.60,.70,.80,.90,1.,1.10):
        for T in (.03,.06):
            n,m=40,20
            cmax=bare(n,T,f,-.25)[3].max()
            for pole in (.55,.8,.94):
                U=pole/cmax
                y,s=compare_band(n,m,T,U,f,compress=True,short=True)
                diff=np.any(abs(s[1:]-s[0])>.1,axis=1)
                rows.append([f,T,pole,U,*y,*diff])
                print('hold',f,T,pole,*np.round(y,7),diff.astype(int),flush=True)
    data=np.array(rows)
    err=100*abs(data[:,5:8]/data[:,4,None]-1)
    print('hold summary: median, mean, max, symmetry changes')
    print(np.median(err,axis=0),np.mean(err,axis=0),err.max(axis=0),data[:,8:].sum(axis=0))
    print("lower error than common or static8",(err[:,1]<err[:,0]).sum(),(err[:,1]<err[:,2]).sum())
    print('worst: ',data[np.argmax(err[:,1])])
    return np.column_stack((data[:,:8],err,data[:,8:]))

def mismatch():
    eta=.4212
    loss=1-eta-(1+eta)*.579375/2
    print('margins',loss,loss/2.18,(loss+1/6)/2.18)
    for m in (64,128,256):
        H,B,Y=hz(14.,38.6,m)
        f=(1+eta)/2
        normal=f*B+(1-f)
        pair=f*H-(1-f)*np.eye(m)
        z=normal**(-.5)
        for g in [6.,1.e6]:
            r=top((pair-np.diag(Y/g))*z[:,None]*z)
            print("normal vertex threshold",g,m,r)
    b=2/((1+eta)*6)
    u=brentq(lambda u:b_float(u,b,192)-2*(1-eta)/(1+eta),1.,1.6)
    for m in [16,32,64]:
        # 4 个区，A–B 之间的四条边均分反号强度，A、B 内各有一条冻结边
        frozen=graph(0.,0.,1-f,1-f)
        active=graph(f/2,f/2,0.,0.)
        val=full(38.6,[6*frozen,6*active],[0.,2*pi*KB*38.6*sqrt(u)],m)
        print("saturation",m,u,val)

def test_rotation():
    v=np.array([.190,LOW-.220,.030])
    for m in [32,64,96,128]:
        g=6.
        L,R=graphs(v,g,asym=.03)
        T=brentq(lambda t:full(t,[L,R],[14.,80.],m)-1,9.,70.)
        val,F,Z=full(T,[L,R],[14.,80.],m,True)
        assert np.linalg.norm(F[0]+F[1])+np.linalg.norm(F[2]+F[3])<1.e-8
        print("mixed",m,T,mixed(T,v,.03,m,g=g))
    # 对称与不对称图各一，对称时无频率旋转
    print("symmetric check",mixed(38.6,CASES['slow_ap'],0.,64,g=2.))

def bound_random():
    rng=np.random.default_rng(1213)
    margin=[]
    for _ in range(240):
        k=int(rng.integers(3,9));m=12
        mats=[rng.uniform(.01,1.,(k,k)) for i in range(4)]
        mats=[r+r.T-np.diag(np.diag(r+r.T)) for r in mats]
        u=rng.uniform(0.,2.,4)
        S=sum(mats)
        d=S.sum(1)
        eta=-np.linalg.eigvalsh(S/np.sqrt(d[:,None]*d[None,:]))[0]
        beta=2/((1+eta)*d.max())
        bb=b_float(u.max(),beta,m)
        A=np.zeros((k*m,k*m))
        Z=np.tile(2.*np.arange(m)+1,(k,1))
        for U,W in zip(u,mats):
            H,B,_=HBY(U,m)
            A-=np.kron(W,H)
            Z+=W.sum(1)[:,None]*B
        z=np.repeat(d**(-.5),m)
        test=top((A-np.diag(Z.ravel()))*z[:,None]*z)
        limit=max(-2,(1+eta)*bb/2-(1-eta))
        margin.append(limit-test)
    print('random margin',len(margin),min(margin))
    assert min(margin)>-1.e-10
def mesh_transfer():
    for f in (.60,.90):
        for n,m in [(40,20),(64,32),(96,32)]:
            T=.03
            U=(.55 if f==.60 else .94)/bare(40,T,f,-.25)[3].max()
            Y,_=compare_band(n,m,T,U,f,compress=True,short=True)
            print("mesh",f,U,n,m,Y,100*np.abs(Y[1:]/Y[0]-1),flush=True)

def write_results():
    data=transfer()
    header='filling,kBT_over_t,Uchi0_max,U_over_t,Lambda_reference,Lambda_shared,Lambda_r8,Lambda_static8,err_shared_pct,err_r8_pct,err_static8_pct,sym_change_shared,sym_change_r8,sym_change_static8'
    np.savetxt('round2_transfer.csv',data,delimiter=',',header=header,comments='',fmt='%.12g')
    return data

# 频谱有高能尾时，给出所需的最小高能静态权重。这部分与四区反例的固定 W 不同。
# 在 eta <= .4212 的整类图中给出必要条件，另构造满足该条件的极端例子。
def joint_trial(ul,uh,rho,g,eta,M):
    # 末列合并 n>=M 的试探序列。浮点运算只用于寻找候选向量。
    f=(1+eta)/2
    A=np.zeros((M+1,M+1))
    for u,w in [(ul,f-rho),(uh,rho)]:
        H,B,Y=HBY(float(u),M+1)
        x=pi*sqrt(float(u))
        H[:,-1]=x/np.tanh(x)-H[:,:-1].sum(1)
        A+=float(w)*(H-np.diag(B))
    A-=np.diag(Y/g+float(1-eta))
    val,z=eig(A)
    v=z[:,val.real.argmax()].real
    z=[int(round(a*1.e14)) for a in v/v[0]]
    assert z[-1]>0 and all(a>=b for a,b in zip(z,z[1:]))
    assert all(a-2*b+c>=0 for a,b,c in zip(z,z[1:],z[2:]))
    return z

def row_bounds(u,z,L=512):
    # C_n = [(H-B) z]_n / z_n。返回半无限问题的逐行有理上界及截断二次型。
    M=len(z)-1
    h=[u/(u+k*k) for k in range(max(L+1,2*M+2))]
    S=1+2*sum(h[1:L+1])+2*u/L
    upper=[]
    low=Q(0)
    for n in range(M+1):
        row=[h[abs(n-j)]+h[n+j+1] for j in range(M)]
        head=sum(row[j]*z[j] for j in range(M))-(1+2*sum(h[1:n+1]))*z[n]
        upper.append((head+(S-sum(row))*z[M])/z[n])
        if n<M: low+=z[n]*head
    return upper,low

def joint_certificate(g,om,rlo,rhi,M=96,eta=Q(4212,10000)):
    # rlo、rhi 为百分比的千分位，g=0 表示行和不设上限
    f=(1+eta)/2
    r=Q(rlo,100000)
    s=Q(rhi,100000)
    assert 0<r<s<f
    # pi 的外包值，k_B 取程序开头的十进制数
    def interval(E):
        c=Q(E)/(2*Q('0.08617333262')*Q('38.6'))
        fac=10**7
        return (Q((c**2*fac)//Q('3.14159265358980')**2,fac),
                Q((c**2*fac)//Q('3.14159265358979')**2+1,fac))
    a,b=interval(14)
    c,d=interval(om)
    assert b<=2
    z=joint_trial(b,d,r,g or np.inf,eta,M)
    X,_=row_bounds(b,z)
    Y,_=row_bounds(d,z)
    assert min(X)>0
    # 若所有区的高能占比 <=r，任意 F 的 Q 按频率逐项严格为负
    terms=[max((f-r)*x+r*y,f*x+r)-(1-eta)-(Q(2*n+1,g) if g else 0)
           for n,(x,y) in enumerate(zip(X,Y))]
    margin=-max(terms)
    # 反向构造。用同一个 z 的前 M 项作有限试探向量，冻结同号边。
    _,L=row_bounds(a,z)
    _,H=row_bounds(c,z)
    norm=sum(t*t for t in z[:-1])
    excess=((f-s)*L+s*H-sum((1-eta+Q(2*n+1,g or 10**7))*t*t
                              for n,t in enumerate(z[:-1])))/norm
    print("tail certificate",eta,g,om,float(r),float(s),float(margin),float(excess),flush=True)
    assert margin>0 and excess>0
def joint_suite():
    for args in [(2,80,38905,38907),(6,80,17003,17005),(0,80,4881,4885),
                 (2,50,56965,56969),(6,50,25561,25564),(0,50,8000,8004),
                 (2,150,26857,26862),(6,150,11376,11380),(0,150,2843,2853)]:
        joint_certificate(*args)

    # 固定原始四区图的更窄一类。反向构造的所有异号边按 a:a' 分摊。
    for args in [(2,80,39123,39126),(6,80,17200,17204),(0,80,5036,5043)]:
        joint_certificate(*args,eta=Q(5,12))

def main():
    if '--plot' in sys.argv:
        draw(write_results())
        return
    fixed_cases()
    swap_rule()
    test_inverse()
    check_certificates()
    test_rotation()
    mismatch()
    bound_random()
    joint_suite()
    if '--full' in sys.argv:
        band_suite()
        compression_test()
        write_results()
        mesh_transfer()

def draw(data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','SimHei','Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,'mathtext.fontset':'dejavusans','font.size':11})
    navy='#152F45';green='#037C6B'; red='#B3422B'; shade='#526B7A';line='#DDE6EB';purple='#6856A3'
    fig=plt.figure(figsize=(13.8,9.6),facecolor='white')
    fig.text(.055,.938,'高低能涨落连接哪些电子区域，会改变配对结果',color=navy,fontsize=23,weight='bold')
    fig.text(.055,.892,'研究笔记 02   /   A、B 固定零频散射和正常自能，C、D 检验二维电子模型中的频谱近似',color=shade,fontsize=12)
    ax1=fig.add_axes([.088,.548,.37,.245])
    ax2=fig.add_axes([.567,.52,.386,.282])
    ax3=fig.add_axes([.088,.155,.37,.234])
    ax4=fig.add_axes([.577,.155,.37,.234])
    for pos,title in [((.055,.827),'A   同一静态模型的配对温度'),((.55,.827),'B   38.6 K 时，低能谱重如何分配？'),
                      ((.055,.427),'C   共同频谱使配对倾向偏高'),((.55,.427),'D   36 组参数的相对误差')]:
        fig.text(*pos,title,fontsize=14,color=navy,weight='bold')
    for ax in (ax1,ax3,ax4):
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color(line)
        ax.tick_params(length=0,colors=shade,pad=6,labelsize=10)
        ax.grid(axis='y',color=line,lw=.85)
        ax.set_axisbelow(True)
        ax.yaxis.label.set_color(shade)
    vals=[crossing(v,128) for v in CASES.values()]
    colors=[green,green,red,purple]
    ax1.bar(range(4),vals,color=colors,width=.58)
    for i,(t,label) in enumerate(zip(vals,[r'$s_{\pm}$',r'$s_{\pm}$',r'$d_1$',r'$d_2$'])):
        ax1.text(i,t+2,f'{t:.1f}   '+label,ha='center',color=colors[i],fontsize=11)
    ax1.axhline(38.6,linestyle='--',color=shade,linewidth=1.15)
    ax1.set(ylim=(0,82),xticks=range(4),xticklabels=['按比例分配','集中在 b','集中在 a′','集中在 a'],ylabel='配对温度（K）')
    # 三个顶点分别代表全部低能谱重落在一个边族
    ax2.axis('off')
    vertices=np.array([[.5,.925],[.07,.11],[.93,.11]])
    ax2.add_patch(Polygon(vertices,fc='#EEF2F5',ec='#9FB3BE',lw=1.1))
    cuts=inverse(m=128)/LOW
    for j,col in [(0,green),(1,red)]:
        q=vertices[j]; other=np.delete(vertices,j,axis=0)
        seg=q*cuts[j]+other*(1-cuts[j])
        ax2.add_patch(Polygon(np.vstack((q,seg)),facecolor=col,edgecolor='none'))
        ax2.plot(*seg.T,color=navy,lw=1)
    ax2.text(.5,.95,'b',ha='center',va='bottom',color=navy,weight='bold')
    ax2.text(.062,.043,'a′',ha='center',color=navy,weight='bold')
    ax2.text(.934,.043,'a',ha='center',color=navy,weight='bold')
    ax2.text(.5,.735,r'$s_{\pm}$',ha='center',color='white',fontsize=14)
    ax2.text(.164,.133,r'$d_1$',ha='center',color='white',fontsize=11)
    ax2.annotate('b 占比 ≥ 67.0%',xy=(.62,.658),xytext=(.70,.735),arrowprops={'arrowstyle':'-','color':green},color=green,fontsize=10)
    ax2.annotate('a′ 占比 ≥ 82.7%',xy=(.134,.225),xytext=(.012,.43),arrowprops={'arrowstyle':'-','color':red},color=red,fontsize=10)
    ax2.text(.5,.46,'未达到配对阈值',color=shade,ha='center',fontsize=11)
    dot=EDGE[::-1]@vertices
    ax2.scatter(*dot,s=32,c=navy)
    ax2.text(dot[0],dot[1]-.085,'按比例分配',color=navy,ha='center',fontsize=10)
    ax2.set(xlim=(0,1),ylim=(0,1.04))
    base,_,_=compare_band(96,32,.04,1.7)[:3]
    y1,_=compare_band(96,32,.04,1.7,compress=True,short=True)
    assert abs(y1[0]-base)<1e-7
    order=[0,1,3,2]
    ax3.bar(range(4),y1[order],width=.59,color=[navy,red,shade,green])
    for j,v in enumerate(y1[order]):
        ax3.text(j,v+.012,f'{v:.4f}',ha='center',color=navy)
    ax3.axhline(base,ls='--',lw=1,color=navy,alpha=.7)
    ax3.set(ylim=(0,.49),xticks=range(4),xticklabels=['完整动量谱','共同频谱','按静态值分组','按低频比分组'],ylabel='最大配对本征值')
    ax3.text(.99,.945,r'$U/t=1.70$',ha='right',va='top',color=shade,transform=ax3.transAxes)
    rng=np.random.default_rng(38)
    for j,(k,color) in enumerate(zip([8,10,9],[red,shade,green])):
        Y=data[:,k]
        ax4.scatter(j+rng.uniform(-.17,.17,len(Y)),Y,c=color,alpha=.55,s=19,edgecolor='none')
        med=np.median(Y)
        ax4.plot([j-.22,j+.22],[med,med],color=color,lw=3.2)
        ax4.text(j+.235,med+1,f'{med:.2f}%',ha='left',color=color,fontsize=10,weight='bold')
    ax4.set(xlim=(-.35,2.85),ylim=(-2,83),xticks=[0,1,2],xticklabels=['共同频谱','按静态值分 8 组','按低频比分 8 组'],ylabel='绝对相对误差（%）')
    ax4.text(.98,.90,'横线表示中位数',color=shade,ha='right',transform=ax4.transAxes,fontsize=10)
    fig.text(.055,.058,'A、B 取总耦合 g = 2，能标为 14 和 80 meV。三角形各顶点代表低能谱重全部分配到一类散射路径。',color=shade,fontsize=10)
    fig.text(.055,.031,'C、D 的参考值来自保留完整动量和频率依赖的近似计算。所有温度、阈值和误差都属于模型，未用于拟合材料。',color=shade,fontsize=10)
    fig.savefig('round2_results.png',dpi=170,bbox_inches='tight',pad_inches=.24)
    plt.close(fig)

if __name__=='__main__':
    main()
