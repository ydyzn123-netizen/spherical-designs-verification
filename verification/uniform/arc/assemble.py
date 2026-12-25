from rows import *
from choices import choices
from functools import lru_cache
a=arb
def scalar(x):
    y=float(x.mid())
    if y==0:check(x==0)
    else:check(abs(a(y)-x)<a('1e-15')*abs(x))
    return y
def floor6(x):return a(round(x*10**6))/10**6
def dot(A):
    result=np.zeros((A.shape[1],)*2)
    for k in range(0,len(A),256):
        data=A[k:k+256]
        result+=data.T@data
    return result
def norm2(A):return np.sum(A*A)
from math import comb
@lru_cache(None)
def shapes(d,j):
    x,z,s=center0(d)
    eps=a('.001') if not j else a(0)
    tot=[]
    for k in range(deg+1):
        b=B**k/factorial(k)
        row=[]
        for i in (0,1):
            nom=s**(k-i) if k%2==i else a(0)
            delta=sum(comb(k,h)*s**(h-i)*z**(k-h) for h in range(i,k,2))
            if eps and (not i or d):
                delta+=eps*(z+s)**k/(s**i)
            row.append(((nom.mid()*b),(delta+nom.rad()).upper()*b))
        tot.append(row)
    out=[]
    for i in (0,1):
        g,h=zip(*(t[i] for t in tot))
        out.append((g,h))
    return out
def coeffs(d,n,lo,hi):
    X,t=pair(d)
    q0,q1=limits(d)
    w,W=[a((2 if d==0 else 4)*q) for q in (q0,q1)]
    if d<n:
        coeff=list(map(floor6,choices(d,lo,hi)))
    else:
        check(22*q0>=100*hi)
        coeff=[a('.4' if n==110 else '.18')*min(a(1),(a(n+length(n)-d)/15)**6)]*4
    out=[]
    for j in range(2):
        b,c=coeff[2*j:2*j+2]
        low,high=w,W
        if not j and n==214 and d>=45:
            r=a('5.935')*(d+a('.75'))
            sinc=(a('1.001')*r/1000).sinc().lower()
            low=2*(a('2.961')*r-2)
            high=2*(a('2.974')*r/sinc+2/sinc**2)
        elif not j:
            u=a('1.001')*(max(X)/a(10**6)+t)/1000
            b,c=[v if v>=0 else (v/u.sinc()**2).lower() for v in (b,c)]
        out.append([b,c,low,high])
    return out
rC=11
rD=13
@lru_cache(None)
def common(d,j,i,R):
    x,z,s=center0(d)
    g,h=shapes(d,j)[i]
    S=sum(h)
    rho=max(a('.001'),min(a('.5'),(R*S/10).upper()))
    # Independent Taylor tail.
    q=((z+s)*B)**(deg+1)/factorial(deg+1)*a('1.001')
    if i and d:q/=s
    if j:q*=deg+2+B*(a(x)/10**6+1)
    return rho,g,[S*b/a('.999') for b in h],q*q/a('.001')
def weights(d,n,lo,hi,scalar=scalar):
    x,z,s=center0(d)
    out=[];err=a(0)
    for j,(b,c,low,high) in enumerate(coeffs(d,n,lo,hi)):
        y=[];pen=[a(0)]*(deg+1)
        for i,u in enumerate((b,c if d else a(0))):
            rho,g,h,rem=common(d,j,i,rD if i else rC)
            if c>0 and not i and d>=4 and hi<=10:rho=min(a('.59'),max(a('.18'),rho*3))
            if hi<=10 and not i and d in (10,21):rho=a('.82')
            W=(low if u>=0 else high)*u
            if i:W*=s.lower()**2 if u>=0 else s.upper()**2
            mu=W-rho*abs(W)
            y.append(scalar(abs(mu).sqrt())*(1 if mu>=0 else -1))
            fac=abs(W)/rho-W
            for k,v in enumerate(h):pen[k]+=fac*v
            err+=fac*rem/(lo**(2*j))
        y.extend(-scalar(t.sqrt()) for t in pen)
        check(all(v<=0 for v in y[2:]))
        out.append(y)
    return out,err
@lru_cache(None)
def nominal(d):
    return np.array([[list(map(scalar,shapes(d,j)[i][0])) for i in [0,1]] for j in [0,1]])
def sample(d0,nn,P,lo,hi):
    m=lo+int((lo-1)%2!=P)
    size=(nn-(m-1))//2+1
    H=np.zeros((2,size,size))
    err=a(0)
    bound=0.
    guard=0.
    for start in range(0,d0+length(d0),32):
        end=min(start+32,d0+length(d0))
        N=min(nn, int(end*5.935*1.3)+430)
        cols=(N-(m-1))//2+1
        if cols<=0:cols=1
        data=np.zeros((2,end-start,deg+3,cols))
        scale=[]
        full=np.zeros_like(data[:,:,:2])
        for row,d in enumerate(range(start,end)):
            w,cost=weights(d,d0,lo,hi)
            err+=cost
            scale.append(w)
            z=np.load('data/c%d.npy'%d)[:,:,m-1:nn+1:2].copy()
            k=z.shape[2]
            check(k<=cols)
            data[:,row,:2,:k]=nominal(d)@z
            full[:,row,:,:k]=abs(nominal(d))@abs(z)
            data[:,row,2:,:k]=z
        s=np.array(scale).transpose((1,0,2))
        s[1]/=lo
        check(np.max(np.abs(s))<1e8)
        for j in range(2):
            w=s[j].reshape(-1)
            y=data[j].reshape((-1,cols))
            bound+=norm2(y*w[:,None])
            guard+=norm2(full[j]*s[j,:,:2,None])+norm2(data[j,:,2:]*s[j,:,2:,None])
            for sg in (1,-1):
                good=(w*sg>0)
                v=y[good]*w[good,None]
                if len(v):H[j,:cols,:cols]+=sg*dot(v)
    check(guard<4*(530000 if hi<=66 else 15000))
    return H,float(err.upper()),bound


def trial(lo,hi,p,case,tol=.00365,over=.005,slack=.00000045,full=True):
    tick=time.time()
    if hi<=66:tol=.009
    if hi<=10:tol=.0035
    if case==1:tol=.0044;over=.00035
    im,d0,T1,T2,n=cases[case]
    check(hi<=im)
    M,err,bd=sample(d0,n,p,lo,hi)
    j=(lo-1-p+1)//2
    for T,w in [(T1,-tol-over),(T2,over)]:
        buf=np.load('data/m%d-%d.npy'%(T,p),mmap_mode='r')[:,j:,j:]
        for i in range(2):
            add=buf[i]*(w/(lo**(2*i)))
            M[i]+=add
            bd+=np.sqrt(norm2(add))
    mx=0;ok=True; worst=0
    for m in [lo,hi]:
        A=M[0]+(lo/m)**2*M[1]
        A.flat[::len(A)+1]+=slack
        try:
            K=np.linalg.cholesky(A)
        except np.linalg.LinAlgError:
            print('fail chol',lo,hi,p,m,err,bd,flush=True)
            ok=False
            continue
        if full:
            KT=np.ascontiguousarray(K.T)
            r=A-dot(KT)
            mx=max(mx,np.sqrt(norm2(r)))
            worst=max(worst,norm2(K))
    print('PASS' if ok else 'BAD',lo,hi,p,'rem %.4g norm %.4g chol %.4g res %.4g time %.2f'%(err,bd,worst,mx,time.time()-tick),flush=True)
    return ok,err,bd,worst,mx
if __name__=='__main__':
    import sys
    for group in sys.argv[1:]:
        lo,hi=map(int,group.split('-'))
        case=next(i for i,(im,*_) in enumerate(cases) if im>=hi)
        trial(lo,hi,(lo-1)%2,case)
