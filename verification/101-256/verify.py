"""Rigorous checker for the accompanying spherical design data."""
import ctypes as ct
from pathlib import Path
import sys
import time
from flint import arb, ctx
import numpy as np

ROOT=Path(__file__).resolve().parent
SCALE=1<<21

def require(ok):
    if not ok:
        raise ArithmeticError("failed certificate")
def read_nodes(t):
    text=(ROOT/'nodes'/f'{t}.txt').read_text().splitlines()
    degree,g,h,poles=map(int,text[0].split())
    require(t==degree and 1<=t<=400 and 2<=g<=8 and h in (1,2))
    require(poles in (0,1,2) and not (h==2 and poles==1))
    pts=[]
    cells=set()
    pi=arb.pi()
    for line in text[1:]:
        a,b,wall,eq=map(int,line.split())
        require(wall in (0,1,2) and 0<=eq<h)
        theta=pi/2 if eq else arb(a)/(1<<48)
        phi=(arb(b)/(1<<48),arb(0),pi/g)[wall]
        require(theta*1024>1 and (pi-theta)*1024>1)
        if h==2 and not eq: require((pi/2-theta)*1024>1)
        if not wall: require(phi*1024>1 and (pi/g-phi)*1024>1)
        i=int((theta*1024).floor().unique_fmpz())
        j=int((phi*1024).floor().unique_fmpz())
        for u in range(i-1,i+2):
            for v in range(j-1,j+2):
                require((u,v) not in cells)
        cells.add((i,j))
        w=g*(1 if wall else 2)*(1 if eq else h)
        pts.append((theta,phi,wall,eq,w))
    require(sum(p[-1] for p in pts)+poles==(t+1)**2)
    return g,h,poles,pts

def constants(t,g,h):
    d=0
    table=[]
    diag=arb(1)
    for m in range(0,t+1,g):
        if m:
            for k in range(m-g+1,m+1):
                diag*=(arb(2*k+1)/(2*k)).sqrt()
        terms=[]
        for l in range(m,t+1):
            if l==m: a=b=None
            else:
                a=(arb(4*l*l-1)/(l*l-m*m)).sqrt()
                b=a*(arb((l-1)**2-m*m)/(4*(l-1)**2-1)).sqrt()
            if l==0 or (l-m)%h:
                terms.append((l,a,b,None,None))
                continue
            s=(arb(l*(l+1)).rsqrt())/t
            r=(arb((l*l-m*m)*(2*l+1))/(2*l-1)).sqrt()
            terms.append((l,a,b,s,r))
            d+=1
        table.append((m,diag,terms))
    return d,table

def assemble(t,g,h,poles,pts):
    n=len(pts)
    d,table=constants(t,g,h)
    require(d<=5000 and 2*n<=11000 and d+2*n<=16384)
    A=np.zeros((2*n,d),dtype=np.int32)
    sums=[arb(0) for _ in range(d)]
    if poles:
        i=0
        for l,a,b,s,r in table[0][2]:
            if s is None: continue
            sums[i]=s*arb(2*l+1).sqrt()*(1+((-1)**l if poles==2 else 0))
            i+=1
    def integer(y):
        k=round(float(y))
        require(abs(k)<=8*SCALE and abs(y-k)<1)
        return k
    for j,(theta,phi,wall,eq,w) in enumerate(pts):
        z,x=theta.sin_cos()
        inv=SCALE/z
        power=arb(1)
        step=z**g
        i=0
        for m,diag,terms in table:
            sn,cs=(m*phi).sin_cos()
            wc=w*cs
            dt=wc*inv
            df=(-m*w)*sn*inv
            prev=arb(0)
            q=diag*power
            for l,a,b,s,r in terms:
                if a is not None: prev,q=q,a*x*q-b*prev
                if s is None: continue
                val=q*s
                sums[i]+=wc*val
                if not eq: A[j,i]=integer(dt*s*(l*x*q-r*prev))
                if not wall and m: A[j+n,i]=integer(df*val)
                i+=1
            power*=step
        require(i==d)
    sq=sum(y*y for y in sums)
    require(sq*(1<<64)<1)
    return A.T.copy(),float(sq.abs_upper().sqrt())

def gram(A):
    d,p=A.shape
    # An untrusted floating point computation proposes a witness.
    X=A.astype(np.float64)
    H=X@X.T
    H.flat[::d+1]-=1<<37
    B=np.ascontiguousarray(np.rint(np.linalg.cholesky(H)),dtype=np.int32)
    # Only exact integer arithmetic is used for the test.
    path=ROOT/('gram.dll' if sys.platform=='win32' else 'gram.so')
    if not path.exists():
        # Portable version of gram.c. Cast before multiplication.
        require(B.shape==(d,d) and d+p<=16384)
        U=A.astype(np.int64)
        V=B.astype(np.int64)
        require(np.max(np.abs(U))<=1<<24 and np.max(np.abs(V))<=1<<24)
        for lo in range(0,d,64):
            hi=min(lo+64,d)
            D=U[lo:hi]@U.T - V[lo:hi]@V.T
            ii=np.arange(hi-lo)
            D[ii,lo+ii]-=1<<37
            require(np.max(np.abs(D))<1<<36)
            require(np.max(np.sum(np.abs(D),axis=1))<1<<36)
        return
    lib=ct.CDLL(str(path))
    check=lib.check_gram
    m=np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags='C_CONTIGUOUS')
    check.argtypes=[ct.c_int,ct.c_int,m,m]
    check.restype=ct.c_int
    require(B.shape==(d,d) and check(d,p,A,B)==1)

def verify(t):
    start=time.monotonic()
    ctx.prec=2*t+96
    g,h,poles,pts=read_nodes(t)
    A,residual=assemble(t,g,h,poles,pts)
    mid=time.monotonic()
    gram(A)
    print(f'{t} {g} {h} {poles} {len(pts)} {A.shape[0]} {residual:.4g} PASS  {mid-start:.2f} {time.monotonic()-mid:.2f}',flush=True)
    return True

if __name__=='__main__':
    if len(sys.argv)==1: ts=range(101,257)
    elif len(sys.argv)==2: ts=[int(sys.argv[1])]
    else: ts=range(int(sys.argv[1]),int(sys.argv[2])+1)
    if len(sys.argv)>3 and int(sys.argv[3])>1:
        from multiprocessing import Pool
        with Pool(int(sys.argv[3])) as pool:
            require(all(pool.map(verify,ts,chunksize=1)))
    else:
        for t in ts: verify(t)
