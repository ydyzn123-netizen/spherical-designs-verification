"""Interval fixed-point check for the latitude moments."""
from endpoint import *
from pathlib import Path
check(offset in range(-960,961,80))
masses=list(map(int,Path('fixed.txt').read_text().splitlines()[(offset+960)//80].split()))
check(len(masses)==cap and masses[0]==13 and all(u>0 and u%2==0 for u in masses[1:]))
def params():
    w=[];R=[];rem=arb(0)
    Z=arb(0,arb(1)/Lmin)
    for d in range(J+1):
        y=h*(d+arb('.75'))
        b=(2*H*y).lower()*(H.upper()/Lmin).sinc()*(y.upper()/Lmin).sinc()
        if d<cap:
            b=2*H*y*(1-esq*(y*y+H*H)/6+blur((y/Lmin)**4/40))
            rem+=masses[d]-b
            w.append(arb(masses[d]));R.append(rem)
        else:
            w.append((b-(arb("5.5") if d==cap else 2)).lower())
            R.append(blur(arb(1)))
    print('last fixed rounding',R[cap-1])
    check(abs(R[cap-1])<arb("4.5"))
    check(w[cap]>200 and w[-1]>2000)
    return w,R
def decomposition(R):
    # Cumulative rounding = value at a0, plus shifts due to h^2 and e^2
    h0=2*pi/a0
    components=[[arb(0)]*(J+1) for _ in range(4)]
    for d in range(cap):
        u=arb(d)+arb('.75')
        k=u/2
        t=h*u/Lmin
        l=u**2+arb(1)/16
        for row,v in zip(components,[masses[d]-k*h0**2,-k,k*l,blur(k*h**2*t**4/40)]):
            row[d]=row[d-1]+v
    components[0][cap:]=R[cap:]
    return list(zip(components,[arb(1),h*h-h0*h0, h**4*esq/6,arb(1)]))
def polynomials():
    res={1:[],2:[]}
    for n in range(3,16):
        c={}
        for j in range(n//2+1):
            for k in range(j+1):
                for b in range(j-k+1):
                    ix=(n-2*j+2*b,k)
                    v=Q(comb(n,2*j)*comb(j,k)*comb(j-k,b)*2**k*(-1)**b,4**(j-k-b))
                    c[ix]=c.get(ix,Q(0))+v
        res[n]=[(i,j,ball(a/factorial(n))) for (i,j),a in c.items() if i+j>1 and a]
    return res
def powers(z):
    p=[arb(1)]
    for j in range(15):p.append(p[-1]*z)
    return p
def nonlin(w,terms,x,y):
    z=[x[i]/w[i] for i in range(J+1)]
    v=[y[i]/w[i] for i in range(J+1)]
    v[0]=(z[0]*z[0]-r*r)/2
    U=[powers(t) for t in z]
    V=[powers(t) for t in v]
    a={}
    for n,coeff in terms.items():
        src=[]
        for k in range(J+1):
            if k<cap:
                src.append(w[k]*sum(c*U[k][i]*V[k][j] for i,j,c in coeff))
            else:
                b=w[k]*sum(abs(c)*abs(U[k][i])*abs(V[k][j]) for i,j,c in coeff)
                src.append(blur(b))
        # Size of odd case correction at one specified level
        src[split]+=blur(arb(n+2)*arb('.62')**n/factorial(n))
        a[n]=src
    return a
def coords(z):
    return arb_mat([[x] for x in z])
class Inverse:
    def __init__(self,K,t):
        self.act=[]
        self.row=[]
        self.err=t
        for v in K:
            self.act.append(arb_mat([[(v[d-l] if -J<=d-l<J else arb(0)) for l in range(J)]+[arb(0)] for d in range(J)]))
            self.act.append(arb_mat([[(v[-d-1-l] if d+l<J else arb(0)) for l in range(J)]+[arb(0)] for d in range(J)]))
            self.row.append(v)
    def apply(self,f,b,e):
        top=growth(f)
        err=blur(self.err*top[0])
        p=coords(f)
        for j,v in enumerate(self.row):
            c=self.act[2*j]*p
            u=self.act[2*j+1]*p
            # At sites d<J, sources with index >=J are in the common middle enclosure.
            tail=arb(0)
            for k in range(J):
                tail+=abs(v[k-J])
                b[j][k]+=c[k,0]+err+blur(tail*top[J])
                e[j][k]+=u[k,0]+err
            b[j][-1]+=err+blur(sum(abs(v[l])*top[max(0,J-abs(l))] for l in range(-J,J)))
            e[j][-1]+=err

def prepare():
    rep=Replacement()
    base,F,G=init0(rep)
    w,R=params()
    t=polynomials()
    kr=Inverse(*linear(0))
    kn={i:Inverse(*linear(i)) for i in t}
    b=[[arb(0)]*(J+1) for _ in range(2)]
    e=[[arb(0)]*(J+1) for _ in range(2)]
    for col,amp in decomposition(R):
        u=[[arb(0)]*(J+1) for _ in range(2)]
        v=[[arb(0)]*(J+1) for _ in range(2)]
        kr.apply(col,u,v)
        for i in range(2):
            for j in range(J+1):
                b[i][j]+=amp*u[i][j]
                e[i][j]+=amp*v[i][j]
    return rep,base,F,G,w,t,kn,b,e


