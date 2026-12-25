from kernels0 import *
from flint import arb_mat
J=128
cap=21
split=40
esq=arb(1,1)/(2*Lmin**2)
window=12
off=8
a=a0+arb(0,dif)
H=pi/(2*a)
h=4*H
e2=esq
sin_half=(a*r).sin()
def box(mid,error):
    return mid+arb(0,error.upper())
def df(x):
    return acb.dft(x)
def alias(m):return 4*m/(11*(N//2-1)**11)
def tail(m):return alias(m)+2*m/11/(J-1)**11
from functools import cache
@cache
def linear(n):
    reflect=(n==-1)
    scale=(2*pi/a if n==0 else (arb(1) if reflect else a**(n-1)))/sin_half
    size=3 if reflect else 2
    vals=[[[acb(0)]*N for i in range(D)] for _ in range(size)]
    for j in range(-N//2,N//2):
        x=arb(j)/N
        z=w(x)
        for u,wt in [(x,z),(x+1,1-z)]:
            if wt==0:continue
            if reflect:
                s,c=u.sin_cos_pi()
                f=wt*acb(c,-s)
                for k,((sn,cs),(_,cb)) in enumerate(zip(trig(u-r),trig(r))):
                    vals[0][k][j]+=f*sn
                    vals[1][k][j]+=f*I*(cs-cb)/r
                    vals[2][k][j]+=f*I*r*(cs+cb)
            else:
                for k,(x1,x2) in enumerate(row(n,u)):
                    vals[0][k][j]+=wt*x1
                    vals[1][k][j]+=wt*x2
    ms=8*(5**P+2*sum(B[j]*comb(P,j)*5**(P-j) for j in range(1,P+1)))/(2*pi)**P if reflect else M(n)
    rem=(4 if reflect else 2*arb('1.05')**max(0,n-1))*(arb('0.55')*dif)**D/factorial(D)
    ans=[]
    for mat in vals:
        y=[arb(0)]*N
        err=[rem]*N
        for k,v in enumerate(mat):
            for j,t in enumerate(df(v)):
                if k==0: y[j]=t.real/N
                else:err[j]+=abs(t)/N
        ans.append([box(y[j],err[j])*scale for j in range(N)])
    return ans,tail(ms)

def poly(p,t):
    v=arb(0)
    for x in p[::-1]:v=v*t+x
    return v
def polar_series():
    m=48
    b=[arb(1)]
    for p in range(1,m+1):
        b.append(-sum(b[p-j]*(-1)**j/factorial(2*j+1) for j in range(1,p+1)))
    cs=[(-1)**j*r**(2*j)/factorial(2*j) for j in range(m+2)]
    sec=1/box(poly(cs,e2),arb('1e-35'))
    ep=[arb(1)]
    for b1 in range(2*m):ep.append(ep[-1]*e2)
    z=(-poly(cs[1:],e2)*sec+sum((-1)**(j+1)*H**(2*j)*ep[j-1]/factorial(2*j+1) for j in range(1,m+1)))/2
    x0=box(z,arb('1e-35'))
    R=[];T=[]
    for j in range(m+1):
        R.append(-sec/2*sum(cs[k]*ep[k-j-1] for k in range(j+1,len(cs))))
        c=sec/2*sum(b[p]*H**(2*p)*comb(2*p-1,2*j)*ep[p-1-j] for p in range(j+1,m+1))
        d=x0*sum(b[p]*H**(2*p)*comb(2*p,2*j)*ep[p-j] for p in range(j,m+1))
        T.append(c-d)
    def g(x):
        u=x*a
        t=u*u
        q=poly(R[1:],t)+poly(cs[1:],t)*T[0]+poly(cs,t)*poly(T[1:],t)
        s,c=(-arb('1.5')*x).sin_cos_pi()
        return I*acb(c,s)*u*box(q,arb('1e-13'))
    return 4*H*x0,g
def polar():
    x0,g=polar_series()
    check(2*22*98**3*arb('.57')**98<arb('1e-15'))
    d=[[acb(0)]*N for _ in range(4)]
    for j in range(-N//2,N//2):
        x=arb(j)/N
        z=w(x)
        for u,wt in [(x,z),(x+1,1-z)]:
            if wt==0:continue
            b0,b1=g(u),g(u-1)
            s,c=(u*a*r).sin_cos()
            t,b=((u-1)*a*r).sin_cos()
            d[0][j]+=wt*(b1*s-b0*t)/sin_half
            d[1][j]+=wt*I*r*(c*b1-b*b0)/sin_half
        if abs(x)<delta:
            s,c=(2*x*off).sin_cos_pi()
            z1=acb(c,s)*(1-(x/delta)**2)**window
            s,c=(a*r*x).sin_cos()
            d[2][j]=-I*s*z1/r
            d[3][j]=c*z1
    # Cauchy bound on the unblended analytic defect multiplier
    md=100000*(factorial(P)*2**P+2*sum(B[j]*comb(P,j)*factorial(P-j)*2**(P-j) for j in range(1,P+1)))/(2*pi)**P
    # L1 derivative bounds for the compactly supported pulse, via L2 on [-1,1]
    pol=[(-1)**(i//2)*comb(window,i//2) if i%2==0 else 0 for i in range(2*window+1)]
    f=[]
    for k in range(P+1):
        s=sum(Q(2*x*y,i+j+1) for i,x in enumerate(pol) for j,y in enumerate(pol) if (i+j)%2==0)
        f.append((2*ball(s)).sqrt()*delta**(1-k))
        pol=[i*pol[i] for i in range(1,len(pol))]
    mn=2*sum(comb(P,j)*51**(P-j)*f[j] for j in range(P+1))/(2*pi)**P
    res=[]
    for i,line in enumerate(d):
        err=sum(t.rad() for t in line)/N
        y=df([t.mid() for t in line])
        m=md if i<2 else mn
        res.append(([box(t.real/N,err) for t in y],alias(m),m))
    return x0,res
if __name__=='__main__':
    for n in [-1,0,3,15]:
        v,t=linear(n)
        print(n,'tail',float(t),'rad',*[float(sum(x.rad() for x in line)) for line in v])
    x0,d=polar()
    print('base',x0)
    for s,t,m in d: print('init',float(s[0]),float(s[0].rad()),float(t),float(m/J**12))





