"""Finite frame check on a fixed collection of integer rings."""
from native import *
from math import sqrt
import scipy.linalg as la
import sys,time
root=Path(__file__).resolve().parent
def read(path):
    rows=path.read_text().splitlines()
    L=int(rows[0])
    q,u,r,v=np.array([list(map(int,line.split())) for line in rows[1:]],dtype=np.int64).T
    return L,q,u,r,v
class Trial:
    def __init__(self,L,q,u,r,v):
        n=len(q);i=np.arange(n);c=n//2
        self.c=c;self.L=L;self.q=q
        both=r>0
        pair=both&(i!=c)
        check(302<=L<=1000 and n<=.55*L and n>=.51*L)
        check(np.all((q>=13)&(q<=2*L)) and np.all((r>=0)&(r<=2*L)))
        check(q.sum()+r.sum()==L*L and np.all(r[pair]==q[pair]))
        check(q[c]>L and r[c]>L and q[0]==q[-1]==13)
        check(np.all(both[1:-1]) and not both[0] and not both[-1])
        check(np.all(q[pair]>=15))
        a=np.r_[u,v[both]]
        check(len(a)<1.1*L and np.all((a>0)&(a<2**54)))
        for j in range(n):
            if j!=c:check(u[j]<=v[j] or not both[j])
            if j==c:check(L*(int(v[j])-int(u[j]))>int(.5*2**52))
            if j:check(L*(int(u[j])-int(v[j-1] if both[j-1] else u[j-1]))>(1<<52))
        self.xy=points(a)
        self.pop=np.r_[q,r[both]]
        self.labels=np.r_[i,i[both]]
        self.sign=np.r_[i*0,(i*0+2)[both]]+(self.labels>c).astype(np.int64)
        check(np.min(self.xy[:,0])*L>3.01 and np.max(self.pop/self.xy[:,0])<3.99*L)
        check(a[0]>0 and arb(int(a[-1]))/(1<<52)<arb.pi())
        self.pair=pair
        self.both=both
        self.ids=np.arange(n)
        self.n=n
    def weights(self,lo,hi):
        q=self.q
        m=np.arange(lo,hi+1,2)[:,None]
        r=np.minimum(m%q,(-m)%q)
        sep=(~self.pair) | (100*r<=np.where(q==15,19,22)*q)
        step=np.maximum(1,(2*m+q)//(2*q)-1)
        lose=120*step**2
        single=np.where(m==r,.60,-np.where((m==q-r)|(m==q+r),2.5,lose)*1.5)
        win=(m==q-r)|(m==r)
        def terms(b):
            a=b/(1-b)
            return np.array([np.where(sep,single,np.where(win,b,-a*lose)),np.where(sep,single,np.where(win,-a*1.04,-a*lose))])
        result=np.stack([terms(.27),np.where(r==0,0,terms(.135))]).min(axis=2)
        result*=np.where(self.pair,2*q,q)
        result[:,1,~self.pair]=0.
        c=self.c
        result[:,0,c]=q[c]*(q[c]>=hi+self.L)
        result[:,1,c]=self.pop[self.n+c-1]*(self.pop[self.n+c-1]>=hi+self.L)
        return result
    def moment(self,m,waves=None):
        sel=(m%self.pop==0)
        if not sel.any():return np.zeros((self.L-m,2))
        if m:check(sel.sum()<=80 and self.pop[sel].sum()<=(2000 if m<50 else 100000))
        k=m//self.pop[sel]
        phase=(self.sign[sel]*k)%4
        h=np.eye(2)[phase%2]*(1-2*(phase//2))[:,None]
        vals=values(self.L,m,self.xy[sel])[:,0,:] if waves is None else waves[sel,0,:]
        return (vals.T@(self.pop[sel,None]*h))*(np.sqrt(2.) if m else 1.)
    def cycle(self,lo,hi,delta):
        L=self.L
        data=values(L,lo,self.xy)
        J=data[:,1:,:]
        q0=self.weights(lo,hi)
        a=self.pair
        scale=self.L
        def component(V,w):
            n=self.n
            X=V[:n].copy();Y=V[n:].copy()
            X[1:-1]=(V[1:n-1]+V[n:])*.5
            Y=(V[1:n-1]-V[n:])*.5
            X[self.c]=V[self.c]; Y[self.c-1]=V[n+self.c-1]
            Z=np.vstack([X,Y])
            W=np.r_[w[0],w[1,1:-1]]
            A=Z*(np.sqrt(abs(W))/scale)[:,None]
            H=(A.T*np.sign(W))@A
            return H,np.sum(A*A)
        V,v=component(J[:,0,:],q0[0])
        H,h=component(J[:,1,:],q0[1])
        err=0.
        for m in ([lo] if hi==lo else [lo,hi]):
            z=(m/lo)**2 if lo else 1.
            check(z<=1.25 and v+z*h<4*L,lo,hi,v,h)
            A=V+z*H
            A.flat[::len(A)+1]-=(delta+0.000004)*z
            try:
                K=np.linalg.cholesky(A)
            except np.linalg.LinAlgError:
                raise ArithmeticError((L,'chol',lo,hi,m))
            res=la.norm(A-K@K.T)
            check(res<1e-7 and np.sum(K*K)<4*L,res)
        if lo==0:
            l=np.arange(1,L)
            d=-data[:,0,:]*(l*(l+1))/L**2
            g=J[:,0,:]*(self.xy[:,2]/self.xy[:,0]/L**2)[:,None]
            T=np.vstack([g,d-g]).T
            U=la.solve_triangular(K,T,lower=True)
            check(np.max(np.sqrt(np.sum(U*U,axis=0)))<24)
            check(np.max(np.sqrt(np.sum((K@U-T)**2,axis=0)))<1e-7)
            self.K0=float(np.max(np.sqrt(np.sum(U*U,axis=0))))+.001
            self.zero=la.norm(self.moment(0,data))
        elif lo==hi and lo<50:
            T=self.moment(lo,data)
            U=la.solve_triangular(K,T,lower=True)
            check(la.norm(U)<.12 and la.norm(K@U-T)<1e-9)
            self.cost2+=(la.norm(U)+.000001)**2
    def test(self,delta=.006,delta0=.00012,ratio=.094):
        self.cost2=0.
        L=self.L
        for p in (0,1):
            lo=p
            while lo<L:
                hi=lo if lo<50 else min(lo+2*int(lo*ratio/2),L-1-((L-1-lo)%2))
                try:self.cycle(lo,hi,delta if lo else delta0)
                except ArithmeticError as e:
                    if lo==hi or 'chol' not in str(e):
                        raise
                    hi=lo
                    self.cycle(lo,hi,delta)
                lo=hi+2
        tail=sqrt(sum(la.norm(self.moment(m))**2 for m in range(50,L)))
        e=sqrt(self.cost2+(tail+.000001)**2/delta+(self.zero+.000002)**2/delta0)
        r=.105
        bound=sqrt((.434**2/delta)+(self.K0+.434*r/(3*sqrt(delta0)))**2)/2
        return [e,self.zero,tail,self.K0,e+r*r*bound,r]
def verify(t):
    tic=time.time()
    trial=Trial(*read(root/'points'/('%d.txt'%t)))
    check(trial.L==t+1)
    v=trial.test()
    check(v[-2]+.00001<v[-1],t,v)
    print('PASS',t,*('%.7g'%x for x in v[:-1]),'%.2fs'%(time.time()-tic),flush=True)
if __name__=='__main__':
    bind()
    for t in map(int,sys.argv[1:]):verify(t)

