from profiles import *
ctx.prec=94
a=arb
beta=[a('.154'),a('.079')]
eta=[a('.201'),a('.094')]
C=[a('.16'),a('.082')]
D=[a('.194'),a('.091')]
def pos(G,x,high):
    # x in bin, may include zero
    r=a('.29');R=a('1.18')
    m=310
    t=abs(x)
    a1,a2,b,q1,q2,s1,s2=G
    U=t*(a1*a1+a2*a2)
    W=t*((r*q1)**2+(R*q2)**2)
    B=b*b
    Z=t**3*(s1*s1+s2*s2)/m**2
    if x.mid()<0:
        return U+W+Z<a('1e-8')
    if high and x.upper()<a('.93'):check(U<a('1.008') and W<a('1.008') and Z<a('.000001'))
    if x.upper()<=a('.45'):bb=B
    else:bb=0
    return B<a('1.05') and Z<a('.0004') and U+bb>a('.985') and W+bb>a('.985')
def samples(G,H,x,high,kind):
    M=310
    r=a('.29');R=a('1.18')
    # row maps F=(V,H) --> (M_1 V -... H,r1*M1 H/x), similarly M_2
    # use C,D in each component
    tot=arb_mat(4,4)
    p0,p1=a(0,1),a(0,1)
    for j in range(2):
        for k in range(2):
            u,v=G[j],H[j]
            if k==0:
                # x_i bounded relative to x
                sc=x*(1+a(0,'.0024'))/M
                A=[u,p0*sc*G[5+j]]
                B=[v,p1*sc*H[5+j]]
            else:
                A=[0,(R if j else r)*G[3+j]]
                B=[0,(R if j else r)*H[3+j]]
            c=[(s+t)/2 for s,t in zip(A,B)];d=[(s-t)/2 for s,t in zip(A,B)]
            K=arb_mat([c+d,d+c])
            Z=arb_mat([[beta[k],0],[0,-eta[k]]])
            tot+=K.transpose()*Z*K*x
    for j in range(2):
        for u,v in enumerate([G,H]):
            row=[0]*4;row[j]=1;row[j+2]=1-2*u
            S=arb_mat([row])
            tot+=(S.transpose()*S)*(a('.02')*v[2]**2)
    if kind:
        R=arb_mat([[int(i==j)*a(kind) for j in range(4)] for i in range(4)])
    else:
        R=arb_mat([[int(i==j)*([a('.997')*u for u in C]+[-a('1.003')*u for u in D])[i] for j in range(4)] for i in range(4)])
    A=R-tot
    return all(A[i,i]>sum(abs(A[i,j]) for j in range(4) if j!=i) for i in range(4)), A

def test(high,n=10):
    P=prepare(high)
    neg=0;bad=0;miss=0
    # n cells per .001
    for k in range(-1160*n,1160*n):
        if high and -300*n<=k<300*n:continue
        j=k//(20*n);u=a(2*k+1,1)/(2000*n)
        def get(x):
            v=x*100-(2*j+1)
            check(abs(v)<a('1.29'))
            return [q(v) for q in P[j]]
        G=get(u)
        if not pos(G,u,high):
            if k<0:
                if neg<2:print('negative',k,G)
                neg+=1
            else:
                if miss<2:print('positive',k,G)
                miss+=1
        if k<0 or k>=1152*n:continue
        m=310
        H=get(u+a(0,(a('.61')*u*u/m).upper()))
        kind=None if k>=324*n else '.59'
        ok,A=samples(H,H,u,high,kind)
        if not ok:
            if bad<2:print('BAD',k,A,flush=True)
            bad+=1
    check(neg+miss+bad==0)
    print('PASS: masks and samples, high =',high,flush=True)
if __name__=='__main__':
    for high in [False]:
        t=time();test(high,4);print('elapsed',time()-t)

