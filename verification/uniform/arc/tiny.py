from assemble import *
from flint import fmpz_mat
import entries,sys
N=entries.N=1870
S=1<<62
W=1<<104
def exact(t):
    if t==0:return 0
    q=nearest(t.mid(),W)
    check(abs(a(q)/W-t)<a('1e-28'))
    return q
def samples(p,first,last,m,n):
    size=(n-p)//2+1
    out=[fmpz_mat(size,size),fmpz_mat(size,size)]
    norm=count=0;rem=a(0)
    for l in range(first,last,20):
        items=[[[],[]] for i in range(2)]
        for d in range(l,min(l+20,last)):
            z,err=weights(d,110,m,m,exact)
            rem+=err
            x,_,_=center0(d)
            vals=at(x,n,True)
            for j,(positive,negative) in enumerate(items):
                def add(v,k,u=1):
                    if not k:return
                    row=[k*b*S//(Q*W*u) for b in v]
                    (positive if k>0 else negative).append(row)
                b=[v[j][p::2] for v in vals]
                for i in (0,1):
                    c=[exact(g) for g in shapes(d,j)[i][0]]
                    row=[sum(g*r for g,r in zip(c,col)) for col in zip(*b)]
                    add(row,z[j][i],W)
                for v,k in zip(b,z[j][2:]):add(v,k)
        for j,V in enumerate(items):
            for g,T in zip([1,-1],V):
                if not T:continue
                count+=len(T)*size
                Y=fmpz_mat(T)
                H=Y.transpose()*Y
                norm+=sum(int(H[i,i]) for i in range(size))
                out[j]+=g*H
        if last>100:print('rows',l,flush=True)
    return out,rem,norm,count
def moments(p):
    size=(N-p)//2+1
    H=[[[0]*size for _ in range(size)] for _ in range(2)]
    for T,w in [(1340,-17),(1560,10)]:
        for j,row in enumerate(moment(T,p)):
            for k,r in enumerate(row,j):
                for M,x in zip(H,r):M[j][k]=M[k][j]=M[j][k]+w*x*S*S//(2000*Q)
    return [fmpz_mat(q) for q in H]
def go(p):
    v,e,n,c=samples(p,7,244,1,N)
    q=moments(p)
    v=[a+b for a,b in zip(v,q)]
    # Orders 1 through 10 all have identical positive coefficient at d>=7.
    for m in range(1+p,11,2):
        u,g,r,k=samples(p,0,7,m,420)
        B=m*m
        H=(v[0]*B+v[1]).tolist()
        for i,row in enumerate((u[0]*B+u[1]).tolist()):
            for j,x in enumerate(row):H[i][j]+=x
        cut=(m-1-p)//2
        H=[row[cut:] for row in H[cut:]]
        for i,row in enumerate(H):row[i]+=B*S*S//10**9
        D=fmpz_mat(H)
        R=np.array(H,dtype=float)/(B*S*S)
        K=np.linalg.cholesky(R)
        A=fmpz_mat([[round(x*m*S) for x in row] for row in K])
        res=D-A*A.transpose()
        er=max(sum(abs(x) for x in row) for row in res.tolist())
        print('test',m,'norm',(n+r)/S**2,'count',c+k,'rem',float(e+g),'res',float(er)/(B*S**2),flush=True)
        check(er*10**9<B*S*S and e+g<a('1e-9') and c+k<10**7 and n+r<10**8*S*S)
    print('SMALL ORDERS PASSED',p)
if __name__=='__main__':go(int(sys.argv[1]))

