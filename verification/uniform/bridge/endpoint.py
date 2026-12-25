"""Certified operators on the two ends and the middle. Index J is an enclosure
for the remaining sites. Positive orientation points away from the nearer pole."""
from symbols import *
def vmax(seq):
    return max(t.upper() for t in seq)
def normmat(A):
    return vmax(sum(abs(A[i,j]) for j in range(A.ncols())) for i in range(A.nrows()))
def blur(e):return arb(0,e.upper())
def growth(v):
    return [vmax(abs(y) for y in v[k:]) for k in range(len(v))]
class Replacement:
    def __init__(self):
        (c,d,f),tailC=linear(-1)
        g=[[c,d],[f,c]]
        self.C=g
        self.tc=2*tailC
        N2=J*2
        T=arb_mat([[arb(int(i==j))-(g[i//J][j//J][-k] if (k:=i%J+j%J+1)<=J else arb(0)) for j in range(N2)] for i in range(N2)])
        R=arb_mat([[T[i,j].mid() for j in range(N2)] for i in range(N2)]).inv()
        res=R*T
        for i in range(N2):res[i,i]-=1
        q=normmat(R)
        er=normmat(res)+q*self.tc
        self.inv=(q/(1-er)).upper()
        self.slack=((er*er+q*self.tc)*self.inv).upper()
        R=R-res*R
        A=arb_mat([[g[i//J][j//J][i%J-j%J] for j in range(N2)] for i in range(N2)])
        self.B=A*R
        self.R=R
        self.mass=vmax(sum(abs(v[l]) for v in row for l in range(-J,J)) for row in g)
        print('endpoint inverse, correction uncertainty',float(self.inv),float(self.slack))
        check(q>1 and er<1 and self.inv<3 and self.slack<arb('.0025') and self.mass<7)
        # An exterior label >=J in the near-pole stencil contributes at shift <= d-J.
        self.outside=[[sum(abs(v[k]) for v in row for k in range(-J,i-J+1)).upper() for i in range(J)] for row in g]
    def act(self,body,extra,other=None):
        a=arb_mat([[t] for row in extra for t in row[:J]])
        end=vmax(abs(t) for row in extra for t in row)
        mid=vmax(abs(row[J]) for row in extra)
        if other is None:
            error=(self.mass*self.slack+self.tc*self.inv)*end
        else:
            # A one-sided source may be large at the opposite end.
            # Only the discarded coefficients can couple the two blocks.
            both=max(end,vmax(abs(t) for row in other for t in row))
            error=self.mass*self.slack*end+(1+self.mass*self.inv)*self.tc*self.inv*both
        b=self.B*a
        u=self.R*a
        far=[growth([abs(u[i*J+k,0]) for k in range(J)]+[mid]) for i in range(2)]
        v=[]
        for i in range(2):
            y=[box(body[i][d]+b[i*J+d,0],error+self.outside[i][d]*mid) for d in range(J)]
            efar=sum(abs(self.C[i][l][k])*far[l][max(0,J-1-abs(k))] for l in range(2) for k in range(-J,J))
            y.append(box(body[i][J],error+efar))
            v.append(y)
        return v
def input_profile(data,side):
    # side=0 direct, side=1 reflected at the opposite pole, here bounded by tails.
    y,t,m=data
    err=(t+4*m/(3*J)**12).upper()
    mid=blur(t+4*m/(J**12))
    v=[box(y[k] if not side else arb(0),err) for k in range(J)]+[mid]
    z=[box(y[-k-1] if not side else arb(0),err) for k in range(J)]+[mid]
    return v,z

def init0(rep):
    coef,arr=polar()
    def project(src,side=0):
        b,e=zip(*(input_profile(d,side) for d in src))
        other=[input_profile(d,1-side)[1] for d in src]
        return rep.act(b,e,other)
    x,y=project(arr[:2])
    u,v=project(arr[:2],1)
    for d in range(J):
        x[d]=x[d]+u[d]+coef*(h*(arb(d)+arb('.75'))*arb(0,arb(1)/Lmin)).cos()
        y[d]+=v[d]
    x[-1]=x[-1]+u[-1]+blur(coef)
    y[-1]+=v[-1]
    g=project(arr[2:])
    w=project(arr[2:],1)
    diag=g[1][0]
    cross=w[1][0]
    check(abs(diag)>abs(cross))
    Z=[[arb(0)]*(J+1) for _ in range(2)]
    R=[[arb(0)]*(J+1) for _ in range(2)]
    # Store full factors for a pair of independent anchor residuals.
    for i in range(2):
        for j in range(J+1):
            Z[i][j]=(g[i][j]-w[i][j]*(cross/diag))/(diag-cross*(cross/diag))
            R[i][j]=(w[i][j]-g[i][j]*(cross/diag))/(diag-cross*(cross/diag))
    print('defect at pole',x[0],y[0])
    print('null diagonal, cross',diag,cross)
    print('null envelope',[(round(float(k.mid()),5),round(float(k.rad()),6)) for k in Z[1][:5]])
    return (x,y),Z,R
if __name__=='__main__':
    rep=Replacement()
    base,fun,remote=init0(rep)
    print('exterior and bulk null max',max(float(abs(t).upper()) for t in fun[1]),fun[1][-1])


