from design import *
Lrows=58
class Refine:
    def __init__(self,data):
        rep,base,F,G,w,t,kn,b0,e0=data
        self.data=data
        self.rows=[(i,j) for i in range(2) for j in range(Lrows)]
        self.u=u=[F[i][j].mid() for i,j in self.rows]
        self.T=T=arb_mat([[arb(int(k==i*J+j))-(v if k==J else arb(0)) for k in range(2*J)] for v,(i,j) in zip(u,self.rows)])
        self.S=S=T*rep.B
        self.err=[sum(abs(S[j,k]) for k in range(J*2)) for j in range(2*Lrows)]
        self.body=coords([base[i][j]-v*base[1][0] for (i,j),v in zip(self.rows,u)])
        self.Q={}
        self.trunc={}
        for k,v in [(0,Inverse(*linear(0)))]+list(kn.items()):
            self.Q[k]=T*self.merge(v,0)+S*self.merge(v,1)
            self.trunc[k]=[[sum(abs(row[l-J]) for l in range(j+1)) for j in range(Lrows)] for row in v.row]
        self.R=params()[1]
        # Joint bound on the sums from one group displacement
        self.dz={}
        for n in range(1,16):
            for k in range(J+1):
                t0=[arb('.08'),arb('.25'),arb('.68'),arb('.86')][min(k,3)] if k<4 else arb('.9')
                rc=arb('.085')
                coef=[arb('.13'),arb('.06'),arb('.04'),arb('.025')][min(k,3)]
                val=coef*t0**(n-1)/factorial(n-1)
                if n>=2:val+=(t0+rc)**(n-2)/(2*factorial(n-2))
                self.dz[n,k]=(val*rc**2).upper()
        self.pert=[]
        for d,(i,j) in enumerate(self.rows):
            m=vmax(sum(abs(self.Q[n][d,k])*self.dz[n,k] for n in range(1,16)) for k in range(J))
            self.pert.append(m)
        print('delta',*[float(t) for t in self.pert[10:14]])
        self.kinv=Inverse(*linear(0))
    def merge(self,v,pt):
        return arb_mat([ [v.act[pt+2*(d//J)][d%J,k] for k in range(J+1)] for d in range(2*J)])
    def step(self,x,y,diag=False):
        rep,base,F,G,w,t,kn,b0,e0=self.data
        b=[row.copy() for row in b0]
        e=[row.copy() for row in e0]
        val=self.body
        tail=[arb(0) for _ in self.rows]
        rem=arb('1e-6')
        for n,z in [(0,self.R)]+list(nonlin(w,t,x,y).items()):
            g=kn[n] if n else self.kinv
            if n:
                zz=[t+blur(self.dz[n,k]) for k,t in enumerate(z)]
                g.apply(zz,b,e)
            else:zz=z
            rem+=g.err*vmax(abs(v) for v in zz)
            if n:val=val+self.Q[n]*coords(z)
            else:
                for col,amp in decomposition(z):
                    val=val+(self.Q[0]*coords(col))*amp
            q=self.trunc[n]
            for d,(i,j) in enumerate(self.rows):
                tail[d]+=(q[i][j]+abs(self.u[d])*q[1][0])*abs(zz[-1])
        for v in (b,e):
            for j in range(2):
                for k in range(J+1):v[j][k]+=blur(arb('1e-6'))
        out=rep.act(b,e)
        for j in range(2):
            for d in range(J+1):out[j][d]+=base[j][d]
        target=(x[0]*x[0]/w[0]-w[0]/4)/2
        correction=target-out[1][0]
        if diag:print('anchor',correction)
        for j in range(2):
            for d in range(J+1):
                out[j][d]+=F[j][d]*correction+G[j][d]*correction
        end=vmax(abs(t) for row in e for t in row)
        mid=vmax(abs(row[J]) for row in e)
        error=(rep.mass*rep.slack+rep.tc*rep.inv)*end
        for d,(i,j) in enumerate(self.rows):
            v=self.u[d]
            er=self.pert[d]+(1+abs(v))*error+(1+abs(v)+self.err[d])*rem+tail[d]+(rep.outside[i][j]+abs(v)*rep.outside[1][0])*mid
            out[i][j]=box(val[d,0],er)+v*target+(F[i][j]-v)*correction+G[i][j]*correction
            if diag and j==1 and i==1:print('precise',val[d,0],er,v*target,(F[i][j]-v)*correction)
        out[1][0]=arb(0)
        return out

