from flint import arb as a,ctx
from profiles import check
ctx.prec=104
aa=2*a.pi()/a('5.935')+a(0,'.001')
def verify(high,n=2000):
    Z,S=(a('.0035'),a('.0146')) if high else (a('.0102'),a('.055'))
    delta=Z+S
    beta=[a('.154'),a('.079')]
    eta=[a('.201'),a('.094')]
    R=2*eta[0]*(2*(delta.exp()-1-delta)+(delta.exp()-1)**2)
    if high:
        denom=[1-v/a('.635')-4*a('.386')**2*v/p for v,p in zip(beta,eta)]
        check(min(denom)>0)
        R+=max((v/w).upper() for v,w in zip(beta,denom))*a('.075')**2*2*a('1.00002')**5/(5*aa)
    bound=R+a('.0021')
    loss=[]
    for i,(v,p) in enumerate(zip(beta,eta)):
        L=[v,-p,a(0),a(0)]
        ws=[['1.52','.516','.648','1.91'],['.966','.512','.918','1.835']][i]
        for (u,j,k),w in zip([(v*Z,0,2),(v*S,0,3),(p*Z,1,3),(p*S,1,2)],ws):
            L[j]-=u*a(w)
            L[k]-=u/a(w)
        loss.append(L)
    def val(u,v,i):
        c,d,x,y=loss[i]
        return (c+u*v*x)*(u/2).cos()*(v/2).cos()+(d+u*v*y)*(u/2).sin()*(v/2).sin()
    def ent(u,v,t):
        return u*v*val(u,v,0)+t*t*val(u,v,1)
    for t in [a('.29'),a('1.18')]:
        worst=a(100)
        # Testing the single diagonal for all frequencies also covers singletons
        for j in range(n):
            k=a(2*j+1,1)/(2*n)
            check(ent(k,k,t)>bound*(k*k+t*t),k)
        for j in range(n):
            k=aa-1+(1-aa/2)*a(2*j+1,1)/(2*n)
            y=k-aa
            A=ent(k,k,t)-bound*(k*k+t*t)
            B=ent(y,y,t)-bound*(y*y+t*t)
            det=A*B-ent(k,y,t)**2
            check(A>0 and det>0,j,t,det)
            worst=min(worst,det.lower())
        print('PASS: high',high,'ratio',float(t),'remainder',float(R),'det',float(worst),flush=True)
if __name__=='__main__':
    for j in range(-7,8,2):
        aa=2*a.pi()/a('5.935')+a(j,1)/8000
        verify(False,4000)

