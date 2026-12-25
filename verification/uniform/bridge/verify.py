"""Certify a single latitude box over the entire parameter range."""
from sharp import *
def boxdata(path="box.txt"):
    table=[list(map(int,line.split())) for line in Path(path).read_text().splitlines()]
    check(len(table)==J+1)
    lo=[];hi=[]; val=[]
    for k,(j,p,q,f,g) in enumerate(table):
        check(j==k and p<q and (f<g if j else f==g==0))
        if j>=cap:check(p==-q and f==-g)
        lo.append((p,f));hi.append((q,g))
        val.append([arb(arb(a+b)/2,arb(b-a)/2)/10**6 for a,b in [(p,q),(f,g)]])
    return lo,hi,list(map(list,zip(*val)))
def geometry(w,x,y):
    check(all(t>0 and t<2500 for t in w))
    Z=[];S=[]
    for i in range(J+1):
        z=x[i]/w[i]
        v=y[i]/w[i] if i else (z*z-r*r)/2
        check(abs(z).upper()+(r*r+2*abs(v).upper()+abs(z).upper()**2).sqrt()<arb('.9'))
        if i:
            rad2=r*r+2*v-z*z
            check(rad2>arb('.00025') and rad2<arb('.65'))
            if i==1:print('first paired squared width',float(rad2.lower()),float(rad2.upper()))
            s=rad2.sqrt()
        else:s=arb(0)
        if i==split:
            check(w[i]>680 and abs(z)+s*arb('1.002')<arb('.62'))
        if i==J:
            check(abs(x[i])<10 and abs(y[i])<22 and abs(z)+s*(arb(2101)/2099).sqrt()<arb('.6'))
        if i<4:check(abs(z)+s<arb(['.08','.25','.68','.86'][i]))
        Z.append(z);S.append(s)
    return Z,S
def run(data=None,app=None,path="box.txt"):
    check(a*(1-delta)>1 and a<arb('1.06') and sin_half>arb('.5') and H<arb('1.486'))
    check(2*(2520*arb('.9')**16+arb('.16')**2*16**2*arb('1.06')**16)*(255*4*arb('1.14')**15+2*M(16)/(11*127**11))/factorial(16)<arb('4e-7'))
    if data is None:
        data=prepare()
        app=Refine(data)
    lo,hi,(x,y)=boxdata(path)
    geometry(data[4],x,y)
    u,v=app.step(x,y)
    rat=[]
    for j in range(J+1):
        for i,w in enumerate((u[j],v[j])):
            if i==1 and j==0:continue
            p=lo[j][i];q=hi[j][i]
            r0=abs(2*10**6*w-(p+q))/(q-p)
            check(r0<arb('.99'))
            rat.append(r0)
    print('largest relative distance from box center',float(vmax(rat)))
    print('PASS: latitude self-map.')
if __name__=='__main__':run()



