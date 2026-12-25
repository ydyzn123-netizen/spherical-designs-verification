from entries import *
from math import factorial
from geom import pair, limits
from config import cases,length
def evals(x,n,exact=False):
    # column coordinate k contains derivative k with respect to Bx
    j=table((x,10**6),n+10)
    xx=x*100100
    den=10**11
    val=[]
    for k in range(9):
        y=[((i*j[i-1] if i else 0)-(i+1)*j[i+1])//(2*i+1) for i in range(len(j)-1)]
        val.append([j[:n+1],[((k+1)*j[i]+xx*y[i]//den) for i in range(n+1)]])
        j=y
    if exact:return val
    return np.array([[[v/Q for v in row] for row in q] for q in val])
from geom import offsets0,base,join
from math import comb
from functools import lru_cache
a=arb
deg=14
@lru_cache(None)
def center0(d):
    z,s,_,_=offsets0(d)
    h=a('1 +/- .001')
    if d==40:
        z+=s*a('0.001 +/- .001')
        s*=a('1.000002 +/- .000002')
    x=base(d)+z*h
    l=nearest(x.mid(),10**6)
    z=abs(x-l/a(10**6)).upper()
    s*=h
    check(z+s<a('.9') and (s>a('.01') if d else s==0))
    return l,z,s
def make():
    t=time.time()
    Path('data').mkdir(exist_ok=True)
    for d in range(304):
        x,u,s=center0(d)
        n=min(N,int(x/10**6*1.2)+416)
        if n<N:
            check(2*(B*arb(x)/10**6*arb('.7').sinh()-arb('.7')*(n-deg-1)).exp()/(1-(-arb('.7')).exp())<1/arb(Q))
        v=at(x,n)
        np.save('data/c%d'%d,v)
        if d%20==0:print(d,round(time.time()-t,2),'s',flush=True)
def at(x,n,exact=False):
    j=table((x,10**6),n+deg+2)
    xx=x*100100
    den=10**11
    val=[]
    for k in range(deg+1):
        y=[((i*j[i-1] if i else 0)-(i+1)*j[i+1])//(2*i+1) for i in range(len(j)-1)]
        val.append([j[:n+1],[((k+1)*j[i]+xx*y[i]//den) for i in range(n+1)]])
        j=y
    if exact:return val
    return np.array([[[v/Q for v in row] for row in q] for q in val]).transpose(1,0,2)
if __name__=='__main__':make()

