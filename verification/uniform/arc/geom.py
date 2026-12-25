from entries import *
from functools import lru_cache
from math import ceil,floor
root=Path('../bridge')
offsets=range(-960,961,80)
def inputs(i):
    x=[list(map(int,v.split())) for v in (root/'boxes'/('%d.txt'%i)).read_text().splitlines()]
    return x
boxes=[inputs(i) for i in offsets]
masses=[list(map(int,v.split())) for v in (root/'fixed.txt').read_text().splitlines()]
a=arb
def segment(p,q):return a(a(p+q)/2,a(q-p)/2)
def join(v):
    l=min(t.lower() for t in v)
    h=max(t.upper() for t in v)
    return segment(l,h)
def cap(s):return min(abs(s).upper(),a(1))
def base(d):return a('5.935')*(d+a('.75'))
@lru_cache(None)
def ranges(d):
    if d<21:
        w=[u[d] for u in masses]
        return min(w),max(w)
    c=base(d)
    low=a('2.961')*c*(a('1.001')*c/1000).sinc()-(5.5 if d==21 else 2)
    high=a('2.974')*c+(5.5 if d==21 else 2)
    l,h=ceil(float(low)-.00001),floor(float(high)+.00001)
    check(low>l-1 and high<h+1)
    return l,h
@lru_cache(None)
def limits(d):
    l,h=ranges(d)
    if not d:return l,h
    if d==40:l-=1;h+=1
    return (l+1)//2,h//2
@lru_cache(None)
def offsets0(d):
    z=[];s=[];lo=[];hi=[]
    for raw,ms in zip(boxes,masses):
        j,l,u,q,r=raw[min(d,128)]
        if d<21:
            mass=a(ms[d])
            v=segment(q,r)/10**6/mass
            y=segment(l,u)/10**6/mass
        else:
            mass=a(ranges(min(d,324))[0])
            check(l==-u and q==-r)
            v=a(0,(a(r)/10**6/mass).upper())
            y=a(0,(a(u)/10**6/mass).upper())
        t=(a('.25')+2*v-y*y).sqrt() if d else a(0)
        f=a('1.001 +/- .001') if d==40 else a(1)
        z.append(y);s.append(t)
        lo.append(y-t/f);hi.append(y+t*f)
    return [join(v) for v in (z,s,lo,hi)]
@lru_cache(None)
def pair(d):
    z,s,v,w=offsets0(d)
    alpha=a('1 +/- .001')
    points=[base(d)+alpha*t for t in [v,w]]
    xx=[nearest(t.mid(),10**6) for t in points]
    err=max(abs(r-a(j)/10**6).upper() for r,j in zip(points,xx))
    check(err<a('.4'))
    return xx,err
if __name__=='__main__':
    for d in list(range(30))+[35,38,39,40,41,45,50,51,52,55,60,70,80,90,100,110,128,200,214,303]:
        z,s,*_=offsets0(d)
        print(d,limits(d),round(float(pair(d)[1]),4),round(float(abs(z).upper()),4),round(float(s.lower()),5),round(float(s.upper()),5))

