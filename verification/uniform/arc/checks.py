from geom import *
from math import factorial
from tail import run
def checkgeo():
    check(len(boxes)==len(masses)==25 and all(len(x)==21 for x in masses))
    h=2*a.pi()/(2*a.pi()/a('5.935')+a(0,'.001'))
    check(h>a('5.929') and h<a('5.941') and h/4<a('1.486'))
    c=h*h/(2*a('5.935'))*(h/4000).sinc()
    check(c>a('2.961') and c<a('2.974'))
    check(a('5.935')/h<a('1.001') and h/a('5.935')<a('1.001'))
    check(a('5.941')*a('44.75')<310/a('1.152'))
    check(offsets0(40)[1]>a('.4'))
    for d in range(21,325):
        z,s,u,v=offsets0(d)
        if d>=45:
            check(abs(z)<a('.0102') and abs(s-a('.5'))<a('.055'))
        if d>=110:check(abs(z)+abs(s-a('.5'))<a('.026'))
    for d,m in [(110,190),(214,309)]:
        check(22*limits(d)[0]>=100*m)
    check(22*limits(303)[0]>=100*309)
    for d in range(21):
        q,Q=limits(d)
        z,s,u,v=offsets0(d)
        check(q>=5*(d+1) and Q<4*(a('5.929')*(d+a('.75'))+u)*a('.99'))
    for d in range(304):
        x,t=pair(d)
        check(t<a('.32') and max(x)/a(10**6)+t<a(1830 if d>=244 else 1560))
    # Low and high shared pair rules and the unequal count rule.
    b=1+a.pi()**2/3
    check(a('.8')+b/22<1 and 1/a('1.079')+b/120<1)
    check(1/a('1.018')+b*a('.27')/(a('.73')*100)<1)
    for v,w,p in [('.27','.378','1.02'),('.135','.16','1.02'),('.16','.194','1.018'),('.082','.091','1.018'),('.32','.588236','1.25'),('.2','.27','1.079')]:
        check(a(v)/(1-a(v))*a(p)<=a(w))
    for v,w in [('.025','.028'),('.012','.0131'),('.008','.0087'),('.0053','.0058'),('.0033','.0036'),('.0025','.0027')]:
        check(a(v)/(1-a(v))*(1/a(w)+b/4)<1)
    print('PASS: latitude geometry and single-order coefficients')
def tail(T,k):
    u=a(T)*a('.057')
    f=1/u/(u*u/a.pi()**2-1)/(u*u/(4*a.pi()**2)-1)
    return 2*f*f*a(T)**(k+1)/((9-k)*106)
def windows():
    check(2*a.pi()*35/(36*a('.057'))>106)
    check((a(130)/1000).cos()*(1-tail(130,0))>a('.98'))
    check(tail(255,1)<a('.001'))
    for b,T,g in [(1205,550,'0.000002'),(1505,230,'0.0021'),(550,280,'.00015')]:
        result=b*tail(T,0)+tail(T,1)
        print('omission',b,float(result))
        check(result<a(g))
    for t,v in [('.026','.106'),('.0652','.070')]:
        Q=((1-a('.5288').cos()).sqrt()-a(2).sqrt()*((a(t)*a('1.057')).exp()-1))**2
        print('Q',float(Q));check(Q>a(v))
    for m,u,b in [(1,'.3','5.5'),(11,'3','.34'),(67,'20','.051'),(191,'60','.017')]:
        v=a(u)
        check(1/(v*(v/1000).sinc()*(1-4*v/a.pi()*(v**(m-1)/factorial(m-1))**2))<a(b))
    print('PASS: window bounds')
def small():
    for top,m,T1,T2,n,c,tol,over,e,weight,loss in [
        (10,1,1340,1560,1870,'5.5','.0035','.005','4e-9','.20','.000002'),
        (66,11,1340,1560,1870,'.34','.009','.005','2.8e-6','.20','.000002'),
        (190,67,1340,1560,1870,'.051','.00365','.005','5.2e-7','.20','.000002'),
        (309,191,1640,1830,2160,'.017','.0044','.00035','5.2e-7','.24','.0021')]:
        Y=a('1.001')
        def sine(t):return (Y*t/1000).sinc()/Y**2
        check(6*(B*T2*a('.45').sinh()-n*a('.45')).exp()<a('1e-39'))
        neg=a(over)/sine(T2)
        polar=a(tol)*sine(T1)-(neg if top==309 else 0)
        center=a(weight)*a('.106')*a('.98')**2-(2 if top==309 else 1)*neg
        G=4*Y*a(c)
        cost=G*(a(e)*(2*n+1)*B/a.pi()+a('1e-7'))+4*a(c)*a(weight)*a(loss)
        result=min(polar.lower(),center.lower())-cost
        print('orders',m,top,'min',float(result.lower()))
        check(result>a('.0017'))
    check(a('.034')+a('.0001')/a('.0017').sqrt()+a(3).sqrt()*a('.085')**2/(8*a('.0017').sqrt())<a('.085'))
    print('PASS: polar energy and radius')
if __name__=='__main__':
    checkgeo();run();windows();small()

