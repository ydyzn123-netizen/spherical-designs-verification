from geom import *
from math import factorial
def epi(u):
    v=u.acosh()
    return (v-v.tanh()).lower()
def near(q,t,K=256):
    check(q<=100 and t<q and t<70)
    S=a(0)
    for k in range(K):
        x=a(k)/K
        y=a(k+1)/K
        z=max(a(0),((x*x-a(q*q)/1000**2)*t*t).lower())
        f=(-z/4).hypgeom_0f1(q+1)
        check(f>0)
        S+=f*f*((y**(2*q)-x**(2*q))/(2*q)+y**(2*q-1)/1000)
    return (t/2)**q/factorial(q)*(2*S*a('1.003')/(1-a(1)/(2*q+1)**2)).sqrt()
def run():
    v=epi(a('1.43'));big=epi(a('2.86'))
    print('b',float(v),float(big))
    cost=0
    for d in range(21):
        z,s,u,w=offsets0(d)
        t=(base(d)*a('1.001')+w).upper()
        l,h=limits(d)
        check(l>=5*(d+1) and l>a('1.43')*t)
        if d<6:
            q=2*l
            x=2*a(q).sqrt()*(-big*q).exp()/(1-(-big*l).exp())
        elif d<10:
            check(l==h)
            q=l
            x=a(2).sqrt()*q*near(q,t)+2*a(q).sqrt()*(-2*big*q).exp()/(1-(-big*q).exp())
        else:
            q=l
            x=2*a(q).sqrt()*(-v*q).exp()/(1-(-v*q).exp())
        cost+=4*x
        if d<11:print(d,l,float(4*x))
    q=110
    cost+=8*a(q).sqrt()*(-v*q).exp()/((1-(-v*q).exp())*(1-(a(23)/22).sqrt()*(-v*5).exp()))
    print('residual in gradient norm',float(cost))
    check(cost<a('.00010'))
if __name__=='__main__':run()

