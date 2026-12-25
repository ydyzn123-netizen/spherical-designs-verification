"""Fixed-size verification of the Fourier multiplier bounds. Python-flint 0.9.
All numeric inequalities deciding success use rational or Arb ball arithmetic."""
from math import comb, factorial
from fractions import Fraction as Q
from flint import arb, acb, ctx
ctx.prec=160
P=12
N=1024
D=5
delta=arb(1)/20
Lmin=1000
a0=2*arb.pi()/arb('5.935')
import os
offset=int(os.environ.get('OFFSET',0))
width=40
a0+=arb(offset)/10**6
dif=arb(width)/10**6
amin,amax=a0-dif,a0+dif
pi=arb.pi()
r=arb(1)/2
I=acb(0,1)
s0=(amin/2).sin()

def check(q):
    if not q: raise ArithmeticError("a stated bound failed")

def ball(q):
    return arb(q.numerator)/int(q.denominator)

def bell(p):
    # w'(u) on [0,1]
    return [0]*(p-1)+[(-1)**i*factorial(2*p-1)*comb(p-1,i)//factorial(p-1)**2 for i in range(p)]

def norms():
    c=bell(P)
    a=[arb(1)]
    for j in range(1,P+1):
        s=sum(Q(x*y,i+k+1) for i,x in enumerate(c) for k,y in enumerate(c))
        a.append(ball(s).sqrt()*(2*delta)**(1-j))
        c=[i*c[i] for i in range(1,len(c))]
    return a
B=norms()
def M(n):
    C=24 if n==0 else 4*(arb(114)/100)**(n-1)
    d=arb(15)/2 if n==0 else arb(n)
    return C*(d**P+2*sum(B[j]*comb(P,j)*d**(P-j) for j in range(1,P+1)))/(2*pi)**P

def w(x):
    if x<=-delta:return arb(0)
    if x>=delta:return arb(1)
    u=(1+x/delta)/2
    return sum(arb(v)*u**(j+1)/(j+1) for j,v in enumerate(bell(P)))

def trig(t):
    # Taylor coefficients in the variable e=(a-a0)/dif of sin(a t), cos(a t)
    s,c=(a0*t).sin_cos()
    z=arb(1)
    for j in range(D):
        yield z*s,z*c
        s,c=c,-s
        z*=dif*t/(j+1)

def tau(x):
    s,c=x.sin_cos_pi()
    return acb(c,s)*x.sinc_pi()

def row(n,x):
    y=x-1
    if n==0:
        p,q=tau(x),tau(y)
        # sin(ax/2)cos(ay/2), sin(ay/2)cos(ax/2), cos(ax/2)cos(ay/2)
        for (s,c),(t,b) in zip(trig((x+y)*r),trig(r)):
            yield ((q-p)*s+(q+p)*t)/2,I*r*(q-p)*(c+b)/2
    else:
        p,q=-(I*x)**(n-1),-(I*y)**(n-1)
        for (s,c),(t,b) in zip(trig(x*r),trig(y*r)):
            yield q*s-p*t,I*r*(c*q-b*p)




