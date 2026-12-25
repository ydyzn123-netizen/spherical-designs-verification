"""Two integer endpoint moment tables, indexed by azimuth parity."""
from flint import arb,ctx
from pathlib import Path
from math import isqrt
import numpy as np
import time
ctx.prec=180
N=2160
Q=1<<204
S=1<<54
B=arb('1.00100')

def check(ok):
    if not ok: raise ArithmeticError('inequality failed')
def nearest(v,scale):
    z=v*scale
    r=int((z.mid()+arb('.5')).floor().unique_fmpz())
    check(abs(z-r)<1)
    return r
def table(z,n,scale=Q):
    # z is an exact integer or an integer times 10^-6
    save=ctx.prec
    ctx.prec=int(n*1.86)+360
    if isinstance(z,tuple):
        x=Breal()*z[0]/z[1]
    else:x=Breal()*z
    j,k=x.sin_cos()
    j=j/x;k=(j-k)/x
    m=min(n+1, int(float(x)*1.2)+405)
    if m<n+1:check(2*(x*arb('.7').sinh()-arb('.7')*m).exp()/(1-(-arb('.7')).exp())<1/arb(scale))
    for i in range(4):
        y=[j,k]
        for a in range(1,m-1):
            y.append((2*a+1)*y[-1]/x-y[-2])
        if max(t.rad() for t in y)*scale<arb('.2'):break
        ctx.prec=ctx.prec*2
        x=Breal()*z[0]/z[1] if isinstance(z,tuple) else Breal()*z
        j,k=x.sin_cos()
        j=j/x;k=(j-k)/x
    result=[nearest(t,scale) for t in y]+[0]*(n+1-len(y))
    ctx.prec=save
    return result
def Breal():return arb(100100)/100000
def moment(T,par):
    # Return integral matrices at T, scale Q.
    n=N
    t=T*100100
    h=100000
    J=table(T,n+1)
    D=[(k*J[k]*h-t*J[k+1])//h for k in range(n+1)]
    mu=[k*(k+1) for k in range(n+1)]
    def C(i,k):
        return t*(D[i]*J[k]-J[i]*D[k])//(h*Q*(mu[i]-mu[k]))
    d1=[0]*(n+1);d3=d1.copy()
    for i in reversed(range(n)):
        d1[i]=d1[i+1]+t*J[i]*J[i+1]//(h*Q)+C(i,i+1)
        d3[i]=d3[i+1]+t**3*J[i]*J[i+1]//(h**3*Q)-(i+1)*d1[i]+t*t*J[i]*J[i]//(2*h*h*Q)
    check((arb('.45').sinh()*(B*T)-arb('.45')*n).exp()*6<arb('1e-32'))
    for i in range(par,n+1,2):
        a1=d1[i];a3=d3[i];a2=i*d1[i]+t*t*J[i]*J[i]//(2*h*h*Q)
        # fictitious a2 seed gives I2(i,i+1) after the first step
        def final(k):
            v=a3-(mu[i]+mu[k])*a1//2+t*t*(J[i]*J[k]+J[i]*D[k]+D[i]*J[k])//(2*h*h*Q)
            return (a1*h*h//100100**2,v*h*h//100100**2)
        line=[final(i)]
        for k in range(i+2,n+1,2):
            a2=(2*k-3)*a1-a2
            a3=(2*k-1)*a2-a3
            a1=(2*k-1)*C(i,k-1)-a1
            line.append(final(k))
        yield line

