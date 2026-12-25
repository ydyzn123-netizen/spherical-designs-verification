from pathlib import Path
import ctypes as ct
import numpy as np
from flint import arb,ctx
ctx.prec=142
def check(ok,*data):
    if not ok:raise ArithmeticError(data)
def bits(x):
    h=float(x.mid()); r=x-arb(h);t=float(r.mid())
    check(abs(r-t)<arb('1e-30'))
    return h,t
def points(angles):
    out=[]
    for r in angles:
        s,c=(arb(int(r))/(1<<52)).sin_cos()
        out.append(bits(s)+bits(c))
    return np.array(out)
def bind():
    global native
    dll=ct.CDLL(str(Path('waves.dll' if __import__('os').name=='nt' else 'waves.so').resolve()))
    native=dll.waves
    native.argtypes=[ct.c_int]*3+[ct.c_void_p]*2
    native.restype=ct.c_int
def values(L,m,xy):
    out=np.empty((len(xy),3,L-max(1,m)),dtype=np.float64)
    check(xy.dtype==np.float64 and xy.shape==(len(xy),4) and xy.flags.c_contiguous)
    check(native(L,m,len(xy),xy.ctypes.data,out.ctypes.data)==1)
    check(np.isfinite(out).all())
    return out
def test(L,m,angles):
    xy=points(angles)
    raw=values(L,m,xy)
    ctx.prec=2*L+150
    K=arb(1)
    for j in range(1,m+1):K*=(arb(2*j+1)/(2*j)).sqrt()
    worst=arb(0)
    for j,q in enumerate(angles):
        s,c=(arb(int(q))/(1<<52)).sin_cos()
        v=K*s**m
        u=arb(0)
        for i in range(m,L):
            f=arb(0)
            if i>m:
                f=(arb((i*i-m*m)*(2*i+1))/(2*i-1)).sqrt()
                h=(arb(4*i*i-1)/(i*i-m*m)).sqrt()
                b=(arb((i-1)**2-m*m)/(4*(i-1)**2-1)).sqrt()
                u,v=v,h*(c*v-b*u)
            if i==0:continue
            d=arb(i*(i+1)).rsqrt()
            line=[v*d,(i*c*v-f*u)*d/s,m*v*d/s]
            for z,y in zip(line,raw[j,:,i-max(m,1)]):
                err=(abs(z-float(y))/(abs(z)+arb('1e-12'))).upper()
                check(err<arb('3e-16'),m,i,j,err)
                worst=max(worst,err)
    ctx.prec=142
    print(L,m,'maximum',float(worst))
if __name__=='__main__':
    bind()
    for l,m in [(302,0),(303,1),(365,15),(500,45),(510,101),(680,313),(1280,537),(1715,1406)]:
        test(l,m,np.rint((1<<52)*np.array([4.5/l,.51,1.41,2.8,np.pi-10/l])).astype(np.int64))
