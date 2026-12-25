from flint import arb,arb_poly,ctx,arb_mat
from pathlib import Path
from time import time
def check(ok,*data):
    if not ok:raise ArithmeticError(data)
def tables(high):
    F=Path('high.txt' if high else 'low.txt')
    rows=[list(map(int,l.split())) for l in F.read_text().splitlines()]
    check(len(rows)==151 and all(len(q)==3 for q in rows))
    s=arb_poly([0,5])*(arb(1)/8)
    a,b=arb_poly([1]),s
    R=[arb_poly([]) for k in range(3)]
    for w in rows:
        R=[u+a*j for u,j in zip(R,w)]
        a,b=b,2*s*b-a
    for j in range(3):
        check(sum(abs(t[j]) for t in rows)<=4*10**14)
        if j<2:check(sum((-1)**i*t[j] for i,t in enumerate(rows[::2]))==0)
        elif high:check(all(t[j]==0 for t in rows))
        else:check(all(t[j]==0 for t in rows[1::2]))
    return [q*(arb(1)/10**14) for q in R]
def short(P,r):
    z=P.coeffs()
    if not z:return arb_poly([])
    err=sum(abs(u)*r**i for i,u in list(enumerate(z))[23:])
    return arb_poly([z[0]+arb(0,arb(err).upper())]+z[1:23])
def prepare(high):
    with ctx.workprec(880):
        R=tables(high)
        pols=R+[arb_poly(q.coeffs()[1:]) for q in R[:2]]
        out={}
        for j in range(-59,59):
            f=arb_poly([2*j+1,1])*(arb(1)/100)
            values=[q(f) for q in pols]
            with ctx.workprec(88):
                out[j]=[short(q,arb('1.29')) for q in values+[100*p.derivative() for p in values[:2]]]
    return out
if __name__=='__main__':
    t=time()
    for h in [False,True]:
        A=prepare(h)
        print(h,time()-t)
        print([float(q(0)) for q in A[20]])

