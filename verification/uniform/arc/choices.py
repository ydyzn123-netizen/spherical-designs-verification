from geom import limits
from functools import lru_cache
def rule(m,q,d):
    r=min(m%q,(-m)%q)
    if r==0:return (0.,)*4
    cost=max(1,(2*m+q)//(2*q)-1)**2
    if not d or 100*r<=(19 if d==1 else 22)*q:
        if m==r:return (.60,)*4
        return (-1.5*(2.5 if m in [q-r,q+r] else 22*cost),)*4
    if d==40:
        for end,b,c in [(320,.025,.028),(380,.012,.0131),(410,.008,.0087),(435,.0053,.0058),(450,.0033,.0036),(470,.0025,.0027),(500,0.,0.)]:
            if 1000*r<=end*q:break
        return ((b if m==r else -c if m==q-r else -4*cost),)*4
    if 41<=r<=66 and 17<=d<=27:
        if m in (r,q-r):return (.2,-.27)*2
        return (-30*cost,)*4
    if r<=66:
        if m in (r,q-r):return (.32,-.588236)*2
        return (-10.36*cost,)*4
    if m in (r,q-r):return (.135,-.16,.27,-.378) if d<=44 else (.082,-.091,.16,-.194)
    return (-100*cost,)*4
@lru_cache(None)
def choices(d,lo,hi):
    i,j=limits(d)
    if 100*hi<=22*i and d>=2:return [.60]*4
    return [min(t) for t in zip(*(rule(m,q,d) for m in range(lo,hi+1) for q in range(i,j+1)))]

