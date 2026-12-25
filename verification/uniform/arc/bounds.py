"""Auxiliary absolute bounds for pp. 22-25 and 40 of the main proof."""
from assemble import *
def run():
    maxweight=a(0)
    maxsum=a(0)
    check(a(1)/a('1.84')-a('1.84').cot()<a('.83'))
    check((a('.83')*a('.9')/1000).exp()<a('1.001'))
    for d in range(304):
        x,z,s=center0(d)
        check(z+s<a('.9') and x/a(10**6)+1<a('1830'))
        X,t=pair(d)
        check((max(X)/a(10**6)+t)*a('1.001')/1000<a('1.84'))
        q,Q=limits(d)
        check(13<=q<=Q)
        # The signed rules have magnitude at most 100 max(1,309/q)^2.
        bound=100*max(a(1),a(309)/q)**2
        W=4*Q/a('1.84').sinc()**2
        if d>=45:
            c=base(d)
            S=(a('1.001')*c/1000).sinc().lower()
            W=max(W,2*(a('2.974')*c/S+2/S**2))
        for j in range(2):
            for i in range(1+int(d!=0)):
                g,h=shapes(d,j)[i]
                total=sum(abs(t) for t in g)
                maxsum=max(maxsum,total.upper())
                check(total<a('1.5') and sum(h)<8)
        # Bounds include both sets of negative penalties, regardless of sign of W.
        P=2*1001*W*bound*8**2/a('.999')
        maxweight=max(maxweight,P.upper())
        check(P<10**13)
        if d<244:check(2*1001*W*100*8**2/a('.999')<10**12)
    check(2*(42*a('.7').sinh()-405*a('.7')).exp()/(1-(-a('.7')).exp())<1/a(2)**204)
    print('nominal coefficient sum below',float(maxsum)+1e-8)
    print('squared weight below',int(float(maxweight))+2)
    print('PASS: auxiliary Taylor bounds')
if __name__=='__main__':run()

