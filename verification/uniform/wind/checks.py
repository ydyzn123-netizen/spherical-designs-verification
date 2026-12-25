from profiles import check
from flint import arb as a,ctx
ctx.prec=120
def point(x):
    v=x.acosh()
    return 3*(2*v-620*(v-v.tanh())).exp()*310**2
def run():
    # Costs in units of the integrated energy for one order.
    check(1/(1/a('1.152')+a('.9')/310)>a('1.148'))
    check(1/(1/a('1.20')+a('.9')/310)>a('1.19'))
    h=a('5.929')
    w=a(310)/a('1.152')
    check(h*(a('5.941')/4000).sinc()/4-1/w>a('1.478'))
    check(a('1.152')/a('1.478')<a('.78'))
    check(a('.324')/a('1.478')<a('.22'))
    check(a('.6')/(w-a('.6'))<a('.0024'))
    check(a('.6')/(1-a('.6')/w)<a('.61'))
    check((a('5.941')/4000).sinc()-4/(h*w)>a('.997'))
    near=point(a('1.148'))
    far=point(a('1.19'))
    check(near<a('2.7e-7'))
    check(6*(near*4+far*100*310**2/13**2)<a('.000009'))
    q=a('1.2')
    p=4*150/(a('1.6')**2-q**2).sqrt()
    c=32*q+32*a('1.18')**2/a('1.148')+q**3*2*p**2/310**2
    check(c<90)
    v=(a('.5')/a('.78')).atanh()
    check(a('1.6').acosh()-(a('1.6').acosh().tanh())+a('.78')*v.cosh().log()-a('.5')*v>a('.09'))
    check(a(10)**8*310**2*(-a('.18')*310).exp()<a('.00000001'))
    check(90*near<a('.000025'))
    check(12*a('.000025')*a('.154')+30*a('1e-8')<a('.00005'))
    check(12*16*near*a('.04')<a('.000003'))
    check(4*16*near<a('.001'))
    check((a('.985').sqrt()-a('.02'))**2>a('.94'))
    check(a('.04')*a('.070')*a('.98')**2>a('.0021'))
    from math import factorial
    check(1/(50*a('.05').sinc()*(1-200/a.pi()*(a(50)**159/factorial(159))**2))<a('.022'))
    check(a('.04')*a('.00015')*4*a('.022')*a('1.051')<a('.000001'))
    q=a('.94')*a('.0021')*(1-4*near)-a('.000009')-a('.00005')-a('.000003')-a('.000001')
    print('lower bound after tails',float(q))
    check(q>a('.0017'))
    print('PASS: order 310 and above')
if __name__=='__main__':run()

