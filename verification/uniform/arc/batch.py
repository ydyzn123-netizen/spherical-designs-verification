from assemble import *
def test(l,u,p):
    if l==u and p!=(l-1)%2:return
    success,*res=trial(l,u,p,int(l>190),full=True)
    if success:
        err,bd,f,r=res
        check(err<1e-9 and r<1e-9)
        check(max(bd,f)<(530000 if u<=66 else 15000))
        return
    if u==l:
        raise ArithmeticError((l,p))
        return
    k=(l+u)//2
    test(l,k,p);test(k+1,u,p)
def segments():
    start=11
    for stop,w in [(66,0),(120,6),(148,5),(167,2),(190,4),(220,5),(255,7),(309,13)]:
        while start<=stop:
            end=min(start+w,stop)
            yield start,end
            start=end+1
if __name__=='__main__':
    for l,u in segments():
        for p in [0,1]:test(l,u,p)
    print('DONE',flush=True)

