from verify import *
from multiprocessing import Pool
def job(t):
    try:
        verify(t)
        return True
    except (ArithmeticError,FileNotFoundError) as exc:
        print('NO',t,exc,flush=True)
        return False
if __name__=='__main__':
    a,b,n=map(int,sys.argv[1:4])
    with Pool(n,initializer=bind) as p:
        done=p.map(job,range(a,b+1),chunksize=1)
    print('passed',sum(done),'of',len(done),flush=True)
    check(all(done))
