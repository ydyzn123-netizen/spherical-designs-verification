from entries import *
from config import cases
import entries
def make():
    t=time.time()
    Path('data').mkdir(exist_ok=True)
    for case,(hi,d,T1,T2,n) in enumerate(cases):
        entries.N=n
        for p in [0,1]:
            size=(n-p)//2+1
            for T in [T1,T2]:
                A=np.lib.format.open_memmap('data/m%d-%d.npy'%(T,p),mode='w+',dtype='float64',shape=(2,size,size))
                for j,l in enumerate(moment(T,p)):
                    v=np.array([(a/Q,b/Q) for a,b in l])
                    A[:,j,j:]=A[:,j:,j]=v.T
                A.flush()
                del A
                print(T,p,round(time.time()-t,2),'s',flush=True)
if __name__=='__main__':make()
