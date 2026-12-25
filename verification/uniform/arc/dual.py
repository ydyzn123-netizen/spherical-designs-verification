from assemble import *
from scipy.linalg import solve_triangular
def measure(d):
    m=limits(d)[0]
    p=(m-1)%2
    im,d0,T1,T2,n=cases[0]
    M,err,bd=sample(d0,n,p,m,m)
    j=(m-1-p)//2
    for T,w in [(T1,-.014),(T2,.005)]:
        buf=np.load('data/m%d-%d.npy'%(T,p),mmap_mode='r')[:,j:,j:]
        for i in range(2):
            add=buf[i]*(w/(m**(2*i)))
            M[i]+=add
            bd+=np.sqrt(norm2(add))
    A=M[0]+M[1]
    A.flat[::len(A)+1]+=.00000045
    K=np.linalg.cholesky(A)
    check(np.sqrt(norm2(A-dot(np.ascontiguousarray(K.T))))<1e-9)
    check(norm2(K)<530000 and bd<530000 and err<1e-9)
    X,t=pair(d)
    Z=np.zeros((K.shape[0],2,10))
    for i,x in enumerate(X):
        q=evals(x,n)[:,:,m-1::2]
        Z[:,i,0]=(x/10**6)*q[0,0]
        Z[:,i,1:]=q[:,1,:].T
    T=Z.reshape(len(K),-1)
    Y=solve_triangular(K,T,lower=True)
    e=np.sqrt(norm2(K@Y-T))
    f=np.sqrt(norm2(Y))
    check(e<1e-10 and f<1 and np.sqrt(norm2(T))<2 and t<a('.07'))
    R=Y.reshape(Z.shape)
    nom=np.linalg.norm(R[:,0,0]-int(d!=0)*R[:,1,0])
    err=sum(np.linalg.norm(R[:,i,j])*float(t)**j*1.001**(j-1)/factorial(j) for i in range(1+int(d!=0)) for j in range(1,10))
    upper=2*(nom+err+.00001)*1.001
    print(m,round(float(t),6),'cost %.9f residual %.3g norm %.4f'%(upper,e,f),flush=True)
    return upper
if __name__=='__main__':
    upper=np.linalg.norm([measure(d) for d in range(6)])
    check(upper<.03395)
    print('upper',upper)

