"""Check package integrity and coverage of recorded results with Python 3."""
import csv,hashlib
from pathlib import Path

def require(condition,*ctx):
    if not condition:
        raise ValueError(ctx or "inconsistent package")

def inventory(root):
    root=Path(root)
    manifest=(root/'SHA256SUMS').read_text().splitlines()
    for row in manifest:
        sig,path=row.split('  ',1)
        require(not Path(path).is_absolute() and '..' not in Path(path).parts,path)
        require(hashlib.sha256((root/path).read_bytes()).hexdigest()==sig,path)
    print('Verified',len(manifest),'file digests.')
    def lines(path):return (root/path).read_text(encoding="utf8").splitlines()
    def table(path):return list(csv.DictReader(lines(path)))
    def integers(line):return list(map(int,line.split()))
    c=table('101-256/results.csv')
    require(len(c)==156)
    for t,row in enumerate(c,101):
        require(int(row['t'])==t and int(row['points'])==(t+1)**2 and row['result']=='PASS',t)
        data=lines('101-256/nodes/%d.txt'%t)
        j,g,h,poles=integers(data[0])
        require(j==t and len(data)==int(row['n'])+1 and g==int(row['g']) and h==int(row['h']),t)
        total=poles+sum(g*(1 if wall else 2)*(1 if eq else h) for _,_,wall,eq in map(integers,data[1:]))
        require(total==(t+1)**2,t)
    print('Appendix A passed for 156 degrees.')
    c=table('257-300/results.csv')
    require(len(c)==12298)
    stream=iter(c)
    for t in range(257,301):
        data=lines('257-300/%d.txt'%t)
        b=integers(data[1])
        require(int(data[0])==t and len(b)==t+1 and min(b)>0 and sum(x*x for x in b)<33000**2,t)
        require(sum(q*(1+(v!=0)) for q,u,v in map(integers,data[2:]))==(t+1)**2,t)
        for m,v in enumerate(b):
            row=next(stream)
            require(int(row['degree'])==t and int(row['m'])==m and int(row['budget_millionths'])==v and row['status']=='PASS',t,m)
            require(0<=int(row['integer_residual'])<(1<<58)//100000,t,m)
    print('Appendix B passed for 44 degrees and 12298 order tests.')
    logs=lines('301-999/results.log')
    require(len(logs)==699)
    metrics=[]
    for t,row in enumerate(logs,301):
        s,j,e,z,r,h,b,tm=row.split()
        require(s=='PASS' and int(j)==t and float(b)+1e-5<.105,t)
        data=lines('301-999/points/%d.txt'%t)
        require(int(data[0])==t+1 and sum(q+r for q,u,r,v in map(integers,data[1:]))==(t+1)**2,t)
        metrics.append((float(b),t))
    require(max(metrics)==(.1038656,313))
    print('Appendix C passed for 699 degrees. Largest recorded bound and degree',max(metrics))
    prefix='uniform/bridge/'
    logs=lines(prefix+'certificate.log')
    offsets=list(range(-960,961,80))
    require(logs[-1]=='ALL BINS PASSED' and sorted(int(r.split()[0]) for r in logs[:-1] if r.endswith(' PASS'))==offsets)
    fixed=lines(prefix+'fixed.txt')
    require(len(fixed)==25)
    for i,row in zip(offsets,fixed):
        data=lines(prefix+'boxes/%d.txt'%i)
        require(len(data)==129 and all(integers(z)[0]==j for j,z in enumerate(data)),i)
        require(len(integers(row))==21 and integers(row)[0]==13)
        logs=lines(prefix+'logs/%d.log'%i)
        require(logs[-1]=='PASS: latitude self-map.' and float(logs[-2].split()[-1])<.99,i)
    print('All 25 latitude intervals passed.')
    prefix='uniform/arc/'
    orders=[]
    for p in [0,1]:
        logs=lines(prefix+'tiny%d.log'%p)
        require(logs[-1]=='SMALL ORDERS PASSED %d'%p)
        for line in logs:
            if line.startswith('test '):
                cols=line.split()
                require(float(cols[-1])<1e-9 and float(cols[3])<1e8 and int(cols[5])<10**7)
                orders.append(int(cols[1]))
    logs=lines(prefix+'checked.log')
    require(logs[-1]=='DONE')
    for line in logs:
        if line.startswith('PASS '):
            g=line.split()
            l,h,p=map(int,g[1:4])
            require(p in [0,1] and 11<=l<=h<=309 and float(g[5])<1e-9 and float(g[11])<1e-9)
            orders.extend(m for m in range(l,h+1) if (m-1)%2==p)
    require(sorted(orders)==list(range(1,310)))
    require(float(lines(prefix+'dual.log')[-1].split()[1])<.03395)
    require('PASS: polar energy and radius' in lines(prefix+'numbers.log'))
    print('All orders 1 to 309 covered exactly once and the six error bounds recorded.')
    prefix='uniform/wind/'
    require(sum(x.startswith('PASS:') for x in lines(prefix+'fibers.log'))==16)
    require('PASS: masks and samples, high = False' in lines(prefix+'testmask.log'))
    require('PASS: order 310 and above' in lines(prefix+'numbers.log'))
    print('Uniform estimates from order 310 recorded.')
    print('Inventory complete. Run the mathematical verifiers as described in README.md.')
if __name__=='__main__':inventory(Path(__file__).resolve().parent)

