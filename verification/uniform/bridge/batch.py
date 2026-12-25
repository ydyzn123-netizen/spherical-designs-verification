from pathlib import Path
import os,sys,subprocess
from concurrent.futures import ThreadPoolExecutor
offsets=range(-960,961,80)
def single(i):
    os.environ['OFFSET']=str(i)
    from verify import prepare,Refine,run,masses,cap
    f=Path('boxes')/('%d.txt'%i)
    data=prepare()
    app=Refine(data)
    print('mass vector',masses[:cap])
    run(data,app,f)
def start(i):
    path=Path('logs')/('%d.log'%i)
    with path.open("w") as out:
        q=subprocess.run([sys.executable,'batch.py',str(i)],stdout=out,stderr=out)
    print(i,'PASS' if not q.returncode else 'FAIL',flush=True)
    return q.returncode
if __name__=='__main__':
    if sys.argv[1].startswith('all'):
        Path('logs').mkdir(exist_ok=True)
        Path('boxes').mkdir(exist_ok=True)
        with ThreadPoolExecutor(int(sys.argv[1][3:])) as pool:
            result=list(pool.map(start,offsets))
        if any(result):raise ArithmeticError('failed')
        print('ALL BINS PASSED')
    else:
        single(int(sys.argv[1]))

