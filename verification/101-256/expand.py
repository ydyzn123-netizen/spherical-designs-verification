from pathlib import Path
import sys
from math import sin,cos,pi

def expand(t):
    rows=(Path(__file__).resolve().parent/'nodes'/f'{t}.txt').read_text().splitlines()
    degree,g,h,poles=map(int,rows[0].split())
    if t!=degree: raise ValueError('degree mismatch')
    for line in rows[1:]:
        a,b,wall,eq=map(int,line.split())
        theta=pi/2 if eq else a*2.**-48
        phi=[b*2.**-48,0,pi/g][wall]
        for j in range(g):
            for sign in ([1] if wall else [1,-1]):
                angle=2*pi*j/g+sign*phi
                for z in ([theta] if eq or h==1 else [theta,pi-theta]):
                    yield sin(z)*cos(angle),sin(z)*sin(angle),0. if eq else cos(z)
    if poles: yield 0.,0.,1.
    if poles==2: yield 0.,0.,-1.

if __name__=='__main__':
    degree=int(sys.argv[1])
    points=list(expand(degree))
    if len(points)!=(degree+1)**2: raise ValueError('point count mismatch')
    print('x,y,z')
    for point in points:
        print(','.join(format(a,'.17g') for a in point))
