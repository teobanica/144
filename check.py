"""Exact checks for On the laser cooling of terbium atoms. Run python check.py."""
from collections import Counter
import csv
from fractions import Fraction as Q
from functools import cache
from math import prod
from pathlib import Path
from sympy import Rational
from sympy.physics.wigner import wigner_6j


def Fs(x):
    return range(abs(x-3)//2, (x+3)//2+1)


@cache
def transfer(x,y):
    """Rows F at x=2J, columns G at y=2K. Both in ascending order."""
    def prob(f,g):
        if abs(f-g)>1 or f+g==0:
            return Q(0)
        z=wigner_6j(Rational(x,2),f,Rational(3,2),g,Rational(y,2),1)
        return (x+1)*(2*g+1)*Q(z*z)
    P=[[prob(f,g) for g in Fs(y)] for f in Fs(x)]
    assert all(sum(row)==1 and min(row)>=0 for row in P)
    return P


def pi(x):
    return [Q(2*f+1,4*(x+1)) for f in Fs(x)]


@cache
def phi(x):
    """Stretched-normalized polynomials by Gram-Schmidt. One row per rank."""
    out=[]
    def dot(u,v):
        return sum(a*b*c for a,b,c in zip(u,v,pi(x)))
    for k in range(len(Fs(x))):
        v=[Q((f*(f+1))**k) for f in Fs(x)]
        for u in out:
            c=dot(v,u)/dot(u,u)
            v=[a-c*b for a,b in zip(v,u)]
        out.append([a/v[-1] for a in v])
    return out


@cache
def mult(x,y,k):
    t=k*(k+1)
    if k>min(x,y):
        return Q(0)
    if y<x:
        return Q(1)
    if x==y:
        return 1-Q(2*t,x*(x+2))
    return (1-Q(t,y*(y-1)))*(1-Q(t,y*(y+1)))


def apply(row,mat):
    return [sum(a*b for a,b in zip(row,col)) for col in zip(*mat)]


def check_matrices():
    for x in range(1,24,2):
        for y in range(max(1,x-2),x+3,2):
            P=transfer(x,y)
            for k,v in enumerate(phi(y)):
                a=[sum(t*b for t,b in zip(r,v)) for r in P]
                b=phi(x)[k] if k<len(phi(x)) else [0]*len(Fs(x))
                assert a==[mult(x,y,k)*z for z in b]
            if 9<=x<=19 and 9<=y<=19:
                for u,v in zip(P,P[1:]):
                    assert all(sum(u[:k])>=sum(v[:k]) for k in range(1,4))
    print("P(17,15):")
    for row in transfer(17,15):
        print(' '.join(map(str,row)))


C=[[z*p/sum(a*a*b for a,b in zip(v,pi(15))) for z,p in zip(v,pi(15))]
   for v in phi(15)]
assert [r[3] for r in C]==[Q(19,64),Q(513,1088),Q(665,3264),Q(91,3264)]


def angular(w):
    factors=[prod(mult(i,j,k) for i,j in zip(w,w[1:])) for k in range(4)]
    return apply(factors,C)


def direct(w):
    p=[0,0,0,1]
    for i,j in zip(w,w[1:]):
        p=apply(p,transfer(i,j))
    return p


def check_angular():
    w=(17,17)+tuple(range(15,0,-2))+tuple(range(1,16,2))
    assert angular(w)==direct(w) and angular(w)[-1]==Q(81,340)
    assert prod(mult(i,i+2,1) for i in range(1,15,2))==Q(17,45)
    assert mult(17,19,1)*mult(19,19,1)<mult(17,17,1)
    assert mult(17,19,1)*mult(19,21,1)<mult(17,17,1)
    for k in range(1,4):
        assert mult(17,17,k)**2<mult(17,19,k)
    print("Angular floor",angular(w)[-1],"at",w)


def catalog():
    with Path(__file__).with_name('tb.csv').open() as file:
        rows=list(csv.reader(file))[1:]
    levels=sorted((Q(e),int(j),int(p)) for e,j,p,_ in rows)
    assert len(set(levels))==len(levels)==251 and sum(x[2] for x in levels)==161
    assert levels[-1]==(Q('23107.25'),17,0)
    E={v:[u for u in levels if v[0]>u[0] and u[2]!=v[2] and abs(u[1]-v[1])<=2]
       for v in levels}
    g,t=levels[0],levels[-1]
    assert sum(map(len,E.values()))==5175
    assert Counter(u[1] for u in E[t] if u!=g)=={15:17,17:8,19:3}
    reachable={t}
    for v in reversed(levels):
        if v in reachable:
            reachable.update(E[v])
    can={g}
    for v in levels:
        if can.intersection(E[v]):
            can.add(v)
    V=sorted(can & reachable)
    D={v:sorted(set(E[v]) & can) for v in V}
    assert (len(reachable),len(V),sum(map(len,D.values())))==(115,106,1530)
    assert {v[1] for v in V}==set(range(9,20,2))
    print("Dead ends",sorted(float(v[0]) for v in reachable-{g} if not E[v]))
    print("Minimum outgoing separation",float(min(v[0]-u[0] for v in V for u in E[v])))
    return V,E,D


def table(V,D):
    g,t=V[0],V[-1]
    tail={g:Counter({(15,):1})}
    for v in V[1:]:
        c=Counter()
        for u in D[v]:
            for w,n in tail[u].items():
                c[(v[1],)+w]+=n
        tail[v]=c
    A=tail[t]
    assert (len(A),sum(A.values()))==(20016,54863450)
    assert A.pop((17,15))==1
    keys={w:tuple(sorted((i,j) for i,j in zip(w,w[1:]) if i<=j)) for w in A}
    P={}
    for w,key in keys.items():
        if key not in P:
            P[key]=angular(w)
    assert len(P)==5486
    print("Photons, paths, words, min and max F=9")
    for n in range(3,24,2):
        words=[w for w in A if len(w)==n+1]
        q=[P[keys[w]][3] for w in words]
        print(n,sum(A[w] for w in words),len(words),'%.9f %.9f'%(float(min(q)),float(max(q))))
        if n==3:
            for w in sorted(words):
                assert direct(w)==P[keys[w]]
                print(' ',w,A[w],direct(w)[3])
    lo=min(A,key=lambda w:P[keys[w]][3])
    hi=max(A,key=lambda w:P[keys[w]][3])
    p=P[keys[lo]]
    assert p==direct(lo) and P[keys[hi]]==direct(hi)
    assert p[-1]==Q(13736762031939926851803179,19477302031384224885000000)
    assert P[keys[hi]][3]==Q(108943,110466)
    assert all(p[i]==max(row[i] for row in P.values()) for i in range(3))
    assert all(0<=row[0]<=row[1]<=row[2]<=row[3] for row in P.values())
    assert min(P[keys[w]][0] for w in A if len(w)>4)==Q(13,3755844)
    print("First destinations: energy, doubled J, sequences, min, max")
    for v in D[t]:
        if v!=g:
            probs=[P[keys[(17,)+w]][3] for w in tail[v]]
            print("%.2f"%float(v[0]),v[1],len(probs),"%.6f %.6f"%(min(probs),max(probs)))
    print("Minimizer",lo,A[lo],list(map(float,p)))
    print("Maximizer",hi,A[hi])
    print("Max F=6",p[0],"; cumulative floors",[float(sum(p[i:])) for i in (3,2,1)])
    for k in range(1,4):
        b={g:Q(1)}
        for v in V[1:]:
            b[v]=min(mult(v[1],u[1],k)*b[u] for u in D[v])
        assert b[t]==prod(mult(i,j,k) for i,j in zip(lo,lo[1:]))
    v=t
    witness=[v]
    for j in lo[1:]:
        v=max(u for u in D[v] if u[1]==j)
        witness.append(v)
    print("One chain:",[float(v[0]) for v in witness])
    return p


def sensitivity(V,E,D,p):
    g,t=V[0],V[-1]
    for delta in [Q('0.01'),Q('0.05'),Q('0.1'),Q('0.2')]:
        def r(d):
            assert d>delta
            return ((d+delta)/(d-delta))**3
        R={g:Q(1)}
        for v in V[1:]:
            m=min(v[0]-u[0] for u in E[v])
            R[v]=r(m)*max(r(v[0]-u[0])*R[u] for u in D[v])
        print("Frequency scenario",float(delta),float(R[t]),float(p/(p+(1-p)*R[t])))


def pump(p):
    M=transfer(17,15)
    z=[0,0,0,1]
    for n in range(153):
        if n in [1,10,35,36,51,100,152]:
            print("Trials",n,"from 6,7,8:",*['%.8f'%float(t) for t in z[:3]],
                  "worst by #tones",*[round(float(sum(p[i]*z[i] for i in range(3-b,4))),8) for b in range(4)])
        z=[sum(a*b for a,b in zip(row,z)) for row in M]
    for n in [10000,50000,100000]:
        b=1e-5
        print("N",n,"no return, full electronic return at angular endpoints",
              *[(1-b*(1-float(r)))**n for r in [0,p[3],Q(108943,110466)]])


if __name__=='__main__':
    check_matrices()
    check_angular()
    V,E,D=catalog()
    p=table(V,D)
    sensitivity(V,E,D,p[3])
    pump(p)
    print("All checks passed.")
