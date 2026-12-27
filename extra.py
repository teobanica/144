"""Companion calculations for the revision. Run with Python 3.10+."""
from check import Q, Fs, transfer, angular, direct, mult, C, catalog, apply
from functools import cache
from math import expm1, factorial, exp
from sympy import Rational, sqrt, simplify
from sympy.physics.wigner import wigner_6j


def magnetic(E):
    V=sorted(E)
    g,t=V[0],V[-1]
    G={v:[u for u in V if u[0]<v[0] and abs(v[1]-u[1])<=2] for v in V}
    weights=tuple(c[-1] for c in C[1:])
    @cache
    def box(v,r):
        if v==g:
            return ((Q(1),Q(1)),)*3 if r==0 else None
        bounds=[]
        for u in G[v]:
            leave=r-int(u[2]==v[2])
            if leave<0: continue
            b=box(u,leave)
            if b is None: continue
            bounds.append([(mult(v[1],u[1],k+1)*p,mult(v[1],u[1],k+1)*q)
                           for k,(p,q) in enumerate(b)])
        if not bounds: return None
        return tuple((min(min(a) for a in col),max(max(a) for a in col))
                      for col in zip(*bounds))
    def lower(c,b):
        return C[0][-1]+sum(a*(lo if a>=0 else hi) for a,(lo,hi) in zip(c,b))
    # For equal next spin and parity the highest available energy covers every
    # continuation of a lower level. Keep ground separately.
    branches={}
    for v in V:
        branches[v]=list({(u[1],u[2],u==g):u for u in G[v]}.values())
    output=[]
    for r in range(12):
        best=Q(2)
        witness=None
        visited=set()
        def visit(v,n,c,path):
            nonlocal best,witness
            if (v,n,c) in visited: return
            visited.add((v,n,c))
            if v==g:
                assert n==0
                best=C[0][-1]+sum(c)
                witness=path
                return
            candidates=[]
            for u in branches[v]:
                m=n-int(u[2]==v[2])
                if m<0: continue
                b=box(u,m)
                if b is None: continue
                d=tuple(s*mult(v[1],u[1],k) for k,s in enumerate(c,1))
                candidates.append((lower(d,b),u,m,d))
            for bound,u,m,d in sorted(candidates):
                if bound>=best: break
                visit(u,m,d,path+[u])
        visit(t,r,weights,[t])
        seq=tuple(v[1] for v in witness)
        assert direct(seq)[-1]==best==angular(seq)[-1]
        assert sum(u[2]==v[2] for u,v in zip(witness,witness[1:]))==r
        output.append(best)
        print('M1',r,len(visited),float(best),len(seq)-1,seq,flush=True)
        if r==11: print('energies', [float(v[0]) for v in witness])
    assert output[-1]==Q(19,80)
    assert all(x>y for x,y in zip(output,output[1:]))
    # Four emissions can reach F=6 once a magnetic final step is allowed.
    v_by_energy={v[0]:v for v in V}
    path=[v_by_energy[Q(h)] for h in ('23107.25','15098.95','3719.705','2771.675','0')]
    assert all(u in G[v] for v,u in zip(path,path[1:]))
    assert [v[2]==u[2] for v,u in zip(path,path[1:])]==[False]*3+[True]
    assert direct(tuple(v[1] for v in path))[0]==Q(1,168000)
    return output


def repump_channels():
    expected = {
      # keys = lower F, doubled upper J, upper F
      (7,17,8):Q(1), (7,15,8):Q(1024,225), (7,13,8):Q(289,225),
      (8,17,9):Q(1),(8,15,9):Q(1), (8,17,8):Q(1,5120),
      (8,15,8):Q(121,125), (8,13,8):Q(127449,128000)}
    blue = {7:Q(399,2515456),8:Q(950,44217)}
    d={}
    for F in (6,7,8):
        for y in (17,15,13):
            for i,G in enumerate(Fs(y)):
                row=transfer(y,15)[i]
                r=row[F-6]
                A=transfer(15,y)[F-6][i]
                B=row[3]
                C=Q(2*G+1,2*F+1)*r*B
                assert C==A*B*Q(y+1,16)
                if C:
                    d[F,y,G]=(r,A,B,C)
                    print(F,y,G,r,A,B,C,C/blue[F])
    assert {k:v[3]/blue[k[0]] for k,v in d.items()}==expected
    for F,y,G in [(8,15,9),(7,13,8)]:
        assert max(v[2] for k,v in d.items() if k[0]==F)==d[F,y,G][2]
    assert d[8,15,9][1:3]==(Q(19,867),Q(50,51))
    assert d[7,13,8][1:3]==(Q(1,4200),Q(133,136))
    assert d[8,15,9][0]==d[8,17,9][2] and d[8,15,9][2]==d[8,17,9][0]
    assert transfer(13,15)[-1]==[Q(0),Q(1,5440),Q(7,320),Q(133,136)]
    # Test the general exchange identity on a grid of half-integral spins.
    for x in range(1,18):
        for i in range(1,8):
            j,I=Rational(x,2),Rational(i,2)
            T=j+I
            q=I/((j+1)*T)
            for J,a in ((j,q),(j+1,1-q)):
                r=[(2*J+1)*(2*f+1)*wigner_6j(J,T,I,f,j,1)**2 for f in (T-1,T)]
                assert r==[a,1-a]
    print('Exchange identity checked on 119 spin pairs.')
    return d


def spectroscopic_checks():
    # Nominal values in MHz. Energies label levels; only differences of
    # hyperfine shifts enter the tests. See references in the manuscript.
    levels={0:(15,673.753,1449.330),285.5:(13,532.204,928.861),
            462.08:(15,472.643,1154.239),4646.83:(17,481.738,2245.914),
            19080.13:(15,1086.4,1616),8506.71:(17,915.3,464),
            23043.43:(13,685.7,915),
            23107.25:(17,758,1386)}  # Calculated, Elantkowska et al., Table 3
    def shift(v,f):
        x,a,b=levels[v]
        j=x/2
        k=f*(f+1)-j*(j+1)-3.75
        return a*k/2+b*(.75*k*(k+1)-3.75*j*(j+1))/(6*j*(2*j-1))
    c=29979.2458
    print("Ground MHz", [shift(0,f) for f in Fs(15)])
    print("Ground span", (shift(0,9)-shift(0,6))/c)
    for v in (285.5,462.08,4646.83):
        x=levels[v][0]
        eps=[(shift(v,f)-shift(0,h))/c for i,f in enumerate(Fs(x))
             for h in Fs(15) if transfer(x,15)[i][h-6]]
        print('last',v, max(eps,key=abs),((v+max(eps))/(v+min(eps)))**3)
        print('A/S, occupation, absorption/A',2.0261e-6*v**3/(x+1),
              1/expm1(v*1.438776877/295),(x+1)/16/expm1(v*1.438776877/295))
    for x,y,f,h in ((17,15,10,9),(15,17,9,8),(17,15,8,9)):
        assert transfer(x,y)[Fs(x).index(f)][Fs(y).index(h)]>0
    print("middle shift",(shift(19080.13,9)-shift(8506.71,8))/c)
    print("433.84 offsets",[(f,shift(23043.43,8)-shift(0,f)) for f in (7,8,9)])
    print("two-tone spacing",shift(0,8)-shift(0,7))
    print("Ground 9-8 MHz",shift(0,9)-shift(0,8))
    assert abs(shift(0,8)-shift(0,7)-5224.39)<.005
    upper=shift(23107.25,10)-shift(23107.25,9)
    diff=upper-(shift(0,9)-shift(0,8))
    assert abs(upper-10*(758+1386/17))<1e-8
    print("Calculated example, upper, difference, rate ratio",upper,diff,19/17*(upper/diff)**2)
    print("leak endpoint yields")
    w=(17,15,15,13,13,15,17,15,15,15,15,13,11,11,9,9,9,11,13,13,13,15)
    p=direct(w)
    print(float(p[3]+(p[1]+p[2])*Q(133,136)),
          float(p[3]+p[2]*Q(50,51)+p[1]*Q(133,136)))
    print("Ho angular check")
    def ho(w):
        p={12:Q(1)}
        for x,y in zip(w,w[1:]):
            p={h:sum(a*(x+1)*(2*h+1)*Q(wigner_6j(Rational(x,2),f,Rational(7,2),
                 h,Rational(y,2),1)**2) for f,a in p.items() if abs(f-h)<=1)
                 for h in range((y-7)//2,(y+7)//2+1)}
        return p[11]
    for i in [15,17,19]:
        for j in [13,15,17]:
            if abs(i-j)<=2:
                p=ho((17,i,j,15))
                print(i,j,p,float(p))
    print("Normalization of the deorientation factors")
    for x in range(1,20,2):
        for y in range(max(1,x-2),x+3,2):
            for k in range(min(3,x,y)+1):
                a=lambda n:Rational(factorial(n)*factorial(n+1),factorial(n-k)*factorial(n+k+1))
                u=(-1)**((x+y)//2+k+1)*sqrt((x+1)*(y+1))*wigner_6j(
                    Rational(x,2),Rational(x,2),k,Rational(y,2),Rational(y,2),1)
                assert simplify(u*sqrt(a(x)/a(y))-mult(x,y,k))==0


def shifted_bounds(V,E,D):
    g,t=V[0],V[-1]
    M=Q(1202155830903932294727913,120300983135020212525000000)
    L=Q(13736762031939926851803179,19477302031384224885000000)
    l=Q(14173,14739)
    paths=[(t,a,b,g) for a in D[t] for b in D[a] if g in D[b]]
    assert len(paths)==673
    from collections import Counter
    counts=Counter((a[1],b[1]) for _,a,b,_ in paths)
    print("Three-photon multiplicities", sorted(counts.items()))
    assert [counts[k] for k in sorted(counts)]==[182,203,114,98,55,21]
    m={v:min(v[0]-u[0] for u in E[v]) for v in V[1:]}
    def lower(p,k): return p/(p+(1-p)*k)
    for delta in map(Q,('0','.2','.4','.5','.75','1')):
        @cache
        def r(d):
            assert delta<d
            return ((d+delta)/(d-delta))**3
        R={g:Q(1)}
        for v in V[1:]:
            R[v]=r(m[v])*max(r(v[0]-u[0])*R[u] for u in D[v])
        k=R[t]
        def tilt(w,tight):
            # Skip a factor if only one parent state or only one
            # parent-daughter pair is possible on this prefix.
            F={10}
            K=Q(1)
            for v,u in zip(w,w[1:]):
                x,y=v[1],u[1]
                G={h for f in F for i,h in enumerate(Fs(y))
                   if transfer(x,y)[Fs(x).index(f)][i]}
                if not tight or len(F)>1: K*=r(m[v])
                if not tight or len(F)>1 or len(G)>1: K*=r(v[0]-u[0])
                F=G
            return K
        R3=max(tilt(w,False) for w in paths)
        better=min(lower(angular(tuple(v[1] for v in w))[-1],tilt(w,True)) for w in paths)
        if delta==1: assert better>Q(9568,10000)
        six=k*M/(1-M+k*M)
        print('delta R p9lo p6hi s(.001) p9three p9refined',
              *(round(float(q),9) for q in (delta,k,lower(L,k),six,Q(1,1000)/six,lower(l,R3),better)))


def examples(V,E,D):
    """Propagate the incoming hyperfine population. First row is equal S.
    Draw order matches the supplied referee experiment (NumPy PCG64, seed 1).
    """
    import numpy as np
    g,t=V[0],V[-1]
    can={g}
    for v in sorted(E):
        if can.intersection(E[v]): can.add(v)
    out={v:[u for u in E[v] if (v,u)!=(t,g)] for v in sorted(can) if v!=g}
    s=np.vstack([np.ones(sum(map(len,out.values()))),
                 np.random.default_rng(1).chisquare(1,(400,sum(map(len,out.values()))))])
    i=0
    prob={}
    for v,us in out.items():
        w=s[:,i:i+len(us)]*np.array([float(v[0]-u[0])**3 for u in us])
        prob[v]=w/w.sum(axis=1,keepdims=True)
        i+=len(us)
    flow={v:np.zeros((401,4)) for v in V}
    lengths={v:np.zeros((401,24)) for v in V}
    flow[t][:,-1]=1.
    lengths[t][:,0]=1.
    last={}
    for v in V[:0:-1]:
        for j,u in enumerate(out[v]):
            if u not in flow: continue
            a=prob[v][:,j,None]
            flow[u]+=a*(flow[v]@np.array(transfer(v[1],u[1]),float))
            lengths[u][:,1:]+=a*lengths[v][:,:-1]
            if u==g: last[v]=a[0,0]*flow[v][0].sum()
    R=flow[g].sum(axis=1)
    assert np.allclose(R,lengths[g].sum(axis=1))
    X=np.column_stack([R,flow[g][:,3]/R,flow[g][:,0]/R,
                       lengths[g]@np.arange(24)/R,lengths[g][:,3]/R])
    print("R, p9, p6, mean count, fraction of three photons")
    print("equal",X[0])
    print("random min, 5%, median, 95%, max",np.quantile(X[1:],[0,.05,.5,.95,1],axis=0))
    terminal={float(v[0]):p/R[0] for v,p in last.items()}
    for energy,rate,p0 in ((462.08,12.50,.2787),(285.5,3.37,.1965)):
        v=next(v for v in V if float(v[0])==energy)
        assert E[v]==[g] and terminal[energy]>p0
        assert 2.0261e-6*energy**3/(v[1]+1)<rate
    lower=.2787*exp(-1.25)+.1965*exp(-.337)
    assert lower>.21
    print("Delay lower bound at 100 ms",lower)
    print("last",[(float(v[0]),round(p/R[0],7)) for v,p in sorted(last.items(),key=lambda z:-z[1])[:4]])
    assert abs(X[0,1]-.9706)<.00005 and abs(np.median(X[1:,1])-.9692)<.00005


if __name__=="__main__":
    V,E,D=catalog()
    magnetic(E)
    spectroscopic_checks()
    repump_channels()
    shifted_bounds(V,E,D)
    examples(V,E,D)
    print("All revision checks passed.")
