"""Checks for polarization switching, sections 8, 10-12. Run python switch.py."""
from fractions import Fraction as Q
from math import sqrt, pi, exp, cosh, sinh, cos, sin, log
from sympy import Rational, S, simplify
from sympy.physics.wigner import clebsch_gordan
import numpy as np
from check import direct, transfer

w = (17,15,15,13,13,15,17,15,15,15,15,13,11,11,9,9,9,11,13,13,13,15)
p6,p7,p8,p9 = direct(w)
mass = p7+p8
assert p8/17 > p7/15
cap = 16*p8/17+p7/15
success = Q(133,136)
assert transfer(13,15)[-1]==[Q(0),Q(1,5440),Q(7,320),success]


def cg_test(n):
    """Check signs, endpoints and common-phase cancellation against SymPy."""
    R = Rational(n+1,2*n-1)
    sizes={1:[], -1:[]}
    tr7=0
    for m in range(-n,n+1):
        block=[]
        for q in (1,-1):
            x,y=[clebsch_gordan(f,1,n,m,q,m+q) for f in (n-1,n)]
            a=Rational((n+q*m)*(n+1+q*m),2*n*(2*n-1))
            b=Rational((n-q*m)*(n+1+q*m),2*n*(n+1))
            if abs(m)<n:
                assert x==a**S.Half
            else:
                assert x==0
            assert y==-q*b**S.Half
            row=(x,y*R**S.Half)
            block.append(row)
            norm=simplify(x*x+R*y*y)
            if norm:
                assert norm==Rational(n+1+q*m,2*n-1)
                sizes[q].append(norm*(2*n-1))
                if q==1: tr7+=x*x/norm
        assert simplify(sum(a*b for a,b in zip(*block)))==0
    for d in sizes.values(): assert sorted(d)==list(range(1,2*n+1))
    assert tr7==Rational(2*n-1,2)
    if n==8:
        assert all(clebsch_gordan(7,1,8,m,0,m)**2==Rational(64-m*m,120)
                   for m in range(-7,8))
        r7,r8=transfer(13,15)[-1][1:3]
        assert r8/r7==119 and r8/r7/Q(R)==Q(595,3)
        print("I7/I8 for orthogonality:",r8/r7/Q(R))


def coupling(q,a=1.,b=sqrt(.6),phase=0.):
    """A fixed spherical polarization for both colours, order F=7 then F=8."""
    K=np.zeros((17,32),dtype=complex)
    for i,(f,m) in enumerate((f,m) for f in (7,8) for m in range(-f,f+1)):
        if abs(m+q)<=8:
            K[m+q+8,i]=float(clebsch_gordan(f,1,8,m,q,m+q))*(
                a if f==7 else b*np.exp(1j*phase))
    return K


def u(x,t):
    """No-photon ground amplitude followed by a full wait. x=Omega/Gamma."""
    v=1-4*x*x
    if abs(v)<1.e-12: return exp(-t/4)*(1+t/4)
    d=sqrt(abs(v))
    c,s=(cosh,sinh) if v>0 else (cos,sin)
    return exp(-t/4)*(c(t*d/4)+s(t*d/4)/d)


def no_photon(K,t):
    z,U=np.linalg.eigh(K.conj().T@K)
    assert min(z)>-1.e-12
    return (U*np.array([u(sqrt(max(0,x)),t) for x in z]))@U.conj().T


def photon_probabilities():
    a=sqrt(15)/8
    b=sqrt(.6)*a
    A,B=[coupling(q,a,b) for q in (1,-1)]
    identity=np.eye(32)
    P=lambda x:np.linalg.pinv(x)@x
    assert np.linalg.norm(P(A)+P(B)-identity)<1.e-12
    assert np.linalg.matrix_rank(A)==np.linalg.matrix_rank(B)==16
    assert abs(np.trace(P(A)[:15,:15])-7.5)<1.e-12
    for delta in (0.,pi/6,pi/2,pi):
        other=coupling(-1,a,b,delta)
        assert abs(np.linalg.norm(P(A)@P(other),2)-abs(sin(delta/2)))<1.e-12
        if delta==pi: assert np.linalg.matrix_rank(np.vstack([A,other]))==31
    for t in (40,80,120,160):
        K=no_photon(B,t)@no_photon(A,t)
        eta=1-u(1/8,t)**2
        assert abs(1-np.linalg.norm(K,2)**2-eta)<1.e-12
        assert abs(1-max(u(sqrt(i)/8,t)**2 for i in range(1,17))-eta)<1.e-12
        print("Gamma*T, uniform first emission bound", t,eta)
    eta=1-u(1/8,120)**2
    assert eta>.8462 and eta*float(success)>.8275
    assert float(cap/mass)<.761
    # Lower bound for every b, including small b by factoring out the yield.
    assert eta*float(success)>float(cap/mass)
    # Check the alternative with three separate pulses. Omega_max=Gamma/2.
    pulse7=coupling(0,a=.5/sqrt(8/15),b=0.)
    plus,minus=[coupling(q,a=0.,b=1/sqrt(2)) for q in (1,-1)]
    C=no_photon(minus,120)@no_photon(plus,120)@no_photon(pulse7,120)
    x=min(.5*sqrt(15/64),1/(3*sqrt(2)))
    assert np.linalg.norm(C,2)**2<=u(x,120)**2+1.e-12
    print("Three separate pulses:",x,1-u(x,120)**2)
    return eta


def population_table(eta):
    print("P6..P9",list(map(float,(p6,p7,p8,p9))))
    print("Ideal trial, fixed cap, one circular setting cap, full recovery")
    print(*(float(p9+v) for v in (mass*success,cap,mass/2,mass)))
    print("b, fixed cap, switched lower after 1, 2, 4 pairs, infinite limit")
    for b in (1.,.95,.90,.80,.50):
        d=1-b*3/136
        h=b*float(success)/d
        assert abs(h+(1-b)/d-1)<1.e-12
        lower=[float(p9)+float(mass)*h*(1-(1-d*eta)**k) for k in (1,2,4)]
        fixed=float(p9)+h*float(cap)
        assert fixed<lower[0]
        print(b,fixed,*lower,float(p9)+h*float(mass))
    print("Bound on change after two finite waits",2*(exp(-20)+.5*exp(-10)))
    gamma=7.4e7
    print("Illustrative MHz, pulse and pair including waits (us):",
          gamma/2/pi/1e6,120/gamma*1e6,280/gamma*1e6)


def spectrum():
    def shift(j,f,A,B):
        k=f*(f+1)-j*(j+1)-3.75
        return A*k/2+B*(.75*k*(k+1)-3.75*j*(j+1))/(6*j*(2*j-1))
    def freq(f,g):
        return shift(6.5,g,685.7,915)-shift(7.5,f,673.753,1449.330)
    offsets={(f,g):freq(f,g) for f in range(6,10) for g in range(5,9) if abs(g-f)<=1}
    A={(f,g):transfer(15,13)[f-6][g-5] for f,g in offsets}
    print("F, G, MHz, angular absorption")
    for (f,g),d in offsets.items(): print(f,g,d,A[f,g])
    print("W (MHz), unwanted to desired ratios for each tone alone, cross and target")
    for W in (5,10,7.4e7/2/pi/1e6,20,50):
        def L(x): return 1/(1+4*(x/W)**2)
        def strength(f,tone,g):
            return float(A[f,g])*L(freq(f,g)-freq(tone,8))
        def off(f,tone):
            return sum(strength(f,tone,g) for j,g in offsets if j==f and g!=8)
        x=595/3
        ratios=[off(f,f)/float(A[f,8]) for f in (7,8)]
        cross=[(off(7,8)+strength(7,8,8))/(x*float(A[7,8])),
               x*(off(8,7)+strength(8,7,8))/float(A[8,8])]
        target=(x*strength(9,7,8)+strength(9,8,8))/float(A[8,8])
        print(W,*ratios,*cross,target)
    v=sqrt(1.380649e-23*.8/(159*1.66054e-27))
    sigma=v/433.84e-9
    print("Axial rms m/s, Doppler rms MHz, FWHM MHz, differential rms Hz",
          v,sigma/1.e6,sqrt(8*log(2))*sigma/1.e6,5.22439e9*v/299792458)
    print("Equal unit strength tail at 100 ms",.2787*exp(-1.25)+.1965*exp(-.337))


def rational_bounds():
    """Upper bound u(sqrt(j)/8,120)^2 by positive Taylor terms, exact rationals."""
    from math import isqrt, factorial
    def E(x):
        return sum(x**k/Q(factorial(k)) for k in range(21))
    def upper(j):
        if j==16: return Q(31**2)/E(Q(60))
        scale=10**8
        lo=Q(isqrt((16-j)*scale**2//16),scale)
        hi=lo+Q(1,scale)
        assert lo**2<=Q(16-j,16)<=hi**2
        return ((1+1/lo)/2)**2/E(60*(1-hi))
    eta=1-upper(1)
    avg=1-sum(upper(j) for j in range(1,17))/16
    assert eta>Q(8462,10000) and avg>Q(98879,100000)
    assert success*eta>Q(8275,10000)
    # For the two waits use more terms to get a tight exponential estimate.
    def S(x): return sum(Q(x**k,factorial(k)) for k in range(57))
    err=2/S(20)+1/S(10)
    assert err<Q(46,10**6)
    assert success*avg-err>Q(9669,10000)
    print("Certified eta, average, finite-wait depletion lower bounds:",
          float(eta),float(avg),float(success*avg-err))
    print("Comparison at 107 ms (two unit-strength last steps):")
    for d,g in ((462.08,16),(285.5,14)):
        z=.107*2.0261e-6*d**3/g
        print(d,z/(1+z))
    # For the separate pulses only the weakest allowed Rabi frequency matters.
    z=sqrt(1-4*(1/(3*sqrt(2)))**2)
    assert 1-((1+1/z)/2)**2*exp(-60*(1-z))>.9990


if __name__=="__main__":
    rational_bounds()
    for n in (1,2,3,7,8,9,11): cg_test(n)
    population_table(photon_probabilities())
    spectrum()
    print("All switching checks passed.")
