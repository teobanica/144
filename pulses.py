"""Density-matrix calculation for the proposed equal-mixture control (Section 12).
Time is in 1/Gamma. The laser drives only the two selected hyperfine components.
All 32 addressed magnetic states and 17 excited states are retained.
The two removed populations are integrated separately. No trap parameters enter.
"""
import numpy as np
from math import sqrt,pi
from functools import lru_cache
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from sympy.physics.wigner import clebsch_gordan
from switch import coupling, u, success, transfer

size=49
eye=sp.eye(size,format="csr")
exc=sp.diags([0.]*32+[1.]*17,format="csr")
r=transfer(13,15)[-1]
zero=sp.csr_matrix((size,size))
kron=lambda a,b:sp.kron(a,b,format="csr")


def channels(f):
    """Recycling operators normalized to one total rate for a selected F."""
    C=[]
    start=0 if f==7 else 15
    for q in (-1,0,1):
        mtx=np.zeros((size,size))
        for m in range(-f,f+1):
            if abs(m+q)<=8:
                mtx[start+m+f,32+m+q+8]=float(clebsch_gordan(f,1,8,m,q,m+q))
        C.append(sp.csr_matrix(mtx))
    assert np.max(abs(sum(J.T@J for J in C)-exc))<1e-14
    return C


recycle=sum(float(r[f-6])*kron(J,J) for f in (7,8) for J in channels(f))
decay=-(kron(eye,exc)+kron(exc,eye))/2


@lru_cache(None)
def hamiltonian(sign,theta):
    if not sign: return zero
    C=sp.csr_matrix(coupling(sign,sqrt(15)/8,3/8,theta))
    return sp.bmat([[None,C.conj().T],[C,None]],format="csr")/2


def generator(sign,theta,b):
    H=hamiltonian(sign,theta)
    A=-1j*(kron(eye,H)-kron(H.T,eye))+decay+b*recycle
    # Vectorization stacks density matrix columns. Last two entries are sinks.
    emission=sp.csr_matrix(exc.toarray().reshape(1,-1,order="F"))
    return sp.bmat([[A,None],[sp.vstack([float(success)*b*emission,(1-b)*emission]),
                             sp.csr_matrix((2,2))]],format="csr")


def initial():
    return np.r_[np.diag([1/32]*32+[0.]*17).reshape(-1,order="F"),0.,0.].astype(complex)


def check(y,b):
    rho=y[:-2].reshape(size,size,order="F")
    assert np.max(abs(rho-rho.conj().T))<1.e-11
    assert np.linalg.eigvalsh(rho).min()>-1.e-11
    assert abs(np.trace(rho)+sum(y[-2:])-1)<1.e-10
    assert np.min(y[-2:].real)>-1.e-12
    assert abs((1-b)*y[-2]-float(success)*b*y[-1])<1.e-10
    return np.trace(rho[32:,32:]).real


def run(b,t=120.,gap=20.):
    wait=generator(0,0,b)
    def pulse(y,s,theta):
        wave=expm_multiply(t*generator(s,theta,b),y)
        check(wave,b)
        z=expm_multiply(gap*wait,wave)
        assert check(z,b)<np.exp(-gap)+1.e-12
        return z
    start=pulse(initial(),1,0.)
    eta=1-u(1/8,t)**2
    print("b, sign, phase/pi, D, P9, loss, upper, P7, P8")
    data={}
    for s,theta in ((1,0.),(-1,0.),(-1,pi/2),(-1,pi),(-1,.37*pi)):
        y=pulse(start,s,theta)
        upper=check(y,b)
        diag=y[:-2].reshape(size,size,order="F").diagonal().real
        p7,p8=diag[:15].sum(),diag[15:32].sum()
        D=1-p7-p8
        if s==-1:
            data[theta]=np.array([D,y[-2].real,y[-1].real,upper,p7,p8])
            if theta==0: assert D>.9669
        if s==1: assert D<=.5+1.e-10
        if s==-1 and theta==0:
            assert D>=(1-b*3/136)*eta-2*(np.exp(-gap)+.5*np.exp(-gap/2))
        if b==0 and s==-1 and theta==0:
            ideal=1-np.mean([u(sqrt(i)/8,t)**2 for i in range(1,17)])
            assert abs(D-ideal)<.000046
        print(b,s,theta/pi,*(round(float(x),9) for x in
               (D,y[-2].real,y[-1].real,upper,p7,p8)))


    for theta,z in data.items():
        prediction=(data[0.]+data[pi]+(data[0.]-data[pi])*np.cos(theta))/2
        assert np.max(abs(z-prediction))<1.e-10


if __name__=="__main__":
    for b in (0.,.5,.9,1.): run(b)
    print("All pulse checks passed.")
