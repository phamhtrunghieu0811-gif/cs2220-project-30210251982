import numpy as np
from numpy.polynomial import Polynomial as Poly

# Synthetic Runge-like asymmetric deflection, zero at ends. Not measured data.
# t=(x-12)/12, w=-0.02*(1+0.2*t)*(1/(1+25*t*t)-1/26)
N=-.02*Poly([1,.2])*Poly([25/26,0,-25/26]); D=Poly([1,0,25])
def exact(x,order=0):
    t=(np.asarray(x)-12)/12; p=N; q=D
    for _ in range(order): p,q=p.deriv()*q-p*q.deriv(),q*q
    return p(t)/q(t)/12**order

class DifferentiationAnalyzer:
    @staticmethod
    def fd(w,x,h,d,accuracy=2):
        # Explicit central finite-difference weights (offsets, coefficients, divisor).
        st={ (1,2):([-1,1],[-1,1],2), (1,4):([-2,-1,1,2],[1,-8,8,-1],12),
             (2,2):([-1,0,1],[1,-2,1],1), (2,4):([-2,-1,0,1,2],[-1,16,-30,16,-1],12),
             (3,2):([-2,-1,1,2],[-1,2,-2,1],2), (3,4):([-3,-2,-1,1,2,3],[1,-8,13,-13,8,-1],8)}
        k,c,den=st[d,accuracy]; return sum(a*w(x+j*h) for j,a in zip(k,c))/(den*h**d)
    @staticmethod
    def forward(w,x,h):
        return (w(x+h)-w(x))/h
    @staticmethod
    def taylor(x,center=12):
        from math import factorial
        return sum(exact(center,k)*(x-center)**k/factorial(k) for k in range(5))
