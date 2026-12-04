import numpy as np

class InterpolatorSuite:
    @staticmethod
    def nodes(n,kind):
        if kind=='Uniform': return np.linspace(0,24,n+1)
        return np.sort(12+12*np.cos((2*np.arange(n+1)+1)*np.pi/(2*(n+1))))
    @staticmethod
    def lagrange(x,y,t):
        t=np.asarray(t); p=np.zeros_like(t,dtype=float)
        for i in range(len(x)):
            basis=np.ones_like(t,dtype=float)
            for j in range(len(x)):
                if i!=j: basis*= (t-x[j])/(x[i]-x[j])
            p+=y[i]*basis
        return p
    @staticmethod
    def newton(x,y,t):
        c=y.copy().astype(float); n=len(x)
        for j in range(1,n):
            for i in range(n-1,j-1,-1): c[i]=(c[i]-c[i-1])/(x[i]-x[i-j])
        p=np.zeros_like(np.asarray(t),dtype=float)+c[-1]
        for i in range(n-2,-1,-1): p=c[i]+(t-x[i])*p
        return p
