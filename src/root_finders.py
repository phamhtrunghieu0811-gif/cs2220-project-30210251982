import numpy as np

class RootFinderSuite:
    @staticmethod
    def bisection(f,a,b,tol=1e-12):
        if f(a)*f(b)>0: raise ValueError('Invalid bracket')
        h=[]
        for _ in range(200):
            c=(a+b)/2; h.append(c)
            if abs(f(c))<tol and (b-a)/2<tol: break
            if f(a)*f(c)<=0: b=c
            else: a=c
        return c,h
    @staticmethod
    def secant(f,a,b,tol=1e-12):
        h=[a,b]
        for _ in range(200):
            den=f(b)-f(a)
            if den==0: break
            c=b-f(b)*(b-a)/den; h.append(c)
            if abs(c-b)<tol and abs(f(c))<tol: return c,h
            a,b=b,c
        return b,h
    @staticmethod
    def newton(f,df,x,tol=1e-12):
        h=[x]
        for _ in range(200):
            if abs(df(x))<1e-15: break
            y=x-f(x)/df(x); h.append(y)
            if abs(y-x)<tol and abs(f(y))<tol: return y,h
            x=y
        return x,h
    @staticmethod
    def fixed_point(phi,x,tol=1e-12):
        h=[x]
        for _ in range(200):
            y=phi(x); h.append(y)
            if abs(y-x)<tol: return y,h
            x=y
        return x,h

def f(z): return np.tan(z)-z
def df(z): return np.tan(z)**2
def g(z): return np.sin(z)-z*np.cos(z)
def dg(z): return z*np.sin(z)
