import numpy as np

class LinearSolverSuite:
    @staticmethod
    def gaussian(A,b):
        A=A.copy().astype(float); b=b.copy().astype(float); n=len(b)
        for k in range(n):
            p=k+np.argmax(abs(A[k:,k])); A[[k,p]]=A[[p,k]]; b[[k,p]]=b[[p,k]]
            if abs(A[k,k])<1e-15: raise ValueError('Singular matrix')
            for i in range(k+1,n):
                m=A[i,k]/A[k,k]; A[i,k:]-=m*A[k,k:]; b[i]-=m*b[k]
        x=np.zeros(n)
        for i in range(n-1,-1,-1): x[i]=(b[i]-A[i,i+1:]@x[i+1:])/A[i,i]
        return x
    @staticmethod
    def lu(A,b):
        U=A.copy().astype(float); n=len(b); L=np.eye(n); P=np.eye(n)
        for k in range(n):
            p=k+np.argmax(abs(U[k:,k])); U[[k,p]]=U[[p,k]]; P[[k,p]]=P[[p,k]]; L[[k,p],:k]=L[[p,k],:k]
            if abs(U[k,k])<1e-15: raise ValueError('Singular matrix')
            for i in range(k+1,n):
                L[i,k]=U[i,k]/U[k,k]; U[i,k:]-=L[i,k]*U[k,k:]
        y=np.zeros(n); x=np.zeros(n); pb=P@b
        for i in range(n): y[i]=pb[i]-L[i,:i]@y[:i]
        for i in range(n-1,-1,-1): x[i]=(y[i]-U[i,i+1:]@x[i+1:])/U[i,i]
        return x
    @staticmethod
    def iterative(A,b,method='Jacobi',omega=1.0,tol=1e-12,max_iter=20000):
        x=np.zeros(len(b)); hist=[]; scale=np.linalg.norm(b)
        for k in range(max_iter):
            old=x.copy()
            if method=='Jacobi': x=(b-(A-np.diag(np.diag(A)))@old)/np.diag(A)
            else:
                for i in range(len(b)):
                    q=(b[i]-A[i,:i]@x[:i]-A[i,i+1:]@old[i+1:])/A[i,i]
                    x[i]=(1-omega)*old[i]+omega*q
            r=np.linalg.norm(A@x-b)/scale; hist.append(r)
            if r<tol or not np.isfinite(r) or r>1e8: break
        return x,np.array(hist),bool(hist[-1]<tol)
