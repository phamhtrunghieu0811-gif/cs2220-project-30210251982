import numpy as np

class TrussModel:
    # Provisional modified Warren geometry: confirm with instructor.
    E, A, P, Lc, EI = 2e11, .0045, 45000., 4., 1.8e8
    def __init__(self):
        self.nodes = np.array([(x,0.) for x in range(0,25,4)] + [(x,3.2) for x in (4,12,20)])
        self.members = [(i,i+1) for i in range(6)] + [(7,8),(8,9)] + [(i,j) for j, mid in [(7,1),(8,3),(9,5)] for i in (mid-1,mid,mid+1)]
        self.fixed = [0,1,13]  # left pin, right roller
        self.free = np.setdiff1d(np.arange(20),self.fixed)
        self.K = np.zeros((20,20)); self.F = np.zeros(20)
        self.F[1:14:2] = -self.P
        for i,j in self.members:
            d = self.nodes[j]-self.nodes[i]; L=np.linalg.norm(d); c,s=d/L
            v=np.array([-c,-s,c,s]); dof=[2*i,2*i+1,2*j,2*j+1]
            self.K[np.ix_(dof,dof)] += self.E*self.A/L*np.outer(v,v)
    def reduced(self):
        return self.K[np.ix_(self.free,self.free)],self.F[self.free]
    def recover(self,u):
        U=np.zeros(20); U[self.free]=u; R=self.K@U-self.F
        forces=[]
        for i,j in self.members:
            d=self.nodes[j]-self.nodes[i]; L=np.linalg.norm(d)
            forces.append(self.E*self.A/L*np.dot(d/L,U[2*j:2*j+2]-U[2*i:2*i+2]))
        return U,R,np.array(forces)
