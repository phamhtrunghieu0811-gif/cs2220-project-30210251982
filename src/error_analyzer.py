import numpy as np
class ErrorAnalyzer:
    @staticmethod
    def metrics(estimate,reference):
        e=np.asarray(estimate)-np.asarray(reference)
        return float(np.max(abs(e))),float(np.sqrt(np.mean(e**2)))
    @staticmethod
    def order(history,root):
        e=abs(np.array(history)-root)
        for a,b,c in reversed(list(zip(e,e[1:],e[2:]))):
            if min(a,b,c)>1e-12 and a>b>c and a<0.1 and abs(np.log(b/a))>1e-12:
                return np.log(c/b)/np.log(b/a)
        return np.nan
