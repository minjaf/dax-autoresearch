"""Illustration for independent groups. Not a paired or clustered design."""
from scipy.stats import nct, t

def n_for_effect(d, alpha=.05, desired=.8):
    for n in range(3,1000):
        df=2*n-2
        z=t.isf(alpha/2,df)
        nc=d*(n/2)**.5
        power=nct.sf(z,df,nc)+nct.cdf(-z,df,nc)
        if power>=desired:
            return n,power
    raise ValueError('increase bound')

if __name__=='__main__':
    for effect in (1.,.8,.6):
        print(effect,n_for_effect(effect))
