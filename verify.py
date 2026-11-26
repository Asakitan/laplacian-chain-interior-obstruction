"""Direct exact check of the trial function on small complete layered chains."""
from fractions import Fraction
from itertools import product

def check(b, k):
    cells=[]
    for i,s in enumerate(b):
        cells.extend([i]*s)
    edges=[(u,v) for v in range(len(cells)) for u in range(v)
           if abs(cells[u]-cells[v]) == 1]
    l=sum(b[:k]); r=sum(b[k+1:])
    f=[r if i<k else -l if i>k else 0 for i in cells]
    assert sum(f)==0
    rayleigh=Fraction(sum((f[v]-f[u])**2 for u,v in edges),sum(a*a for a in f))
    predicted=(Fraction(r,l+r)*Fraction(b[k-1],l)+
               Fraction(l,l+r)*Fraction(b[k+1],r))
    assert rayleigh==predicted and 0<rayleigh<1
    return rayleigh

if __name__=="__main__":
    checks=0
    for d in (3,4,5):
        for b in product((1,2,3),repeat=d+1):
            for k in range(1,d):
                if b[k]==1:
                    check(b,k)
                    checks+=1
    print(f"{checks} marked chains checked by explicit graph edges; "
          f"example (2,1,3,2,1), cut 1: R={check((2,1,3,2,1),1)}.")
