"""Independent LP-vertex test of the endpoint identities and small certificate for the coupon perturbation."""
from fractions import Fraction as F
from math import comb,prod,factorial
from itertools import combinations,product
import csv
from pathlib import Path
from functools import lru_cache

@lru_cache(None)
def vertices(n,k):
    # brute force all k-subsets of [0,n-1] and test the sign at every grid point
    ans=[]
    for roots in combinations(range(n),k):
        a=[prod(x-i for i in roots) for x in range(n+1)]
        if min(a)>=0:ans.append((a[-1],a))
    return ans
@lru_cache(None)
def atom(n,k,p):
    x,y=p.numerator,p.denominator
    weights=[comb(n,i)*x**i*(y-x)**(n-i) for i in range(n+1)]
    return min(F(sum(a*b for a,b in zip(w,v)),d*y**n)
               for d,v in vertices(n,k) for w in [weights])
def run():
    rows=[];ratios=[]
    for n in range(1,15):
        for k in range(1,n+1):
            for p in (F(1,50),F(1,10),F(1,5),F(1,3),F(2,5),F(1,2),F(3,5),F(4,5),F(9,10),F(49,50)):
                z=atom(n,k,p);m=n;d=k
                if d%2:m-=1;d-=1
                while d and d>=2*(m-1)*p:
                    m-=2;d-=2
                assert z==p**(n-m)*atom(m,d,p)
                # the square bound before and after the reduction
                B=p**(n-m)/sum(comb(m,j)*((1-p)/p)**j for j in range(1+d//2))
                assert z<=B
                if d and d<2*m*(1-p):
                    # Check the sharper elementary lower bound (6) by squaring
                    # the nonnegative sides of 1-z/B <= (p+(1-p)z/B)R.
                    R2=F(d//2,m-d//2+1)/(p*(1-p))
                    assert (1-z/B)**2 <= (p+(1-p)*z/B)**2*R2
                ratios.append(z/B)
                rows.append([n,k,p,z,m,d,B,z/B])
    with Path(__file__).with_name('atom_checks.csv').open('w',newline='') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow('n k p maximum residual_n residual_k reduced_bound exact_ratio'.split())
        c.writerows(rows)
    print('Exact endpoint tests passed:',len(rows),'minimum grid ratio',min(ratios))

def coupon():
    # 4 coupons in one block with 6 ordered draws. Pair profiles 1,1,1,3
    # and 0,2,2,2. Histograms differ by (1,-3,3,-1).
    m=6;n=4
    stats=[0,0]
    def side(w):
        a=sorted(w.count(i) for i in range(n))
        return 0 if a==[1,1,1,3] else 1 if a==[0,2,2,2] else None
    words=list(product(range(n),repeat=m))
    for w in words:
        s=side(w)
        if s is not None:stats[s]+=1
    signed=[F(min(stats),stats[0]),-F(min(stats),stats[1])]
    for k in (0,1,2):
        for positions in combinations(range(m),k):
            sums={u:0 for u in product(range(n),repeat=k)}
            for w in words:
                s=side(w)
                if s is not None:sums[tuple(w[j] for j in positions)]+=signed[s]
            assert all(v==0 for v in sums.values())
    change=F(min(stats),len(words))
    print('Exact coupon perturbation passed: block sizes',stats,'completion increase',change)
if __name__=='__main__':run();coupon()

def check_four():
    from math import isqrt
    exact={}
    with Path(__file__).with_name('exceptional_bases.csv').open() as f:
        for r in csv.DictReader(f):
            if r['k']=='4':exact.setdefault(int(r['n']),set()).add(F(r['certified_p']))
    total=0
    for n in range(6,101):
        M=n-2
        found=set()
        for j in range(1,2*M):
            if j*j%M:continue
            v=1+2*j-j*j//M
            D=isqrt(v)
            if D*D!=v or D<3 or (j+1-D)%2:continue
            u=(j+1-D)//2
            if 1<=u and u+D<=M:found.add(F(j,2*M))
        assert exact.get(n,set())==found,(n,exact.get(n),found)
        total+=len(found)
    print('All order-four exceptions verified independently:',total,'in 95 sizes')

if __name__=='__main__':check_four()
