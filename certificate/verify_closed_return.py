from fractions import Fraction
from math import comb, factorial
from collections import defaultdict
import argparse

def q(h,j):
    if j==0:return Fraction(1)
    s=h//2
    if j>s:return Fraction(0)
    return Fraction(3*(h+1),4*(h-1))*Fraction(2**j,j+1)*Fraction(comb(s,j),comb(2*s+1,j))

def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0

def f(N,L,h,j):
    return Fraction(sum(choose(L,a)*choose(N-L,h-a) for a in range(h-j,h+1)),comb(N,h))

def w(N,L,h):
    return sum((q(h,j)*choose(L,h-j)*choose(N-L,j) for j in range(h//2+1)),Fraction())/comb(N,h)

def verify(max_h):
    C={(0,0):1}
    for h in range(1,max_h+1):
        D=defaultdict(int)
        for (p,j),v in C.items():
            for positive in (0,1):
                pp=p+positive
                D[pp,j+(2*pp==h)]+=v
        C=D
        if h<3:continue
        pi=[Fraction() for _ in range(h//2+1)]
        total_triples=comb(h-1,2)
        for (p,j),count in C.items():
            d=abs(2*p-h)
            count_closed=Fraction(2**j*(d+j)*choose(h-j,min(p,h-p)-j),h-j)
            assert count==count_closed,(h,p,j,count,count_closed)
            multiplicity=total_triples if p in (0,h) else 3*(h-2)
            pi[j]+=Fraction(multiplicity*count,8*total_triples*comb(h,p))
        assert sum(pi)==1
        for j in range(h//2+1):
            assert pi[j]==q(h,j)-q(h,j+1),(h,j,pi[j],q(h,j)-q(h,j+1))
        for j in range(1,h//2+1):
            s=h//2
            direct=sum((Fraction(2**j*j*factorial(2*a-j-1)*factorial(a),factorial(a-j)*factorial(2*a+1)) for a in range(j,s+1)),Fraction())
            auxiliary=Fraction(2**j,j+1)*Fraction(comb(s,j),comb(2*s+1,j))
            assert direct==auxiliary
        if h<=16:
            for N in range(h,2*h+1):
                for L in range(N+1):
                    old=sum((pi[j]*f(N,L,h,j) for j in range(h//2+1)),Fraction())
                    assert old==w(N,L,h),(N,L,h,old,w(N,L,h))
    print(f'Exact checks passed through h={max_h}: DP, closed counts, tail formula, telescoping.')
    print('Placement reordering identity checked for h=3..16, N=h..2h, and every L.')
    print('Correct h=4 maximum-return probability:',q(4,2))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--max-h',type=int,default=160)
    args=parser.parse_args()
    verify(args.max_h)
