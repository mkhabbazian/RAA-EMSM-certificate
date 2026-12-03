"""Rigorous fixed-point evaluation of the simplified finite core.

All inputs and intermediate arithmetic are integers or Fractions. Positive
probabilities are rounded upward to multiples of 2**-512; no floating point
is used to certify an upper bound. Decimal values are display-only and are
checked against the underlying rational before being reported.
"""
from fractions import Fraction as F
from math import comb
from decimal import Decimal,localcontext,ROUND_CEILING
from pathlib import Path
import json,time

H=160
PRECISION=512
UNIT=1<<PRECISION
ENVELOPE=F(5,8)

def ceildiv(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b

def binoms(a,H):
    out=[1]
    for j in range(1,H+1):
        numerator = out[-1]*(a-j+1)
        quotient, remainder = divmod(numerator,j)
        assert remainder == 0
        out.append(quotient)
    return out

def return_tail(h,j):
    if j==0:
        return F(1)
    s=h//2
    return F(3*(h+1)*2**j*comb(s,j),4*(h-1)*(j+1)*comb(2*s+1,j))

Q={h:[return_tail(h,j) for j in range(h//2+1)] for h in range(3,H+1)}
T={s:5*F(comb(H,s-1))*ENVELOPE**(H+1) for s in range(1,33)}
assert all(ENVELOPE*F(H+1,H-s+2)<F(4,5) for s in T)

def decimal_cap(v, places=40):
    with localcontext() as ctx:
        ctx.prec=110
        d=Decimal(v.numerator)/Decimal(v.denominator)
        cap=d.quantize(Decimal(1).scaleb(-places),rounding=ROUND_CEILING)
    assert v<=F(str(cap))
    return str(cap)

def finite_core(r,n,ds):
    assert r in (3,4)
    delta=F(ds)
    assert 0<delta<=F(3,40)
    N=r*n
    L=int(delta*N)
    assert H <= L and H <= N-L
    cn,cl,cr=(binoms(a,H) for a in (N,L,N-L))
    nminus={h:binoms(N-h,16) for h in range(1,H+1)}
    S={}
    W={}
    for h in range(1,H+1):
        acc=S_num=0
        for j in range(h//2+1):
            acc+=cl[h-j]*cr[j]
            S_num+=comb(h-j,j)*acc
        S[h]=ceildiv(S_num*UNIT,cn[h])
        if r==3 and h>=3:
            # W_h = sum_j Q_h(j) Pr[X=h-j]. Each summand rounded upward.
            W[h]=sum(ceildiv(q.numerator*cl[h-j]*cr[j]*UNIT,
                             q.denominator*cn[h])
                     for j,q in enumerate(Q[h]))

    parts={}
    parts['w1']=F(n,cn[r])*(delta/(1-delta))**r

    def general(w,ks):
        m=r*w
        common=F(comb(n,w),cn[m])
        finite_numerator=0
        tail=F(0)
        for h in range(1,H+1):
            placement=sum(comb(m-k,k)*comb(h-1,m-k-1)*nminus[h][k]
                          for k in ks if h>=m-k)
            finite_numerator+=placement*S[h]
        for k in ks:
            tail+=comb(m-k,k)*comb(N-m+k,k)*T[m-k]
        return common*F(finite_numerator,UNIT),common*tail

    if r==3:
        finite,tail=general(2,range(3))
        parts['w2_minor_finite']=finite
        parts['w2_minor_tail']=tail
        common=F(2*comb(n,2),5*cn[6])
        num=sum(comb(h-1,2)*comb(N-h,3)*W[h] for h in range(3,H+1))
        parts['w2_three_finite']=common*F(num,UNIT)
        parts['w2_three_tail']=common*comb(N-3,3)*T[3]

    for w in range(3 if r==3 else 2,9):
        finite,tail=general(w,range(r*w//2+1))
        parts[f'w{w}_finite']=finite
        parts[f'w{w}_tail']=tail

    total=sum(parts.values(),F(0))
    assert total<F(1,2**21)
    medium=F(1,2**(34 if r==3 else 83))
    # Existing entropy lemma gives K=(N+1)^7 exp(-(7/50)r*512).
    # Since exp(1)>2, this rational quantity is an upper bound on K.
    high=F((N+1)**7,2**((7*r*512)//50))
    complete=total+medium+high
    assert complete<F(1,2**21)
    return {'r':r,'n':n,'delta':str(delta),'L':L,
            'parts':{k:decimal_cap(v) for k,v in parts.items()},
            'finite_core_upper':decimal_cap(total),
            'medium_9_to_511_upper':decimal_cap(medium),
            'high_512_up_upper':decimal_cap(high),
            'complete_upper':decimal_cap(complete),
            'status':'exact rational upper-bound comparisons; reproduce.py separately verifies the medium caps and entropy certificate'}

def main():
    start=time.time()
    results=[]
    for e in range(15,24):
        improved='.054' if e==15 else '.0725' if e==16 else '.075'
        for r,d in ((3,'.05'),(3,improved),(4,'.05')):
            rec=finite_core(r,2**e,d)
            results.append(rec)
            print(r,e,d,rec['finite_core_upper'],rec['complete_upper'],flush=True)
    path=Path(__file__).with_name('results.json')
    path.write_text(json.dumps({'H':H,'fixed_point_precision':PRECISION,
                               'envelope':str(ENVELOPE),
                               'tail_rule':'5*binom(160,s-1)*(5/8)^161 for 1<=s<=32',
                               'results':results},indent=2))
    print('Wrote',path,'seconds',time.time()-start,flush=True)

if __name__=='__main__':
    main()
