"""Enclose worst-case absolute pair gap and worst-case mean absolute gap.

Run all_rates.py first. All inputs are exact polynomial coefficients.
Every distinct nonzero absolute gap and the weighted mean have exactly
one positive critical point, certified by Descartes' rule of signs.
"""
import csv
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent


def add(a,b):
    c = [0]*max(len(a),len(b))
    for p in (a,b):
        for j,x in enumerate(p):
            c[j] += x
    return c


def times(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


def derivative(a):
    return [i*x for i,x in enumerate(a)][1:]


def at(a,r):
    y = 0
    for x in reversed(a):
        y = y*r+x
    return y


def denominator_ratio(n,m):
    out = [1]
    for d in range(1,m):
        for _ in range((m-1) - (n-1 if d<n else 0)):
            out = times(out,[1,d])
    return out


def certify(p,q):
    assert min(p)>=0 and min(q)>=0 and any(p)
    derivative_num = add(times(derivative(p),q),[-x for x in times(p,derivative(q))])
    signs = [x>0 for x in derivative_num if x]
    assert signs[0] and not signs[-1] and sum(x!=y for x,y in zip(signs,signs[1:]))==1
    left, right = Q(0), Q(1)
    while at(derivative_num,right)>0:
        right *= 2
    for _ in range(64):
        mid = (left+right)/2
        if at(derivative_num,mid)>0:
            left = mid
        else:
            right = mid
    low = at(p,left)/at(q,right)
    high = at(p,right)/at(q,left)
    return left,right,low,high


def outward(a,upper=False,places=12):
    factor = 10**places
    x = -((-a*factor)//1) if upper else (a*factor)//1
    return f'{x//factor}.{x%factor:0{places}d}'


def main():
    with (HERE/'all_rates.csv').open() as f:
        rows = list(csv.DictReader(f))
    m = max(int(row['n']) for row in rows)
    q = denominator_ratio(1,m)
    total = [0]
    population = 0
    groups = {}
    for row in rows:
        weight = int(row['count'])
        population += weight
        sign = int(row['sign'])
        if sign==0:
            continue
        n = int(row['n'])
        coefficients = [sign*int(row['coeff_'+str(i)]) for i in range((n-1)**2+1)]
        assert min(coefficients)>=0
        p = times(coefficients,denominator_ratio(n,m))
        total = add(total,[weight*x for x in p])
        groups.setdefault(tuple(p),[]).append(row)
    bounds = [(certify(p,q),records) for p,records in groups.items()]
    bounds.sort(key=lambda case:case[0][2], reverse=True)
    assert bounds[0][0][2]>max(b[3] for b,_ in bounds[1:])
    print('Distinct nonzero absolute gap functions:',len(bounds))
    print('Largest absolute gap at pairs (n, upper, i, j):')
    for row in bounds[0][1]:
        print(row['n'],row['upper'],row['i'],row['j'])
    for name,bracket in [('maximum absolute pair gap',bounds[0][0]),
                         ('maximum mean absolute gap',certify(total,[population*x for x in q]))]:
        a,b,c,d=bracket
        print(name,'rate in',outward(a),outward(b,True),
              'value in',outward(c),outward(d,True))


if __name__=='__main__':
    main()
