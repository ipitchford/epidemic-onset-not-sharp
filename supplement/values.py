"""Fixed-parameter limits in the proof, with exact rational bracketing."""
from fractions import Fraction as Q
from math import sqrt,log,ceil
from verify_connector import cuts,gap
def c(step, forward):
    p=step/(1+step)
    return p*cuts(0 if forward else 3,3 if forward else 0,step)
base=Q(2,1)/(c(Q(1),1)+c(Q(1),0))
def roots():
    for d in (1,0):
        lo,hi= (Q(99987,100000),Q(99988,100000)) if d else (Q(100012,100000),Q(100013,100000))
        assert base*c(lo,d)<1<base*c(hi,d)
        for _ in range(46):
            mid=(lo+hi)/2
            if base*c(mid,d)<1:lo=mid
            else:hi=mid
        print('r_L' if d else 'r_R', float(lo),float(hi))
def profile():
    u=(sqrt(5)-1)/2
    f=2-sqrt(2)
    z=1-f
    a=1-(1+z+z**2+z**3+z**4)/5
    b3,b4=1-u**3,1-u**4
    g=1-(1-b3*f/2)**2
    print('u, z, forward4, backward4, backward3, forward3',u,z,a,b4,b3,f)
    print('P(large), size, mean, single-seed mean',g,b4/2,g*b4/2,a*g*b4/4)
    print('base',base,'growth and decay',base*c(Q(1),1),base*c(Q(1),0))
    for r in (Q(99995,100000),Q(100005,100000)):
        assert base*c(r,1)>1>base*c(r,0)
    L=ceil(log(100)/log(float(c(Q(1),1)/c(Q(1),0))))
    ratio=c(Q(1),1)/c(Q(1),0)
    assert ratio**(L-1)<=100<ratio**L
    assert base**L>10**8371
    print('Length for 100-fold ratio:',L,'log10 base^length:',L*log(float(base),10))
if __name__=='__main__':
    roots()
    profile()
