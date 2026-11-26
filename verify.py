"""Exact boundary counts, with a finite piecewise-affine stability certificate."""
from itertools import combinations
P=120
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mul(k,x): return tuple(k*a for a in x)
def run_lengths():
    for r in range(3):
        for stops in combinations(range(1,5),r):
            lengths=[b-a for a,b in zip((0,)+stops,stops+(5,))]
            if all(v>=2 for v in lengths[1:-1]): yield lengths
def models(s):
    n=(P,s,0)
    for L in run_lengths():
        k=len(L)
        if k==1: continue
        for index in range(2*k):
            fix=index//2
            F=mul(-1,n) if index%2==0 else add(n,(0,1-L[fix],0))
            C=add((0,-sum(a*(a-1)//2 for a in L),0),mul(-L[fix],F))
            free=[i for i in range(k) if i!=fix]; j=free[-1]; M=L[j]
            for r in range(M if k==3 else 1):
                y=[None]*k;y[fix]=F
                if k==3: y[free[0]]=(0,r,M)
                v=C if k==2 else add(C,mul(-L[free[0]],y[free[0]]))
                assert v[0]%M==0 and v[2]%M==0
                if v[1]%M: continue
                y[j]=tuple(a//M for a in v)
                cons=[]
                for i,x in enumerate(y):
                    cons+=[add(add(n,x),(0,-int(2*i<index),0)),
                           add(add(n,mul(-1,x)),(0,1-L[i]-int(2*i+1<index),0))]
                    if i: cons+=[add(add(y[i-1],mul(-1,x)),(0,L[i-1]-2,0))]
                lo=[];hi=[];req=[]
                if k==2: lo=[(0,0)];hi=[(0,0)]
                for a,b,c in cons: # a*t+b+c*z >=0
                    if c==0: req.append((a,b));continue
                    assert a%abs(c)==0
                    if c>0:lo.append((-a//c,-(b//c)))
                    else:hi.append((a//(-c),b//(-c)))
                assert lo and hi
                yield lo,hi,req

def value(model,t):
    lo,hi,req=model
    ev=lambda p:p[0]*t+p[1]
    if any(ev(p)<0 for p in req): return 0
    return max(0,min(map(ev,hi))-max(map(ev,lo))+1)

def threshold(model):
    lo,hi,req=model
    signs=req+[(a-c,b-d) for group in (lo,hi) for a,b in group for c,d in group]
    signs += [(a-c,b-d+1) for a,b in hi for c,d in lo]
    return 1+max((abs(b)//abs(a) for a,b in signs if a),default=0)

if __name__=='__main__':
    tables=[list(models(s)) for s in range(1,P+1)]
    T=max(1,max(threshold(m) for table in tables for m in table))
    D=[1,0,-1,-1,-1,1,1,1,0,-1]
    N=[0,2,12,13,10,2,-1,-3,0,2,1]
    counts=[0]
    end=P*(T+4)+len(D)
    for n in range(1,end+1):
        t,r=divmod(n-1,P)
        shell=int(n==2)+sum(value(m,t) for m in tables[r])
        counts.append(counts[-1]+shell)
    for n,a in enumerate(counts):
        b=sum(D[j]*counts[n-j] for j in range(min(n+1,len(D))))
        assert b==(N[n] if n<len(N) else 0),(n,b)
    print("P =",P,"stable from block",T,"exact numerator checked through n =",end)
