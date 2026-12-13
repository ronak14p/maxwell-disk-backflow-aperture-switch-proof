"""Bessel features and directed symmetric elimination. Python 3.10+."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, comb, lcm
from pathlib import Path
import json

D = 10**17
A = 27096114593120612
W = 10**6
S = 10**40
L = 10**155
X = Q(5, 2)
Y = 10**22
h = Q(1, 10**13)
data = ((151617526189867930302, 151617526189867930282),
        (151617526189769274176, 151617526189788855022),
        (151617526189848344036, 151617526189877287710))

def require(test, why):
    if not test:
        raise ValueError(why)

def angle():
    def arc(n):
        low = sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(34))
        return low, low + Q(1, 69*n**69)
    a,b = arc(5)
    c,d = arc(239)
    lo,hi = (16*a-4*d)**2*Q(1,4), (16*b-4*c)**2*Q(1,4)
    x = Q(lo*S//1,S)
    require(2 < x <= lo < hi < x+Q(1,10**38) and hi+h<X, 'angle')
    return x

def error(n):
    a = [X**i * Q(1,factorial(i)**2) for i in range(n+1)]
    r = X * Q(1,(n+1)**2)
    tail = a[-1]*Q(1,1-r)
    require(sum(a[:-1])+tail<6 and
            sum(i*v for i,v in enumerate(a[:-1])) + tail*(n+r*Q(1,1-r))<10, 'series')
    require(all(2*X**(j+1)*Q(1,(j+1)*factorial(j)**2)<7 for j in range(7)), 'majorant')
    require(14*(7*36+12*10)<10**5, 'x derivative')
    e = Q(1,10**(14 if n==14 else 24))
    require(168*tail+Q(10**5,10**38)+Q(2*n*n,S)<e, 'truncation')
    return e

@lru_cache(None)
def coefficients(m,n,x):
    ans = []
    for s in (1,-1):
        k = abs(m+s)
        for i in range(n):
            row = []
            for j in range(n):
                p = k+i+j+1
                v = 2*s*(-1)**(i+j)*x**p*S
                row.append(v//(p*factorial(i)*factorial(j)*factorial(i+k)*factorial(j+k)))
            ans.append(row)
    require(max(map(abs,sum(ans,[])))<200*S, 'coefficient size')
    return ans

def gram(m,n,a):
    # Scale exact power moments to a common denominator before differencing.
    b = 4*n+17
    u = lcm(*range(1,b+1))
    den = D**b*u
    mom = [(D**k-a**k)*D**(b-k)*(u//k) for k in range(1,b+1)]
    values = {}
    for s,t in ((1,1),(1,-1),(-1,-1)):
        for k in range(2*n+6):
            v = sum((-1)**j*comb(k,j)*(mom[2*j]-(s+t)*mom[2*j+1]+s*t*mom[2*j+2])
                    for j in range(k+1))
            values[s,t,k] = values[t,s,k] = L*v//(4*den)
    ids = [(s,abs(m+s),i) for s in (1,-1) for i in range(n)]
    g = [[values[s,t,i+j+(p+q)//2] for t,q,j in ids] for s,p,i in ids]
    require(all(0<=v<=L for row in g for v in row),'moment range')
    return g

def dot(row,col):
    return sum(a*b for a,b in zip(row,col,strict=True))

def count(m,a,x,z,n,direction):
    # Upper triangle of L(zG-GCG). direction +1 bounds from above.
    require(0<z<1 and (z*S).denominator==1 and n<=19,'scale')
    g = gram(m,n,a)
    c = coefficients(m,n,x)
    cg = [[dot(row,col[start:start+n]) for col in g]
          for i,row in enumerate(c) for start in [(i//n)*n]]
    cols = list(zip(*cg))
    size = 2*n
    shift = int(z*S)*L
    mat = [[0]*i+[(shift*row[j]-dot(row,cols[j]))//(S*L)
                   for j in range(i,size)] for i,row in enumerate(g)]
    negative = 0
    for i,row in enumerate(mat):
        row[i] += direction*10**10
    for i,row in enumerate(mat):
        p = row[i]
        require(p!=0,'pivot')
        negative += p<0
        for j in range(i+1,size):
            target = mat[j]
            v = row[j]
            for k in range(j,size):
                target[k] -= v*row[k]//p
            target[j] += direction*(size-i)
    return negative

x0 = angle()
errors = {n:error(n) for n in (14,19)}

def compare(m,a,z,above,x=x0,precise=False):
    n = 19 if precise or abs(a-A)<10**11 else 14
    sign = 1 if above else -1
    inertia = count(m,a,x,z+sign*errors[n],n,sign)
    require((inertia>0)==above,'lower bound' if above else 'upper bound')

def local(table):
    for i,(a,x) in enumerate(((A,x0),(A+D//10**13,x0),(A,x0+h))):
        for j,m in enumerate((-2,-3)):
            k = table[i][j]
            compare(m,a,Q(k-1,Y),True,x,True)
            compare(m,a,Q(k+2,Y),False,x,True)
    require(min(table[0])-1>15*Y//1000,'isolation')
    require(0<table[0][0]-table[0][1]-3<table[0][0]-table[0][1]+3<30,'tie sign')
    # Error in each derivative includes the trip from the center to the strip edge.
    curvature = 2*10**6
    require(1000+2*100**2*Q(1000,13)<curvature and
            100*(Q(W,D)+h)<Q(1,10000),'gap')
    for i,limits in enumerate((((-987,-986),(-791,-790)),((-197,-195),(93,94))),1):
        for j,(lo,hi) in enumerate(limits):
            v = Q(table[i][j]-table[0][j],Y)*10**13
            e = Q(3*10**13,Y)+curvature*(Q(W,D)+h)
            require(Q(lo,10000)<v-e<v+e<Q(hi,10000),'slope')
    require(Q(410,1000)<Q(2709,9626)*Q(195+93,987-790)
            <Q(2710,9625)*Q(197+94,986-791)<Q(421,1000),'switch slope')
    require(Q(320,1000)<Q(93,93+197)<Q(94,94+195)<Q(326,1000),'rim')
    require(Q(30,Y)<Q(195,10000)*Q(2,10**19),'root width')
    d = Q(A,D)
    r = Q(962590285321666655,10**18)
    require(r*r<1-(d+Q(2,10**19))**2<1-d*d<(r+Q(1,10**18))**2,'NA')
    require(Q(15161752618986793,10**18)<Q(table[0][0]-1,Y)-Q(2,10**20)
            <Q(table[0][0]+2,Y)<Q(15161752618986794,10**18),'tie height')

def cover(obj):
    for key in ('wide','pairs'):
        a = 0
        for row in obj[key]:
            require(len(row)==4 and all(type(v) is int for v in row),'format')
            l,r,w,t = row
            if key=='pairs' and a==A-W:
                a = A+W
            require(a==l<r<=3*D//5,'coverage')
            require(w in (-3,-2) and 8*D//10000<t<D,'separator')
            if key=='pairs':
                require((w==-2 and r<=A-W) or (w==-3 and l>=A+W),'side')
                rivals = [-5-w]
            else:
                rivals = [-5,-4,-1,0,1,2,3]
            compare(w,r,Q(t,D),True)
            for m in rivals:
                compare(m,l,Q(t,D),False)
            a = r
        require(a==3*D//5,'end')

def main():
    require(10*X**5*Q(1,24*6*factorial(5)**2)<Q(1,2000),'angular tail')
    for m in (-2,-3):
        require(count(m,0,x0,Q(8,10000)-errors[14],14,-1)<=1,'second')
    local(data)
    obj = json.loads(Path(__file__).with_name('cover.json').read_text())
    cover(obj)
    print('Feature forms PASS | wide',len(obj['wide']),'| pairs',len(obj['pairs']),
          '| 6 local enclosures | unique switch and cusp')

if __name__=='__main__':
    main()
