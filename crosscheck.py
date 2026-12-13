"""Independent power-basis test using a determinant with complete pivoting."""
import json
import math
import pathlib
import functools
from fractions import Fraction as F

unit = 10**17
base = 27096114593120612
left, right = base-1000000, base+1000000
cut = 60000000000000000
scale = 10**44
mesh = 10**95
delta = F('1e-13')
observations = {
    -3: (151617526189867930282,151617526189788855022,151617526189877287710),
    -2: (151617526189867930302,151617526189769274176,151617526189848344036),
}

def test(value,reason):
    if not value:
        raise ValueError(reason)

def argument():
    def arctangent(n):
        upper = sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(81))
        return upper-F(1,163*n**163), upper
    a,b = arctangent(2)
    u,v = arctangent(3)
    low,high = 4*(a+u)**2,4*(b+v)**2
    point = F(round(high*scale),scale)
    test(2<low<high<F('2.5')-delta and point-F('1e-41')<low and
         high<point+F('1e-41'),'argument')
    return point

origin = argument()

def remainder(order):
    X = F('2.5')
    t = F(1)
    mass = slope = 0
    for i in range(order):
        mass += t
        slope += i*t
        t *= X*F(1,(i+1)**2)
    test(X*100 < 2*(order+1)**2,'ratio')
    test(mass+t*F(100,98)<6 and slope+t*(order+1)*F(100,98)<10,'weights')
    test(max(2*X**(k+1)*F(1,(k+1)*math.factorial(k)**2) for k in range(7))<7,'factor')
    test(2*7*(7*36+2*6*10)<100000,'smoothness')
    error = {13:F('1e-12'),15:F('1e-15'),20:F('1e-25')}[order]
    test(168*t*F(100,98)+F('1e-36')+F(4*order*order, scale)<error,'series error')
    return error

eps = {k:remainder(k) for k in (13,15,20)}

@functools.lru_cache(None)
def polynomial(m,N,x):
    # Remove q to the common parity, expand both factors in powers of t.
    size = 2*N+abs(m)+1
    B = [[0]*size for _ in range(size)]
    for s in (-1,1):
        k = abs(m+s)
        columns = []
        weights = []
        w = F(1,math.factorial(k))
        for i in range(N):
            e = k//2+i
            columns.append([(-1)**(j//2)*math.comb(e,j//2)*(-s if j%2 else 1)
                            for j in range(2*e+2)])
            weights.append(w)
            w *= -x*F(1,(i+1)*(i+1+k))
        for i,f in enumerate(columns):
            row = [0]*size
            for j,g in enumerate(columns):
                c = round(F(s,2)*x**(k+1)*weights[i]*weights[j]*scale*F(1,k+i+j+1))
                for b,val in enumerate(g):
                    row[b] += c*val
            for a,v in enumerate(f):
                for b,r in enumerate(row):
                    B[a][b] += v*r
    test(max(sum(map(abs,r)) for r in B)<10**20*scale,'matrix norm')
    return B

def full_second(m):
    N = 13
    B = polynomial(m,N,origin)
    n = len(B)
    den = math.lcm(*range(1,2*n+3))
    p = (m+1)%2
    G = [[den//(i+j+1)-p*(den//(i+j+3)) for j in range(n)] for i in range(n)]
    def multiply(U,V):
        return [[sum(a*b for a,b in zip(row,col,strict=True)) for col in zip(*V)] for row in U]
    H = multiply(G,multiply(B,G))
    z = F('0.0008')-eps[13]
    test((z*scale).denominator==1,'shift')
    for i,row in enumerate(H):
        for j in range(n):
            row[j] = int(z*scale)*den*G[i][j]-row[j]
    old = 1
    changes = 0
    for i,r in enumerate(H):
        new = r[i]
        test(new!=0,'minor')
        changes += old*new<0
        for j in range(i+1,n):
            for k in range(j,n):
                H[j][k],rem = divmod(new*H[j][k]-r[j]*r[k],old)
                test(rem==0,'division')
        old = new
    test(changes<=1,'interlacing')

def detsign(matrix):
    sign = 1
    radius = 10**21
    # The remaining exact Schur complement lies within radius entrywise.
    while matrix:
        p,i,j = max((abs(v),a,b) for a,row in enumerate(matrix) for b,v in enumerate(row))
        test(p>2*radius,'determinant error')
        if i:
            matrix[0],matrix[i] = matrix[i],matrix[0]
            sign = -sign
        if j:
            for row in matrix:
                row[0],row[j] = row[j],row[0]
            sign = -sign
        row = matrix.pop(0)
        pivot = row.pop(0)
        if pivot<0:
            sign = -sign
        for a,lower in enumerate(matrix):
            v = lower.pop(0)
            matrix[a] = [w-v*t//pivot for w,t in zip(lower,row,strict=True)]
        radius = 10*radius+1
    return sign

def probe(m,d,target,greater,step=0):
    N = 20 if abs(d-base)<10**12 or step else 15
    limit = target+eps[N] if greater else target-eps[N]
    test(limit>F('0.00081') and (limit*mesh).denominator==1,'level')
    B = polynomial(m,N,origin+step)
    n = len(B)
    p = (m+1)%2
    moments = []
    for i in range(1,2*n+2):
        u = F(1,i)*(1-F(d,unit)**i)
        if p:
            u -= F(1,i+2)*(1-F(d,unit)**(i+2))
        moments.append(round(u*mesh))
    M = []
    for i,row in enumerate(B):
        line = [-sum(c*moments[j+k] for k,c in enumerate(row))//scale for j in range(n)]
        line[i] += int(limit*mesh)
        M.append(line)
    test(detsign(M)==(-1 if greater else 1),'lower bound' if greater else 'upper bound')

def neighborhood(table):
    bounds = {}
    for m,values in table.items():
        for j,v in enumerate(values):
            d = base+10000*(j==1)
            dx = delta if j==2 else 0
            probe(m,d,F(v-1,10**22),True,dx)
            probe(m,d,F(v+2,10**22),False,dx)
        test(F(values[0]-1,10**22)>F('0.015'),'isolation')
        for j in (1,2):
            slope = F(values[j]-values[0],10**9)
            slack = F(3,10**9)+2000000*(F('1e-11')+delta)
            bounds[m,j] = slope-slack,slope+slack
    test(100*(delta+F('1e-11'))<F('0.0001') and
         (2000000-1000)*13>20000*1000,'curvature')
    for m,j,l,r in [(-3,1,-791,-790),(-2,1,-987,-986),(-3,2,93,94),(-2,2,-197,-195)]:
        a,b = bounds[m,j]
        test(l<10000*a<10000*b<r,'gradient')
    ddlo,ddhi = bounds[-2,1]
    edlo,edhi = bounds[-3,1]
    xlo,xhi = bounds[-2,2]
    ylo,yhi = bounds[-3,2]
    test(F('0.410')*(edhi-ddlo)<F(2709,9626)*(ylo-xhi) and
         F(2710,9625)*(yhi-xlo)<F('0.421')*(edlo-ddhi),'curve slope')
    test(320*(ylo-xlo)<1000*ylo and 1000*yhi<326*(yhi-xhi),'rim fraction')
    gap = table[-2][0]-table[-3][0]
    test(3<gap<27 and F(gap+3,10**22)<F('0.0195')*F('2e-19'),'bracket')
    test(F('0.962590285321666655')**2+(F(base,unit)+F('2e-19'))**2<1
         <F('0.962590285321666656')**2+F(base,unit)**2,'aperture')
    test(151617526189867930000<table[-2][0]-201<table[-2][0]+2<151617526189867940000,'height')

def inspect(obj):
    for name in ('pairs','wide'):
        for a,b,w,z in obj[name]:
            test(all(type(u) is int for u in (a,b,w,z)) and 0<=a<b<=cut,'format')
            test(w in (-3,-2) and z>81*10**12,'separator')
            if name=='pairs':
                test(b<=left if w==-2 else a>=right,'side')
        seq = [(u,v) for u,v,_,_ in obj[name]]
        if name=='pairs':
            seq.append((left,right))
        seq.sort()
        test([0]+[b for a,b in seq]==[a for a,b in seq]+[cut],'coverage')
        for a,b,w,z in obj[name]:
            probe(w,b,F(z,unit),True)
            for m in range(-5,4):
                if m!=w and ((m in observations)==(name=='pairs')):
                    probe(m,a,F(z,unit),False)

def main():
    test(10*5**5*2000<24*6*120**2*2**5,'angular')
    for m in range(-5,4):
        full_second(m)
    neighborhood(observations)
    obj = json.loads(pathlib.Path(__file__).with_name('cover.json').read_bytes())
    inspect(obj)
    print('Power determinants PASS | sectors 9 | intervals',sum(len(obj[k]) for k in ('pairs','wide')),
          '| 6 local enclosures | unique switch and cusp')

if __name__=='__main__':
    main()
