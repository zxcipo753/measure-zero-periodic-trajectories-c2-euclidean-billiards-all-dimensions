"""Exact finite examples for the contact reduction and its applications."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random

rng = Random(733119)
def check(ok, context):
    if not ok:
        raise AssertionError(context)

def add(x, y):
    return tuple(a+b for a,b in zip(x,y))

def scale(c, x):
    return tuple(c*a for a in x)

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def omega(x, y):
    n = len(x)//2
    return dot(x[:n], y[n:]) - dot(y[:n], x[n:])

def basis(m, i):
    return tuple(int(j == i) for j in range(m))

def linear(cols, v):
    return tuple(dot(row, v) for row in zip(*cols))

def random_vec(n):
    return tuple(rng.randrange(-5, 6) for _ in range(n))

def random_matrix(n):
    return tuple(random_vec(n) for _ in range(n))

def sym(n):
    a = random_matrix(n)
    return tuple(add(x,y) for x,y in zip(a, zip(*a)))

def mat(a, v):
    return tuple(dot(row,v) for row in a)

def transpose(a):
    return tuple(zip(*a))

def compose(a,b):
    return tuple(tuple(dot(row,col) for col in zip(*b)) for row in a)

def madd(a,b):
    return tuple(add(row,col) for row,col in zip(a,b))

def flights_and_pencils():
    # F(-b) diag(I,I) K(M) F(a), in feet independent of the marks.
    # An extra infinitesimal free shear R is inserted *after* K.
    # The image of u(t) remains a pencil for scalar R, with b(t)
    # determined from the input rate minus the extra shear.
    runs = 0
    for m in range(2,9):
        for _ in range(30):
            a,b,da,r = random_vec(4)
            if r == 0:
                r = 3
            k = sym(m)
            h = add(scale(10,basis(m,0)), random_vec(m))
            dh = random_vec(m)
            def flight(z, d):
                return add(z[:m],scale(d,z[m:])) + z[m:]
            def kick(z):
                return z[:m] + add(z[m:],mat(k,z[:m]))
            def J(z):
                return flight(kick(flight(z,a)),-b)
            def dJ(z):
                y = kick(flight(z,a))
                return scale(r,y[m:]) + (0,)*m
            x,y=random_vec(2*m), random_vec(2*m)
            check(omega(J(x),J(y)) == omega(x,y), 'symplectic')
            check(omega(dJ(x),J(y))+omega(J(x),dJ(y)) == 0,'linearized')
            u = scale(-a,h)+h
            out=J(u)
            check(out == scale(-b,h)+h,'pencil')
            du=add(scale(-da,h),scale(-a,dh))+dh
            dout=add(J(du),dJ(u))
            hp=out[m:]
            dhp=dout[m:]
            db=da-r
            check(dout[:m] == add(scale(-db,hp),scale(-b,dhp)), 'moving endpoint')
            defect=omega(dJ(u),out)
            check(defect != 0 and -db*dot(hp,hp)==defect-da*dot(h,h),'WJ sign')
            runs += 1
    return runs

def rank_patterns():
    runs = 0
    totals = []
    expected = {6: (1, 33, 239, 231), 7: (1, 14, 56, 56, 1)}
    for q in (6,7):
        histogram = [0] * q
        pairs=[p for p in combinations(range(q),2) if p[1]-p[0] not in (1,q-1)]
        def pair(a,b):
            return tuple(sorted((a%q,b%q)))
        twos={pair(a,a+2) for a in range(q)}
        threes={pair(a,a+3) for a in range(q)}
        def greedy(bad,cut):
            kept,skip=[],{}
            for t in range(q):
                b=(t+cut)%q
                hits=tuple(i for i in kept if pair(i,b) in bad)
                if hits:
                    skip[b]=hits
                else:
                    kept.append(b)
            return kept,skip
        escape=0
        for vals in product((0,1),repeat=len(pairs)):
            bad={p for p,v in zip(pairs,vals) if v}
            omit=min(len(greedy(bad,c)[1]) for c in range(q))
            if q==6 and not twos.issubset(bad):
                histogram[omit] += 1
                check(omit<=3, 'period six cut')
            if q==7 and not (twos & bad):
                histogram[omit] += 1
                check((omit>3)==(bad==threes), 'seven exceptional pattern')
                if omit>3:
                    check(greedy(bad,0)==([0,1,2],{3:(0,),4:(0,1),5:(1,2),6:(2,)}),'partners')
                    escape+=1
            runs+=1
        bins = expected[q]
        check(tuple(histogram) == bins + (0,) * (q - len(bins)),
              'minimum omissions over all cuts, period %d' % q)
        totals.append(escape)
    check(totals==[0,1], 'unique exceptional case with full two-flight pairs')
    check(runs == 16896, 'total masks enumerated')
    return runs

def order_checks():
    # e[r] is the bit immediately before B. Older bit values at
    # later retained positions are arbitrary, testing a superset.
    for a,b,rp,rr in product((-1,0,1),repeat=4):
        if a*rp==b*rr:
            check(-a*b*rp==-b*b*rr,'projection weight')
            if a==0 and b!=0:
                check(rr==0,'one-sided orthogonality')
    count=0
    for n in range(2,6):
        ps=list(combinations(range(n),2))
        for t in product((0,1),repeat=n+len(ps)):
            e=t[:n]
            old=dict(zip(ps,t[n:]))
            def chi(i,a):
                return e[a]-(old[a,i] if a<i else 0) if a!=i else 0
            for i in range(n):
                for r in range(i):
                    if chi(i,r)*chi(r,i):
                        check(e[i]==1 and all(chi(a,i)==1 for a in range(i)),'last crossing')
                        count+=1
    check(count == 83506, 'crossing incidences')
    return count

def tensor_models():
    # Abstract reciprocal commutator tensors on a symplectic vector
    # space. These test the identities locally, not their realization
    # as billiard orbits. Independent blocks give arbitrary multiplicity.
    runs = 0
    for rank in (1,2,3,4):
        m=6*rank
        def q(r,a):
            return basis(2*m,6*r+a)
        def k(r,a):
            return basis(2*m,m+6*r+a)
        for _ in range(12):
            weights=[rng.randrange(1,5) for _ in range(rank)]
            p=linear([k(r,1) for r in range(rank)],weights)
            v=linear([q(r,0) for r in range(rank)],weights)
            Y=random_vec(2*m)
            Y=add(Y,scale(10,q(0,2)))
            projection=0
            outside=0
            term_values=[]
            for j,h in enumerate((1,-2,1)):
                # chi(i,j) can have either sign. chi(j,i)=1.
                sig=rng.choice((-1,1))
                tv=(0,)*(2*m)
                kv=(0,)*(2*m)
                for r in range(rank):
                    w=add(q(r,1),q(r,j+3))
                    l=scale(sig,add(k(r,0),scale(j-1,k(r,2))))
                    check(sig*omega(p,w)==omega(l,v),'reciprocity')
                    check(omega(l,w)==0 and omega(l,p)==0,'pencil annihilator')
                    def alt(x,y):
                        return h*(omega(w,x)*omega(l,y)-omega(w,y)*omega(l,x))
                    x,y,z=[random_vec(2*m) for _ in range(3)]
                    for u in (w,l):
                        cyclic=sum(alt(a,b)*omega(u,c) for a,b,c in ((x,y,z),(y,z,x),(z,x,y)))
                        check(cyclic==0,'cyclic tensor')
                    tv=add(tv,scale(alt(Y,p),w))
                    kv=add(kv,scale(alt(p,v),l))
                term=sig*omega(tv,p)
                check(term==omega(kv,Y),'transported contraction')
                term_values.append(term)
                projection+=term
                outside+=omega(kv,Y)
            check(projection==outside==0,'projected shape cancellation')
            if any(term_values):
                runs+=1
    check(runs>=40,'nonzero individual summands must occur')
    return runs

def shape_checks():
    # At a fixed base fiber the actual shape S is fixed. Its field
    # representative S0 + h S1 need not have zero extended derivative.
    # Test a vector in the kernel of the varying part.
    runs=0
    for m in range(4,9):
        for _ in range(28):
            S0=sym(m)
            U=random_vec(2)
            U=(U[0]+6,U[1])+(0,)*(m-2)
            S1=tuple(scale(u,U) for u in U)
            dx=F(rng.randrange(1,10),rng.randrange(1,10))
            deriv=tuple(scale(dx,row) for row in S1)
            c=random_vec(m-2)
            y=(0,0)+c
            check(any(any(row) for row in deriv),'nonzero ambient shape error')
            check(not any(mat(deriv,y)),'zero projected derivative')
            # Skew coefficients in the polynomial used for (14).
            P0=random_matrix(m)
            Ms=[random_matrix(m) for _ in range(3)]
            Ns=[compose(S0,M) for M in Ms]
            for r,t in combinations(range(len(Ms)),2):
                A=madd(compose(transpose(Ms[r]),Ns[t]),compose(transpose(Ms[t]),Ns[r]))
                check(A==transpose(A),'quadratic skew cancellation')
            # Rank-one nonzero column in K, row in U with K intersect U=0.
            # This would violate the remaining symmetry.
            k,v=basis(m,0),basis(m,1)
            A=tuple(scale(x,v) for x in k)
            check(A!=transpose(A),'disjoint row and column')
            runs+=1
    return runs

def switch_check():
    def check_multiplier(h, hp, t):
        check(h > 0 and hp == t**4*h, 'cosine scaling')
        for e in (0,1):
            z = (1-2*e)*t**3*h/hp
            check(e+t*z == 1-e, 'bit flip')
        return 2

    runs=0
    for m in (2,3,5,7):
        for _ in range(64):
            a=random_vec(m)
            a=add(a,scale(6,basis(m,0)))
            x=scale(F(1,20),random_vec(m))
            c2=1-dot(x,x)
            t=F(rng.randrange(1,9),rng.randrange(1,10))
            b=scale(t,a)
            xb=t*t*dot(a,x)
            h=dot(a,a)*c2+dot(a,x)**2
            hp=dot(b,b)*t*t*c2+xb**2
            check(c2>0, 'positive initial cosine square')
            runs += check_multiplier(h, hp, t)

    # Nonparallel a and b_0 with both tangential components specified.
    # Compute the terminal cosine and scalar product directly from y.
    t = F(3,5)
    a, b0 = (1,0), (0,t)
    x, y = (F(3,5),0), (F(4,5),F(9,25))
    ci2, cb2 = 1-dot(x,x), 1-dot(y,y)
    check(a[0]*b0[1] != a[1]*b0[0], 'nonparallel switch')
    check(cb2 == t*t*ci2 > 0, 'terminal cosine square')
    check(dot(b0,y) == t*t*dot(a,x) and dot(b0,b0) == t*t*dot(a,a),
          'switch scalar identities')
    h = ci2*dot(a,a) + dot(a,x)**2
    hp = cb2*dot(b0,b0) + dot(b0,y)**2
    runs += check_multiplier(h, hp, t)
    return runs

def two_det(u,v):
    return u[0]*v[1]-u[1]*v[0]

def prod(items):
    ans=1
    for item in items:
        ans*=item
    return ans

def odd_twist():
    # All rows have one common omitted factor sqrt(L) per channel.
    # Products of two rows and scalar recurrence coefficients are rational.
    runs=0
    for n in range(5,32,2):
        s=n//2
        edges={k*s%n:k%2 if k<n-1 else 2 for k in range(n)}
        for m in (3,4,6,8):
            rows=[]
            for j in range(m):
                sign=-1 if j==0 else 1
                x=list(range(n))
                for i,color in edges.items():
                    if j==color:
                        x[(i+s)%n]=i
                d=[x[(i+1)%n]-x[i] for i in range(n)]
                if n==7 and j<3:
                    check(prod(d)==(720,6,6)[j],'displayed seven labels')
                if prod(d)*sign<0:
                    d=[-t for t in d]
                    x=[-t for t in x]
                L=abs(F(prod(d[1::2]),prod(d[::2])))
                c=[F(1)]
                for a in d:
                    c.append(1/(L*c[-1]*a))
                check(c[n]==sign,'twisted scale')
                y=[(a,a*t) for a,t in zip(c,x)]
                def row(i):
                    return scale(sign**((i//n)%2),y[i%n])
                identity=((1,0),(0,1))
                advance=identity
                for i in range(1,n+1):
                    a,b,f=row(i-1),row(i),row(i+1)
                    check(L*two_det(a,b)==L*two_det(b,f)==1,'oriented area')
                    mu=(a[0]+f[0])/b[0]
                    check(add(a,f)==scale(mu,b),'Jacobi recurrence')
                    advance=compose(((0,1),(-1,mu)),advance)
                check(advance==((sign,0),(0,sign)),'monodromy before frame correction')
                rows.append(y)
            for a,b in combinations(range(n),2):
                loss=sum(two_det(y[a],y[b])==0 for y in rows)
                check(loss==int(b-a in (s,s+1)),'pair loss')
            runs+=1
    return runs

def determinant_signs():
    runs=0
    # Independence under arbitrary basis orientations and repeated diagonal
    # factors of the triangular pairing in (D1).
    for n in range(5,20,2):
        s=n//2
        for _ in range(45):
            choices=[rng.choice((-1,1)) for _ in range(n)]
            change=[rng.choice((-1,1)) for _ in range(n)]
            dual=prod(change[i]*choices[i]*choices[i-s]*change[(i+1)%n] for i in range(n))
            optical=prod(change[i]*change[(i+1)%n]*(-1 if i==n-1 else 1) for i in range(n))
            check(dual==1 and optical==-1,'determinant obstruction')
            check(all((i-s)%n==(i+1+s)%n for i in range(n)),'common Lagrangian')
            runs+=1
    return runs

def isotropic_series():
    # A finite analogue of the lifting in Appendix E, not a genericity
    # argument. Work mod 101 and t^6 with 10^2 = -1. Intersect
    # (s,(10+t)s,z0) with the graph z=x^2+y.
    mod,deg=101,6
    def const(c):
        return (c%mod,)+(0,)*(deg-1)
    def plus(*arr):
        return tuple(sum(row)%mod for row in zip(*arr))
    def times(a,b):
        return tuple(sum(a[k]*b[j-k] for k in range(j+1))%mod for j in range(deg))
    def mul(c,a):
        return tuple((c*x)%mod for x in a)
    def inv(a):
        x=[pow(a[0],-1,mod)]
        for j in range(1,deg):
            x.append((-x[0]*sum(a[k]*x[j-k] for k in range(1,j+1)))%mod)
        check(times(a,x)==const(1),'unit inverse')
        return tuple(x)
    def scalar(a,b):
        return plus(*(times(u,v) for u,v in zip(a,b)))
    t=(0,1,0,0,0,0)
    speed=plus(const(10),t)
    vel=(const(1),speed,const(0))
    T=scalar(vel,vel)
    check(T==plus(mul(20,t),times(t,t)),'odd valuation of sphere leading coefficient')
    runs=0
    for root in range(mod):
        second=(-10-root)%mod
        if root>=second or any((4*r*r+2)%mod==0 for r in (root,second)):
            continue
        z0=root*root+10*root
        for r in (root,second):
            x=const(r)
            for j in range(1,deg):
                residual=plus(times(x,x),times(speed,x),const(-z0))
                coef=-residual[j]*pow((2*r+10)%mod,-1,mod)
                x=plus(x,tuple(coef if l==j else 0 for l in range(deg)))
            check(plus(times(x,x),times(speed,x),const(-z0))==const(0),'intersection lift')
            N=(mul(-2,x),const(-1),const(1))
            check(scalar(N,vel)[0]!=0,'transverse hit')
            rate=mul(-2,times(scalar(N,vel),inv(scalar(N,N))))
            reflected=tuple(plus(u,times(rate,n)) for u,n in zip(vel,N))
            check(scalar(reflected,reflected)==T,'reflection preserves square')
            runs+=1
    check(runs>=90,'both residue branches')
    return runs

if __name__=='__main__':
    for test in (flights_and_pencils,rank_patterns,order_checks,tensor_models,shape_checks,switch_check,odd_twist,determinant_signs,isotropic_series):
        print(test.__name__,test())
    print('PASS. Exact finite examples and ordering checks only.')
