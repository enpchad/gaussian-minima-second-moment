"""The minimum of squared Gaussian projections. Exact arithmetic certificate.
Run python -B check.py with assertions enabled. All numerical bounds are rational.
"""
from fractions import Fraction as Q
from math import comb, factorial
if not __debug__:
    raise SystemExit("Assertions must be enabled.")

def plus(x, y):
    return [a+b for a,b in zip(x+[0]*len(y), y+[0]*len(x))][:max(len(x), len(y))]

def times(x, y):
    p = [0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            p[i+j] += a*b
    return p

def product(*L):
    p = [1]
    for x in L:
        p = times(p, x if isinstance(x,list) else [x])
    return p

def nonnegative(p,R):
    # Every coefficient of (1+z)^n p(Rz/(1+z)) is nonnegative.
    n = len(p) - 1
    for j in range(n+1):
        assert sum(comb(n-i,j-i)*p[i]*R**i for i in range(j+1)) >= 0

def atan1(n,k):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k+1))
pl,pu = Q('3.14159265'),Q('3.14159266')
assert pl < 16*atan1(5,7)-4*atan1(239,2)
assert pu > 16*atan1(5,8)-4*atan1(239,3)

def expminus(x,k):
    return sum((-Q(x))**j/factorial(j) for j in range(k+1))

def lowerroot(x,k=2):
    # Dyadic search for x >= 0.
    assert 0<=x
    a,b=0,256<<44
    while Q(b,1<<44)**k<=x:
        b*=2
    while b-a>1:
        m=(a+b)//2
        if Q(m,1<<44)**k<=x:
            a=m
        else:
            b=m
    return Q(a,1<<44)

def upperroot(x,k=2):
    return lowerroot(x,k)+Q(1,1<<44)

def gaussian_quadrature(x):
    # Taylor sums and their integrals, through indices 50 and 51 in x^2.
    s0=s1=0
    for k in range(52):
        a=(-x*x/2)**k/factorial(k)
        s0+=a
        s1+=a*x/(2*k+1)
    return s0,s0-a,s1,s1-a*x/103

def fibre():
    assert sum((-Q(1,2))**i/factorial(i)*(Q(1,5+2*i)+Q(2,4+2*i)-Q(2,3+2*i)) for i in range(4))==Q(215,66528)>Q(2,384*11)
    assert sum(Q(8**j,factorial(j)) for j in range(21))>2500
    assert expminus(2,11)>Q(1,8)
    # Fiber covariance. Bound numerators and denominators separately.
    data=[gaussian_quadrature(Q(i,32)) for i in range(32,129)]
    for i,(l,r) in enumerate(zip(data,data[1:]),32):
        a=Q(i,32)
        b=a+Q(1,32)
        Zlo,Zhi=l[2],(r[3]+Q(251,200))/2
        p0lo=l[2]-a*l[1]
        p0hi=r[3]-b*r[0]
        p2lo=3*p0lo-a**3*l[1]
        chi=b*r[3]-2+2*r[1]
        ehi=chi/Zlo
        thi=1-p0lo/Zhi
        shi=Q(1,3)+min(1,p0hi/Zlo)
        ylo=a/(a+ehi)
        rhi=max(0,shi-ylo)**2/(shi*(3-shi))
        rhs=thi*(2*b*chi+chi*ehi+Zhi*(b+ehi)**2*rhi)
        assert p2lo>Q(201,200)*rhs, i
    for l,b,c,s in [(0,0,0,0),(Q(8,5),Q(8,5),Q(18,5),Q(25,14))]:
        R=Q(2,9)
        d=[1,-1,-b,-c]
        w=[0,1,b,c]
        B=[1,-s]
        g=plus(product(d,d),product(-1,[1,-4,-l],plus([1],w),[1,1,3*b,5*c]))
        h=plus(product(w,plus([2],w),B,B),product([0,-Q(2,5)],d,plus(product(d,B),product(plus([1],w),[4,-2*s]))))
        for p in (d,B,g,h,plus(product(10,B,B),product([0,-4],[4,-2*s]))):
            nonnegative(p,R)
        assert sum(v*R**j for j,v in enumerate(d))>0 and s*R<1
    print("Fiber estimates and polynomials OK")

def sinr(x,k): # sinc
    return sum((-x*x)**j/factorial(2*j+1) for j in range(k+1))
def cosr(x,k):
    return sum((-x*x)**j/factorial(2*j) for j in range(k+1))
def phisup(x):
    return Q(399,1000)*expminus(x*x/2,18)
def local():
    # Section 3. Constants for the local argument.
    x=pu/6
    m=Q(3,250)
    r=lowerroot(1-m)
    s=Q(259,1000)
    assert 399**2*2*pl>10**6
    assert x/2*sinr(x/2,2)<s
    assert sinr(x/2,1)>Q(247,250)
    assert pu**2/4*(sinr(x/2,2)/cosr(x/2,3))**3*(1+4*upperroot(m/(1-s*s))/3)<Q(61,20)
    assert m/(1-m)<Q(1,81)<Q('.1112')**2
    assert m/(1-m)<Q('.111')**2
    assert Q('.864')/(1-m)<(Q('.298')*pl)**2
    assert pl**2*Q('.988')>12*Q('.81')
    assert Q(5,6)**2/(2*pu)>Q('.332')**2
    e0=expminus(Q(1,2),11)
    assert 3*e0*(Q('.332')-2*phisup(Q(9,4))*4/9)>Q('.55')
    assert 16*Q('.298')**2<15*Q('.31')**2
    assert Q('.81')*Q('.55')*Q('.488')**2>Q('3.05')*m
    assert 2*Q('.81')*Q('.55')*Q('3.43')>Q('3.05')
    assert Q('3.43')*m<Q('.203')**2
    assert Q('3.43')*6*m<(Q('.567')-pu**2/144)**2
    assert 15*Q('.665')**2>16*(Q('2.15')*Q('.298'))**2
    def prob(z):
        return expminus(Q(1,2),10)*phisup(z)/(z*(1+z*z))
    assert 2*prob(Q('2.25'))+4*prob(Q('2.15'))<Q('.011')
    z=Q('2.3')
    assert e0-Q('.011')*z**2-4*phisup(z)/z>Q('.49')
    L=Q('1.32')
    assert (1-m-(3*s/2+Q(1,4))**2)*L**2>1
    # asin(1/4) > 0.2526
    a=Q('.2526')
    assert a*sinr(a,4)<Q(1,4)
    b=a+Q('.87')*pl/6
    assert b*sinr(b,3)>Q(1,4)+3*x/(4*r)
    assert Q('.494')>3*Q('.12')*L
    assert 2*Q('1.567')-Q('.12')-Q('.988')<Q('2.03')
    assert L*Q('.494')>Q('.65')
    for v in [Q('.65'),Q('2.03')]:
        assert Q('.494')**2*(5*v/4-L/3)>Q('.12')*v**2
    assert s/r<Q('.261')
    assert (Q('.261')/2)**2<(1-Q('.511')**2)**3*Q('.21')**2
    assert 2*(Q('.21')*s*Q('.111'))**2<Q('.009')**2
    assert 72*(1-2*(m+Q('.2835')*x)**2)>68
    assert Q('.12')*Q('.691')**2*68>Q('3.89')
    print("Local bound OK")
def densite():
    assert 1-3*pl/16<Q('.412')
    assert 15*pu/(16*lowerroot(Q('.39')))<Q('4.73')
    q=Q('.72')
    assert cosr(Q('.77'),4)<q
    a=Q('.61')-Q('.259')**2
    b=1-q*q
    assert 1/(2*a*lowerroot(a))+(1+2*q*q)/(8*Q('.78')**3*b*b*lowerroot(b))<Q('4.60')
    h=Q('.78')*q-Q('.259')
    assert Q('1.54')*15/16*Q(4,3)**2/(Q(7,3)**3*lowerroot(Q(7,3))*h**3)<Q('4.78')
    assert Q(2,3)/(1-(pu/12)**2/6)**2<Q('.69') and pu+Q('.69')<4
    print("Density bound OK")

def diff(a,b):
    return plus(a,product(-1,b))

c=Q(25,168)
v6=48*(c/30-Q(1,225))
v8=384*c*c/60

def queue():
    # Uniform bound, mu = x(1+0.6x)
    r=Q('.069')
    x=[0,1]
    zl=[1,-Q(1,3),Q(2,45),-Q(1,315)]
    f=[0,Q(2,3),-Q(2,15)]
    fu=plus(f,[0,0,0,Q(4,315)])
    div=[1,Q(1,3),Q(1,15),Q(1,90)]
    nonnegative(diff(product(zl,div),[1]),r)
    phase=diff(div,x)
    guard=[2,-2,Q(32,45),-Q('.11')]
    nonnegative(diff(guard,product(diff([2],f),phase)),r)
    u=[1,Q(3,5)]
    p=[1,Q(1,5),-Q('.51')]
    nonnegative(diff(product(u,u,diff([1],product(x,zl[:3]))),p),r)
    nonnegative(diff(p[:2],product(u,u,diff([1],product(x,zl))),),r)
    assert (1+r/5)**4<Q('1.06')
    # x^3(1/225+.19x) - R
    R=product(x,u,u,guard)
    for t in (product(-4,x,u,diff([1],fu)),product(3,fu),
              product(-Q(4,15),x,x,[1,Q(2,5),-Q('1.02')]),
              product(-v6,x,x,x),product(v8*Q('1.06'),x,x,x,x)):
        R=plus(R,t)
    nonnegative(diff([0,0,0,Q(1,225),Q('.19')],R),r)
    q=Q('2.468')
    assert pu**2/4<q
    for n,upper in [(40,Q('.0023')),(20,Q('.0083')),(14,Q('.0172'))]:
        X=q/n**2
        u0=q/(Q('.432')*n)*(Q(1,225)+Q('.19')*X)
        u1=(Q('.412')+5*X/3)*upperroot(1+X/5)*(Q(16,15)+6*v6*X*(1+X/5))/n**2
        u2=Q('.015')*(1+Q(4,n))/n**2*(upperroot(8*q*q/(3*Q('.432'))+2*q*(1+Q(2,n)))+2*upperroot(2*q))**2
        assert u0+u1+u2<upper
    print("Polynomial envelope OK")

Pmin=Q('3.141592653589793238462643383279')
Pmax=Pmin+Q(1,10**30)
assert Pmin < 16*atan1(5,23)-4*atan1(239,8)
assert Pmax > 16*atan1(5,24)-4*atan1(239,9)
U=10**22

def bot(x):
    return Q((x*U)//1,U)
def top(x):
    return -bot(-x)
def basetrig(n):
    l,r=Pmin/(2*n),Pmax/(2*n)
    bL=bot((l*sinr(l,11))**2)
    bH=top((r*sinr(r,12))**2)
    fL=bot(1-sinr(2*l,12))
    fH=top(1-sinr(2*r,11))
    return l,r,bL,bH,fL,fH
def bas(n):
    l,r,b0,b1,f0,f1=basetrig(n)
    # Same choice of mu at every size.
    mu0=bot(l*l*(1+3*l*l/5))
    mu1=top(r*r*(1+3*r*r/5))
    p0=bot(mu0*cosr(r,11)/r)
    p1=top(mu1*cosr(l,12)/l)
    u0=bot(mu0*(Q('.412')+5*b0/3)/r)
    u1=top(mu1*(Q('.412')+5*b1/3)/l)
    assert p0>u1>0 and mu0>0
    z=4*mu0*(1-f1)-3*f1+4*p0**4/15+v6*p0**6-v8*p1**8
    assert z>0
    residu=top(max(0,(2-f0)/b0-(2-f1)-z/mu1**2)/n**2)
    pente=top(u1*(16*p1**3/15+6*v6*p1**5)/(n*mu0)**2)
    def major(l,r):
        m4=min(3*f1/l,4*b1*f1/l+2*(n+2)*b1)
        # Use the vanishing diagonal term and the triangle inequality in M2.
        m2=n*f1*min(3,1+3*n*r)
        var=9*Q(n+4,4)*(upperroot(m4)+2*upperroot(m2))**2
        return top(residu/l+pente+var*(p1-u0*l)**6/(150*n*n*mu0**3))
    return major
def seuil(n):
    return Q(48 if n==6 else 36 if n==7 else 26 if n<10 else 20,1000)
def Dfini():
    for n in range(6,40):
        b=bas(n)
        l=Q('.432')/n**3
        for r in map(Q,['.005','.01','.02','.04','.06','.1','.15','1']):
            assert b(l,r)<(Q('.085') if r==Q('.005') else Q('.06') if r==Q('.01') else seuil(n)),(n,l,r,b(l,r))
            l=r
    print("Lower bound on A for sizes 6 through 39, 272 intervals OK")

def angular_constants():
    # Harmonic tail.
    def rising(v,m):
        s=1
        for j in range(m):
            s*=v+j
        return s
    def tail(b):
        D=3*pu/4*rising(Q(5,2),4)*rising(Q(1,2),4)/(24*rising(Q(3,2),2)*2)*b*b*Q(67,20)
        return D/(1-Q('5.7')*b)
    assert 4*(1+Q(28,67))<Q('5.7')
    assert tail(Q('.067'))<Q('.46') and tail(Q('.0245'))<Q('.045')
    assert (pu/20*sinr(pu/20,2))**2<Q('.0245')
    assert pu**2/20<1 and (pu**2/6-1)*(25-Q(3,4))+Q('1.46')<25-Q('.70')
    # Convexity estimates for the upper bound.
    assert 8/pu/9-8/pl/(4*11**2-1)**2>Q(1,4)
    t=Q(3,10)
    def chord(y):
        return pl/2-Q(3,2)+t**3/6+t**4/8-Q('.06')*t+(y-t)*(t*t/2+t**3/2-Q('.06'))
    assert min(chord(0),chord(Q('.4')))>Q('.058')
    assert Q('.4')**2/(6*lowerroot(Q('.84'))**3)<Q('.06')
    assert lowerroot(2)/3-upperroot(Q('.1'))/2>Q('.31')
    assert 4*Q('.06')**3<27*Q('.31')**2*Q('.002')
    assert all(lowerroot(2*y)/3-y/2>Q('.06') for y in (Q('.1'),Q('.6')))
    assert Q('.808')-pu/2+4/pu>Q('.5104')
    # Multiplicity of the strips.
    assert Q('1.91')**2*Q('1.1')>4 and Q('1.055')**2*Q('.9')>1
    for d,w,C in ((Q('.01'),Q('.15'),Q('1.64')),(Q('.05'),Q('.336'),Q('1.68')),(Q('.08'),Q('.425'),Q('1.72'))):
        assert Q('.067')*(1+w)<Q('.1') and w*w>=9*d/4
        T=top((1+w)*upperroot(1+w)+(1-w)*upperroot(1-w))
        H=(T-2)/(w*w)
        assert H<Q('.76') and Q('.55')*(1+w)*4*H/pl<Q('1.2')
        assert H+((pu/2-Q(2,3))*T-Q(1,2))*Q(2,3)<C
    print("Angular bounds OK")

def trig_table(n):
    # Interpolate values and derivatives on the grid.
    # On [0, pi] truncate at index 18, with truncation error < 1e-24.
    # Total error including downward rounding per sine or cosine < 2e-22.
    assert pu**38/factorial(38)<Q(1,10**24)
    p=Pmin
    co,si=[],[]
    for j in range(n):
        t=p*j/n
        co.append(bot(cosr(t,18)))
        si.append(bot(t*sinr(t,18)))
    co+=[-x for x in co]
    si+=[-x for x in si]
    mask=Q(1,10**16)
    S=[None]+[bot(si[k]*n/(p*k))-mask for k in range(1,n)]
    H=[si[j]+(p/2-p*j/n)*co[j] for j in range(n)]
    G=[(p/2-p*j/n)*si[j] for j in range(n)]
    ps=[None]
    for k in range(1,n):
        v=sum(2*(n-k)*H[j]*co[(2*k*j)%(2*n)]+G[j]*si[(2*k*j)%(2*n)] for j in range(n))
        ps.append(top(v/n**2)+mask)
    assert min(S[1:])>0 and min(ps[1:])>0 and ps[1]>Q(1,4)
    return S,ps

def sqrtlo(x):
    from math import isqrt
    return Q(isqrt((x*U*U)//1),U)
def sqrthi(x):
    return sqrtlo(x)+Q(1,U)
def normalized(l,h,b,up=True):
    # Axis cost for eigenvalue z(1-b), divided by 8z^(3/2)/(3pi).
    vlo=bot(l*(1+b)/(1-l*(1-b)))
    vhi=top(h*(1+b)/(1-h*(1-b)))
    assert 0<vlo<vhi<Q('.16')
    v=vlo if up else vhi
    phi=sum(3*(j+1)*(-v)**j/((2*j+1)*(2*j+3)) for j in range(13 if up else 14))
    if up:
        return top((1+b)*sqrthi((1+b)/(1-h*(1-b)))*phi)
    return bot((1+b)*sqrtlo((1+b)/(1-l*(1-b)))*phi)

def ellipse(a,z,b,J):
    # Two positive upper bounds and a lower bound for J.
    jp,jm=normalized(a,z,-b),normalized(a,z,b)
    H,L=(jp+jm)/2,(jm-jp)/2
    # Angular averages of (1+b cos)^(3/2) and (1+b cos)^(5/2).
    # Even powers from degree 4 have positive coefficients for the former
    # and negative coefficients for the latter. Sum at b=1.
    assert 64*sqrtlo(2)/(15*Pmax)>Q('1.92')
    V=top(3*Pmax/4*(1+3*b*b/16+(8*sqrthi(2)/(3*Pmin)-1-Q(3,16))*b**4
              -a/2*(1-3*z/2)*(1+Q('.92')*b*b)))
    assert V>H>=J and L>0
    return lambda d:(H-J+d*(V-H))/L

def haut_fini(n):
    a,z=basetrig(n)[2:4]
    assert 0<a<=z<Q('.067')
    J=normalized(a,z,0,False)
    S,ps=trig_table(n)
    tally=[0]*3
    def cover(l,r,k,depth=0):
        assert l<r and depth<=30,(n,l,r,k)
        # Choose the ellipse parameter. Only membership in (0, 1) matters.
        b=min(Q('.93'),top((Q('1.94') if n<10 else Q('1.86'))*sqrthi(sqrthi(l*r))))
        delta=ellipse(a,z,b,J)
        def T(d):
            return (4/Pmax-1-Pmax*k*d/2)/(Pmax/2-1)
        if all(Q(1,2)-d+3*d*d/2+delta(d)**2/2<T(d) for d in (l,r)):
            tally[0]+=1
            return
        y=max((1-d+delta(d))/2 for d in (l,r))
        y=min(y,1-l)
        if y<T(r) or all(x*x+(1-x)*(1-x-l)<T(r) for x in (T(r),y)):
            tally[1]+=1
            return
        if r<=Q('.08'):
            C=Q('1.64') if r<=Q('.01') else Q('1.68') if r<=Q('.05') else Q('1.72')
            nu=Q('.25') if n<10 else Q('.70')
            q=sqrthi(r)
            hn=sum(top(ps[i]*min(1/l,((C+q*(i*i-nu))/S[i])**2)) for i in range(2,n))
            def cost(d):
                u=delta(d)
                return Q('.81')*d+(u*u/4+(ps[1]-Q(1,4))*(u+d/2)**2)/d
            if max(cost(l),cost(r))+hn+Pmax*k/2<Q('.5104'):
                tally[2]+=1
                return
        m=bot(sqrtlo(l*r))
        assert l<m<r
        cover(l,m,k,depth+1)
        cover(m,r,k,depth+1)
    l=Q('.432')/n**3
    for r in map(Q,['.005','.01','.05','.08','.14','.23','.5','1']):
        cover(l,r,Q('.085') if r==Q('.005') else Q('.060') if r==Q('.01') else seuil(n))
        l=r
    return tally

def Efini():
    stats=[0,0,0]
    for n in range(6,40):
        stats=plus(stats,haut_fini(n))
    print("Upper bound for sizes 6 through 39, leaf counts",stats)


def grand():
    # Axis costs compared with the limiting ellipse.
    assert (1+2*(pu/80)**2)<Q('1.0031')
    assert 8*upperroot(2)/(3*pl)-1<Q('.201') and 3*pu/4<Q('2.3562')
    def paire(b):
        x,y=1+b,1-b
        return x*upperroot(x)+y*upperroot(y),x*lowerroot(x)-y*upperroot(y)
    for b,L,s in [(Q('.55'),Q('.143'),Q('1.706')),(Q('.70'),Q('.187'),Q('1.367'))]:
        U,V=paire(b)
        for d in [0,1]:
            assert Q('1.0031')*((1-d)*(U-2)+2*d*(Q('2.3562')*(1+Q('.201')*b*b)-1))<(L+s*d)*V
    a=Q('1.8')
    b=Q('.441')
    U,V=paire(b)
    assert a*a*Q('.06')<b*b and U-2<Q('.761')*b*b and V>Q('2.97')*b
    for d in [0,Q('.06')]:
        assert Q('1.0031')*((1-d)*Q('.761')*a*a+2*(Q('2.3562')*(1+Q('.201')*a*a*d)-1))<Q('.98')*Q('2.97')*a
    # Trace tests on whole intervals.
    def T(d):
        return Q('.4786')-Q('.028')*d
    for d in [0,1]:
        assert (4/pu-1-pu*Q('.01')*d/2)/(pu/2-1)>T(d)
    assert 1-Q('.55')<T(Q('.55'))
    for d in [Q('.06'),Q('.18')]:
        assert Q('.5')-d+3*d*d/2+(Q('.143')+Q('1.706')*d)**2/2<T(d)
    for d in [Q('.18'),Q('.55')]:
        for x in [T(d),(1-d+Q('.187')+Q('1.367')*d)/2]:
            assert x*x+(1-x)*(1-x-d)+Q('.37')**2/32<T(d)
    # Frequencies.
    def coef(k):
        return 8/pl/(4*k*k-1)**2
    assert coef(1)<Q('.283') and coef(20)*20**4<Q('.16')
    C=Q('1.72')
    def forme(k,l,r):
        S=1-(k*pu/40)**2/6
        g=k*k-Q('.7')
        B=(C+g*upperroot(r))/S
        D=(C+upperroot(C*C+4*g*S))/(2*S)
        return min(B**2,D**2,1/l if l else D**2)
    for l,r,H,D in [(0,Q('.001'),Q('.0588'),Q('.206')),
                    (Q('.001'),Q('.01'),Q('.0984'),Q('.107')),
                    (Q('.01'),Q('.06'),Q('.1493'),Q('.151'))]:
        assert sum(coef(k)*forme(k,l,r) for k in range(2,20))<H
        if l:
            assert H+Q('.16')/(3*19**3*l)<D
        else:
            assert 2*lowerroot(2)/(3*pu)>Q('.30')
            f=Q('.30')
            assert ((C/20+upperroot((C/20)**2+4*f))/(2*f))**2<Q('3.91')
            # Gram matrix bound for blocks of five frequencies.
            assert Q('.98')*upperroot(r)+r/2<Q('.071')
            assert max(forme(k,0,r)*r for k in range(2,5))<Q('.071')**2
            tail=Q('.16')*(1+4*Q('.071'))*(Q(1,30)+Q(1,15))/(Q('.75')**3*Q('.432'))
            assert tail<Q('.113') and H+Q('.16')*Q('3.91')/19+tail<D
        L=Q('.5104')-Q('.81')*r-Q('.98')**2/4-Q('.033')*(Q('.98')+upperroot(r)/2)**2-D
        assert L>pu*Q('.01')/2
    print("Upper bound from size 40, blocks of five OK")

if __name__=="__main__":
    fibre()
    local()
    densite()
    angular_constants()
    queue()
    Dfini()
    Efini()
    grand()
    print("All checks passed.")
