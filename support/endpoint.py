"""Exact algebraic and sign checks for the limiting equation."""
from profile import s,u,p,x
y,Y,z=s.symbols('y Y z')
def A(t): return (t-1)*(t*t+3*t-3)
def B(t): return 2*t*t*(4-t)
def P(t): return 3*t-t*t-1
def W(t):return t**3/P(t)**2
def roots01(pol):
    return s.Poly(pol,u).count_roots(0,s.Rational(448,1000))
def psi(t):
    return A(t)/B(t)
def target(r,l,h):
    v=s.Rational(l,1000000);w=s.Rational(h,1000000)
    assert psi(v)<r<psi(w)
    return v,w
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    assert roots01(s.fraction(p[2])[0])==1 and roots01(s.fraction(p[3])[0])==0 and roots01(s.fraction(p[4])[0])==1
    assert p[3].subs(u,0)>0 and p[4].subs(u,0)<0
    C=s.Poly([1875,-13000,21500,-12600,1050,840,-116,-72,11],u)
    assert C.is_irreducible and s.rem(s.fraction(p[2])[0],C.as_expr(),u)==0
    m0,m1=s.Rational(15380580654378,10**14),s.Rational(15380580654380,10**14)
    assert C.eval(m0)*C.eval(m1)<0
    assert s.Rational(10938084656,10**11)<x.subs(u,m0)<x.subs(u,m1)<s.Rational(10938084657,10**11)
    assert p[2].subs(u,0)<0
    def xpoint(t):return s.Rational(t,1000)
    low,high=target(xpoint(160),1484900,1484920)
    v,w=target(xpoint(320),1806250,1806270)
    assert W(v)>W(high)**2
    def h3(t):return p[3].subs(u,(t-1)/(t+1))
    assert h3(high)>8 and h3(w)<7 and h3(v)<7
    assert p[4].subs(u,(high-1)/(high+1))<0 and p[4].subs(u,(v-1)/(v+1))>0
    assert W(s.Rational(58,100))<W(s.Rational(119,100))
    assert W(s.Rational(68,100))<1
    assert psi(s.Rational(58,100))>xpoint(160) and psi(s.Rational(68,100))>xpoint(50)
    assert psi(s.Rational(119,100))<xpoint(50)
    def ybounds(t):
        a,b=s.Rational(1),s.Rational(2)
        for _ in range(48):
            h=(a+b)/2
            if psi(h)<t:a=h
            else:b=h
        return a,b
    for i in (155,156):
        a,b=ybounds(xpoint(i))
        c,d=ybounds(2*xpoint(i))
        if i==155:assert W(d)<W(a)**2
        else:assert W(c)>W(b)**2
    # Bounds at the coincident critical values. Lower bound on A and on A'.
    a,b,c,d=map(xpoint,(1350,1380,600,650))
    assert psi(a)<xpoint(109)<xpoint(110)<psi(b)
    assert psi(c)>xpoint(110)>xpoint(109)>psi(d)
    assert P(a)*(1-d)**3>P(d)*(b-1)**3
    assert (a/d)**500*(P(c)/P(xpoint(1500)))**297*((1-d)/(b-1))**110>1
    print('convexity, endpoint slope and weight separations passed')
    # For x=b use x=psi(y), 2x=psi(Y), W(Y)=W(y)^2.
    R=s.resultant(A(Y)-2*z*B(Y),Y**3*P(y)**4-y**6*P(Y)**2,Y)
    D=s.resultant(A(y)-z*B(y),R,y)
    print('Extremal slope factors')
    assert [(s.degree(f,z),m) for f,m in s.factor_list(D,z)[1]]==[(1,2),(28,1)]
    for f,m in s.factor_list(D,z)[1]:
        q=s.Poly(f,z)
        print(q.degree(),m,q.as_expr() if q.degree()<3 else 'larger degree')
        assert q.degree()>2 or not q.count_roots(s.Rational(1,10),s.Rational(16,100))
    E=s.resultant(C.as_expr(),s.fraction(x)[0]-z*s.fraction(x)[1],u)
    assert s.Poly(E,z).is_irreducible and s.degree(E,z)==8
    print('zero spacing degree',s.degree(E,z))
