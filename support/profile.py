"""Exact derivative polynomials of the continuous peak profile."""
import sympy as s
u=s.symbols('u')
z=1-5*u**2
m=u+8*u**2/z
v=s.factor(u*(1-u**2)*m.diff(u))
x=s.factor(m/(m+3))
phi1=s.factor(m/(u*(1-u*u)*x.diff(u)))
p=[None,phi1]
for i in range(2,6):
    p.append(s.factor(p[-1].diff(u)/x.diff(u)))
if __name__=='__main__':
    for i in range(1,6):
        num,den=s.fraction(p[i])
        print(i,p[i])
        for c in [num,den]:
            print('roots',[z for z in s.Poly(c,u).intervals(eps=s.Rational(1,10**8)) if z[0][1]>0 and z[0][0]<.448])
    print(x,v)
