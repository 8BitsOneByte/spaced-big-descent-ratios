"""Outward scalar checks for the weighted determinant, including the small complex disk."""
from weighted_series import arb as A, ctx, prod
ctx.prec=150
if not __debug__:raise RuntimeError('Enable assertions')
R=A('.70')
con=A('.54')
S=A('.435')
pi=A.pi()
d=A(1)/500
s=1-5*d*d
p=4*d*d*((2*R).exp()-1)/s
q=d*d*((2*R).exp()-1)
a=(d*d*(1+5*d*d)+8*d)/(s-8*d)
c=(1+d*d)*16*d/((s-8*d)*s)
aa=(1+a)/(1-q)**A('1.5')-1
cc=c/(1-p)**2
print('Disk deviations',aa,cc)
assert aa<A('.017') and cc<A('.033')
def h(z):return 2*(z.exp()-1-z)/(z*z)
assert h(R)-1+aa*h(R)+cc*h(2*R)<A('.36')
assert aa+cc<A('.051')
assert 1-A('.57')**2/12-A('.051')>A('.92')
assert (1/A(2)-1/A(24)-A('.051')/2)*A('.41')**2>A('.065')
assert 2/pi**2-A('.051')/2>A('.065')
assert (1+A('.051')).sqrt()<A('1.03')
assert A('.41')**2*A('1.06')<S**2 and A('.57')**2*A('.92')>S**2
assert R*A('.64').sqrt()>con
delta=d*R*R.exp()/(1-q).sqrt()
assert (8*delta+3*R).exp()/((1-p)**6*(1-q).sqrt())<10
assert (8*d*pi/(1-q).sqrt()).exp()/((1-p)**6*(1-q).sqrt())<10
# Real-contour amplitude bounds.
assert (8*A('.26')+3*R).exp()/((1-R)**6*(1-R/4).sqrt())<200000
r=A('.02')
pr=4*r*r*((2*R).exp()-1)/(1-5*r*r)
qr=r*r*((2*R).exp()-1)
assert (8*r*R*R.exp()/(1-qr).sqrt()+3*R).exp()/((1-pr)**6*(1-qr).sqrt())<20
assert (5*A('.26')+4*R).exp()/((1-R)**3*(1-R/4).sqrt())<200000
assert (5*r*R*R.exp()/(1-qr).sqrt()+4*R).exp()/((1-pr)**3*(1-qr).sqrt())<20
# Generic 19-term remainder, per unit amplitude, using either variance normalization.
N=A(1000)
bounds=A('1.03')*(60*N.sqrt()*(-A('.065')*N).exp() + 20*(-N*S*S/2).exp()+
   A('1.3')/(1-S/con)*prod(range(1,38,2))/(con**2*N)**19)
assert bounds*N**19 < 10**33
print('19th remainder per amplitude',bounds*N**19)
assert 1+A('1.03')*13*sum(prod(range(1,2*i,2))*(20/(1803*con**2))**i for i in range(1,19))<3
assert 1+2*(1+5*d*d)/((1-5*d*d)-d*(1+5*d*d+8*d)) + 12*d*(1+5*d*d+8*d)*20/1803/((1-5*d*d)-d*(1+5*d*d+8*d))<4
assert A('.94')<(1-d*d)*(s*s-16*d)*s/((1+5*d*d+8*d)*(1+5*d*d+d*(1+5*d*d+8*d))**2)
assert ((1+5*d*d)**2+16*d)/(s*s)<2
def err(B,L,F,M):
    return 64*(A(L)**6/20**19+6*A(F)**5*B*10**33/M**19)*M**3
assert 1+1/A(20)+200000*A(10)**33/1000**19 < A('1.1')
for a,B in [(d,20),(r,200000)]:
    e=err(B,2,'1.1',A(1000))/a**4
    print('normalized real error',a.str(6),e.str(8))
    assert e<1
# For |u|<=d, y=m/(br). Use r*y >= 1/2 on the real interval.
e=err(10,3,3,A(1803))*8/d**4
print('normalized complex disk error',e.str(8))
assert e<27
print('All scalar checks passed.')
