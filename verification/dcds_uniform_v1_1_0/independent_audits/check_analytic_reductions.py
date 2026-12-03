import sympy as s
p,t,z=s.symbols('p t z',positive=True,real=True)
i=s.I
c=s.cos(t); sn=s.sin(t); cot=c/sn; csc2=1/sn**2
a=2/p-s.Rational(1,3)
A2=1+6/p; Ah=8/p**2; At=1-Ah; C=1+6/p+8/p**2; D=4/p**2
P=A2*cot; Q=At+Ah*csc2
g1=-a*cot
g2=a*csc2+a**2*cot**2
g3=-a*(2+3*a)*cot*csc2-a**3*cot**3
s1=-s.Rational(2,3)*cot
s2=s.Rational(2,3)*csc2+s.Rational(4,9)*cot**2
beta2_num=3*g1+3*s1+P
beta1_r2=sn**2*(3*g2+3*g1*s1+s2+P*(2*g1+s1)+Q)
beta0_r3=sn**3*(g3+P*g2+Q*g1+C*cot)
AA=4*p**2+18*p+18; EE=p**2-9*p+18
print('Liouville yxx coefficient residual:',s.simplify(beta2_num))
print('beta1 residual:',s.simplify(s.trigsimp(beta1_r2-2*(AA*sn**2-EE)/(9*p**2))))
print('beta0 residual:',s.simplify(s.trigsimp(beta0_r3-4*c*(2*AA*sn**2+EE)/(27*p**2))))
Cp,C0,Ep,E0=s.symbols('Cp C0 Ep E0',real=True)
Om=s.symbols('Om',real=True)
q=z*C0+i*Om*(-s.Rational(1,2)+z*E0)
dq=-1+z*Cp+i*Om*z*Ep
F=s.expand(s.re(dq*s.conjugate(q))).subs(Om**2,z)
G=-C0+z*Cp*C0-z*Ep/2+z**2*Ep*E0
print('F1 factorization residual:',s.simplify(F-z*G))
# Recurrence test through finite arbitrary polynomial: difference of collected
# t^(n-1) and denominator/remainder formula must vanish identically.
N=12
lam=s.symbols('Lambda')
g=s.series(t/s.tan(t),t,0,N+1).removeO()
h=s.series(t**2/sn**2,t,0,N+1).removeO()
gc=[s.expand(g).coeff(t,k) for k in range(N+1)]
hc=[s.expand(h).coeff(t,k) for k in range(N+1)]
an=s.symbols('a0:'+str(N+1))
qq=sum(an[n]*t**n for n in range(N+1))
ode=t**2*s.diff(qq,t,3)+A2*t*g*s.diff(qq,t,2)+(At*t**2+Ah*h)*s.diff(qq,t)+(C*t*g+D*lam*h)*qq
for n in range(1,N+1):
    rr=A2*sum(gc[k]*(n-k)*(n-k-1)*an[n-k] for k in range(1,n+1))
    rr+=Ah*sum(hc[k]*(n-k)*an[n-k] for k in range(1,n+1))
    if n>=2:
        rr+=At*(n-2)*an[n-2]+C*sum(gc[k-2]*an[n-k] for k in range(2,n+1))
    rr+=D*lam*sum(hc[k-1]*an[n-k] for k in range(1,n+1))
    dn=(n-1)**2+6*(n-1)/p+8/p**2
    residual=s.simplify(s.expand(ode).coeff(t,n-1)-n*dn*an[n]-rr)
    assert residual==0,(n,residual)
print('Exact coefficient extraction n=1,...,12: all zero')
# Exact chain-rule comparison with spectral_verify.high Y0/Y1/Y2.
F,Cc,kp,alpha,delta=s.symbols('F Cc kappa alpha delta',positive=True,real=True)
Q0,Q1,Q2=s.symbols('Q0 Q1 Q2')
def dtau(expr):
    return s.diff(expr,F)*Cc-s.diff(expr,Cc)*delta*F+s.diff(expr,Q0)*Q1+s.diff(expr,Q1)*Q2
Y0=F**alpha*Q0
Y1=s.expand(F**s.Rational(2,3)*dtau(Y0)/kp)
Y1code=(alpha*Cc*F**(alpha-s.Rational(1,3))*Q0+F**(alpha+s.Rational(2,3))*Q1)/kp
Y2=s.expand(F**s.Rational(2,3)*dtau(Y1)/kp)
Y2code=(alpha*((alpha-s.Rational(1,3))*Cc**2*F**(alpha-s.Rational(2,3))-delta*F**(alpha+s.Rational(4,3)))*Q0+(2*alpha+s.Rational(2,3))*Cc*F**(alpha+s.Rational(1,3))*Q1+F**(alpha+s.Rational(4,3))*Q2)/kp**2
print('Code matching Y1 chain-rule residual:',s.simplify(s.powsimp(Y1-Y1code)))
print('Code matching Y2 chain-rule residual:',s.simplify(s.powsimp(Y2-Y2code)))
