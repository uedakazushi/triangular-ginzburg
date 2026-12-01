#!/usr/bin/env python3
"""Exact symbolic certificates for the numerical paper and research notes.

These identities verify algebraic calculations. Geometric, positivity and
existence arguments are proved in the manuscript, not inferred from samples.
"""
import json
import sympy as s

def main():
    a,b,c,t,u,v=s.symbols('a b c t u v')
    C=a*a+b*b+c*c-a*b*c; h=a*b-c; D=b*b-C; L=2-C
    checks={}
    def zero(name, expr):
        z=s.cancel(expr)
        assert z==0, (name,z)
        checks[name]='identically zero'
    M=s.Matrix([[0,a,0],[0,0,b],[c,0,0]])
    P=s.eye(3)-M*t+M.T*t**2-s.eye(3)*t**3
    zero('Hilbert denominator',P.det()-(1-t**3)*(1+(C-2)*t**3+t**6))
    E=s.Matrix([[1,-a,c],[0,1,-b],[0,0,1]])
    nu=E.inv()*E.T
    zero('Serre characteristic polynomial',nu.charpoly(t).as_expr()-(t-1)*(t*t-L*t+1))
    F=lambda r0,r2:D*r2*r2-(h*L+2*c)*r0*r2+(a*a-C)*r0*r0
    zero('Cone midpoint',F(2*D*h,h*(h*L+2*c))+D*h**4*(L*L-4))
    zero('Line-bundle initial ranks',F(1,1).subs(c,a*b-a-b)+(a+b)**2*(a*b-2*a-2*b+3))
    A=s.Matrix([[1-a*a-h*h+a*b*h,a*(b*b-1)-b*h,a*b-h],
                [a-b*h,1-b*b,-b],[h,b,1]])
    for i, expected in enumerate((b*(C-b*b),c*(C-c*c),a*(C-a*a))):
        ei=s.eye(3)[:,i]
        zero(f'Affine-product Krylov determinant {i}',s.Matrix.hstack(ei,A*ei,A*A*ei).det()-expected)
    # Six direct scalar-recurrence identities retained in the notes.
    x,y=s.symbols('x y')
    aa=x+3; bb=y+3; cc=aa*bb-aa-bb
    deltas=[aa,bb,cc]
    ranks=[s.Integer(1)]*3
    for j in range(5):
        ranks.append(s.expand(ranks[j]-deltas[j%3]*ranks[j+1]+deltas[(j-1)%3]*ranks[j+2]))
    middle={j+2:s.expand(deltas[j%3]*ranks[j+1]-ranks[j]) for j in range(6)}
    LL=s.expand((2-C).subs({a:aa,b:bb,c:cc}))
    J=x*y+x+y
    P0=(y+1)*x*x+(y+1)*(y+9)*x+2*y*y+15*y+9
    P1=(y*y+5*y+5)*x*x+(5*y*y+24*y+21)*x+5*y*y+21*y+9
    Q0=(y+2)**2*x**4+2*(y+2)*(5*y+9)*x**3+(y+2)*(35*y+53)*x*x+(51*y*y+160*y+117)*x+26*y*y+69*y+36
    Q1=(y+2)*x*x+(y*y+12*y+21)*x+2*y*y+21*y+36
    for i,pol in enumerate((P0,P1,P0.xreplace({x:y,y:x}))):
        zero(f'Line ranks polynomial {i}',ranks[i+3]**2-LL*ranks[i]*ranks[i+3]+ranks[i]**2+J*pol)
    for i,pol in enumerate((Q0,Q1,Q0.xreplace({x:y,y:x}))):
        zero(f'Intermediate ranks polynomial {i}',middle[i+5]**2-LL*middle[i+2]*middle[i+5]+middle[i+2]**2+J*pol)
    print(json.dumps({'status':'PASS','arithmetic':'symbolic over Q','identities':checks},indent=2))

if __name__=='__main__':
    main()
