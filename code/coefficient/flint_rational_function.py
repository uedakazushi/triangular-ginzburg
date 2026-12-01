"""Exact rational functions in q using FLINT integer polynomials."""
from flint import fmpz_poly

class RF:
 __slots__=('num','den')
 def __init__(self,num=0,den=1):
  if isinstance(num,RF):
   if den!=1:raise ValueError('nested denominator')
   self.num=num.num;self.den=num.den;return
  num=num if isinstance(num,fmpz_poly)else fmpz_poly([num])
  den=den if isinstance(den,fmpz_poly)else fmpz_poly([den])
  if not den:raise ZeroDivisionError
  if not num:self.num=fmpz_poly([]);self.den=fmpz_poly([1]);return
  gcd=num.gcd(den)
  num=num//gcd;den=den//gcd
  if den.leading_coefficient()<0:num=-num;den=-den
  self.num=num;self.den=den
 def __bool__(self):return bool(self.num)
 def __neg__(self):return RF(-self.num,self.den)
 def __add__(self,b):
  b=RF(b)
  if not self:return b
  if not b:return self
  if self.den==b.den:return RF(self.num+b.num,self.den)
  return RF(self.num*b.den+b.num*self.den,self.den*b.den)
 __radd__=__add__
 def __sub__(self,b):return self+(-RF(b))
 def __rsub__(self,b):return RF(b)+(-self)
 def __mul__(self,b):
  b=RF(b)
  if not self or not b:return RF()
  return RF(self.num*b.num,self.den*b.den)
 __rmul__=__mul__
 def __truediv__(self,b):
  b=RF(b)
  if not b:raise ZeroDivisionError
  return RF(self.num*b.den,self.den*b.num)
 def __rtruediv__(self,b):return RF(b)/self
 def __eq__(self,b):
  try:b=RF(b)
  except (ValueError,TypeError):return False
  return self.num==b.num and self.den==b.den
 def __repr__(self):
  if self.den==fmpz_poly([1]):return str(self.num).replace('x','q')
  return '('+str(self.num).replace('x','q')+')/('+str(self.den).replace('x','q')+')'
 def complexity(self):return self.num.degree()+self.den.degree()

ZERO=RF();ONE=RF(1);Q=RF(fmpz_poly([0,1]))
