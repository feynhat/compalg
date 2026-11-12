R = QQ[x, y, MonomialOrder => Lex];
p = 3*x^2 + y^2 -1;
q = x^2 + 3*y^2 -1;
I = ideal (p, q);
print gens gb I;

E = eliminate (I, x);
print E;
