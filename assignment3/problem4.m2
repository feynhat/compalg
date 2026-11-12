QQ[a_0..a_3][x];

f = sum apply (4, i -> a_i * x^i);
f' = diff(x, f);
syl = sylvesterMatrix (f, f', x);
print ("Sylvester Matrix of f and f' :");
print (syl);
r = det syl;
print ("Resultant: ")
print (r)
print ("Discriminant: ")
disc = r//a_3;
print (disc);
print disc(32/27, 4, 4, 1);

QQ[x];
p = 32/27 + 4*x + 4*x^2 + x^3;
print p;
print factor p;
