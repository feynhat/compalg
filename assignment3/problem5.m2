disc = (d) -> (
	R = QQ[a_0..a_d][x];
	f = sum(apply(d+1, i -> a_i*x^i));
	g = diff(x,f);
	r = resultant(f,g,x);
	sig = (-1)^(d*(d-1)/2);
	sig*r//a_d
)

for i from 1 to 5 list (#terms disc(i))
