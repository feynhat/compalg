QQ[t, x..z];
I = ideal(t - x, t^2 - y, t^3 - z);
print eliminate(I, t);
