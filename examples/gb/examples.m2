-- The same ideals as the .in files in this directory, for checking the
-- reduced bases printed by tests/buchberger_test and tests/f4_gb_test
-- (buchberger or f4, then reduce_basis from src/gb_reduce.c).
--
-- Run from the project root:
--     M2 --script tests/buchberger/examples.m2
--
-- Over a field, gb returns the reduced Groebner basis.  It is printed sorted
-- by leading monomial, smallest first, in the same format as Polynomial_print
-- (coefficients in 0..p-1, terms written c*(x_i)^e).  The tests print the
-- basis unsorted, so compare the two as sets of lines.
--
-- Variables are x_0 > x_1 > x_2, matching the exponent order in the .in files
-- and the names PolyRing_init gives the first ring it creates.

toC = f -> (
    if f == 0 then return "0";
    p := char ring f;
    demark(" + ", apply(terms f, t -> (
        c := lift(leadCoefficient t, ZZ) % p;
        e := first exponents t;
        concatenate(toString c, apply(#e, i ->
            if e#i == 0 then ""
            else if e#i == 1 then "*(x_" | toString i | ")"
            else "*(x_" | toString i | ")^" | toString e#i))
    )))
);

showGB = (name, I) -> (
    G := sort flatten entries gens gb I;
    print("== " | name);
    print("Reduced Groebner basis (" | toString(#G) | " elements):");
    scan(G, g -> print("  " | toC g));
    print "";
);

-- cyclicIdeal R: the cyclic-n system in the n variables of R.  For
-- d = 1..n-1 the sum over i of x_i x_{i+1} ... x_{i+d-1} (indices mod n),
-- and x_0 x_1 ... x_{n-1} - 1.
cyclicIdeal = R -> (
    n := numgens R;
    ideal(toList apply(1..n-1, d -> sum(n, i -> product(d, j -> R_((i+j)%n))))
          | {product(n, i -> R_i) - 1})
);

-- katsuraIdeal R: the Katsura-n system in the n+1 variables u_0..u_n of R.
-- For m = 0..n-1, sum over l = -n..n of u_|l| u_|m-l| = u_m (u_k = 0 for
-- k > n), and u_0 + 2 (u_1 + ... + u_n) = 1.
katsuraIdeal = R -> (
    n := numgens R - 1;
    u := k -> if abs k <= n then R_(abs k) else 0_R;
    ideal(toList apply(0..n-1, m -> sum(-n..n, l -> u(l) * u(m - l)) - u(m))
          | {R_0 + 2 * sum(1..n, l -> R_l) - 1})
);

-- twisted_cubic_lex.in: the twisted cubic (t, t^2, t^3), Lex.
-- Negative leading coefficients in the input.
R = ZZ/32003[x_0..x_2, MonomialOrder => Lex];
showGB("twisted_cubic_lex.in", ideal(x_1 - x_0^2, x_2 - x_0^3));

-- twisted_cubic_grevlex.in: the same ideal under GRevLex, which gives a
-- different reduced basis.
R = ZZ/32003[x_0..x_2, MonomialOrder => GRevLex];
showGB("twisted_cubic_grevlex.in", ideal(x_1 - x_0^2, x_2 - x_0^3));

-- clo_glex.in: Cox, Little, O'Shea, Ideals, Varieties, and Algorithms,
-- Ch. 2 Sec. 7, Example 1.  Over QQ the reduced basis is
-- {x^2, xy, y^2 - x/2}; mod 101, -1/2 = 50.
R = ZZ/101[x_0..x_1, MonomialOrder => GLex];
showGB("clo_glex.in", ideal(x_0^3 - 2*x_0*x_1,
                            x_0^2*x_1 - 2*x_1^2 + x_0));

-- cyclic3_grevlex.in: the cyclic-3 system, three generators.
R = ZZ/7[x_0..x_2, MonomialOrder => GRevLex];
showGB("cyclic3_grevlex.in", ideal(x_0 + x_1 + x_2,
                                   x_0*x_1 + x_1*x_2 + x_2*x_0,
                                   x_0*x_1*x_2 - 1));

-- char2_lex.in: characteristic 2, where -1 = 1.  The first generator
-- is redundant.
R = ZZ/2[x_0..x_1, MonomialOrder => Lex];
showGB("char2_lex.in", ideal(x_0^2 + x_1, x_0*x_1 + 1, x_1^2 + x_0));

-- unit_ideal_lex.in: no common zeros (z = 1 forces x = 0, then xy - 1 = -1),
-- so the reduced basis is {1}.
R = ZZ/101[x_0..x_2, MonomialOrder => Lex];
showGB("unit_ideal_lex.in", ideal(x_0*x_1 - 1, x_0*x_2, x_2 - 1));

-- zero_generator_glex.in: a zero generator and a non-monic one.  The zero
-- must be dropped and the other made monic: 3x^2 + 6y -> x^2 + 2y.
R = ZZ/7[x_0..x_1, MonomialOrder => GLex];
showGB("zero_generator_glex.in", ideal(0_R, 3*x_0^2 + 6*x_1));

-- cyclic4_grevlex.in .. cyclic6_grevlex.in: the cyclic-n systems for
-- n = 4, 5, 6 (cyclicIdeal above).  cyclic3_grevlex.in is the same system
-- for n = 3, over ZZ/7.
for n from 4 to 6 do (
    R = ZZ/32003[x_0..x_(n-1), MonomialOrder => GRevLex];
    showGB("cyclic" | toString n | "_grevlex.in", cyclicIdeal R));

-- katsura2_grevlex.in .. katsura5_grevlex.in: the Katsura-n systems for
-- n = 2..5 (katsuraIdeal above), in n+1 variables.
for n from 2 to 5 do (
    R = ZZ/32003[x_0..x_n, MonomialOrder => GRevLex];
    showGB("katsura" | toString n | "_grevlex.in", katsuraIdeal R));
