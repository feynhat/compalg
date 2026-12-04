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
