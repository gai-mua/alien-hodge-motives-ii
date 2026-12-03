/* The arithmetic of F = Q(zeta_16)^+ used in Lemma B-field: discriminant, class numbers, units and their signs,
   decomposition of small primes, and the splitting of q1 | 7 in F(i) and F(sqrt(-3)). */
F = nfinit(y^4 - 4*y^2 + 2);
print("disc(F) = ", F.disc);
bnf = bnfinit(F.pol, 1);
print("class number = ", bnf.no, "   narrow class group = ", bnrinit(bnf, [1, [1,1,1,1]]).cyc);
U = concat([Mod(-1, F.pol)], apply(u -> nfbasistoalg(F, u), bnf.fu));
print("sign vectors of -1 and the fundamental units: ", vector(#U, i, apply(sign, nfeltembed(F, U[i]))));
M = matrix(4, #U, r, c, (1 - sign(nfeltembed(F, U[c])[r])) / 2);
print("rank over F_2 of the sign matrix = ", matrank(Mod(M, 2)));
{
foreach([2, 3, 5, 7, 17, 31, 47], p,
  print(p, ": ", apply(P -> [P.e, P.f], idealprimedec(F, p))));
}
q1 = idealprimedec(F, 7)[1];
Ki = nfinit(polcompositum(F.pol, y^2 + 1)[1]);
K3 = nfinit(polcompositum(F.pol, y^2 + 3)[1]);
print("residue degree of q1: ", q1.f);
print("7 in F(i): ", apply(P -> [P.e, P.f], idealprimedec(Ki, 7)));
print("7 in F(sqrt(-3)): ", apply(P -> [P.e, P.f], idealprimedec(K3, 7)));
print("zeta_F(-1) = ", lfun(lfuncreate(F.pol), -1));
