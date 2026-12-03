/* Base-change test for the four cuspidal forms of the S5 fourfold: compare Hecke eigenvalues at Galois-conjugate primes. */
read("gp/s5_brandt_lib.gp");
ug = vector(h, j, units1(reps[j][1]));
autos = nfgaloisconj(F);
print("Galois conjugates of y: ", autos);
{
for (pr = 1, 3, my(q = [17, 31, 47][pr]); my(Ps = idealprimedec(F, q));
  print("--- primes above ", q, ": ", #Ps, " of norm ", idealnorm(F, Ps[1]));
  my(Ms = vector(#Ps, k, brandt(Ps[k])[1]));
  for (k = 1, #Ps, print("  P", k, " charpoly ", factor(charpoly(Ms[k]))));
  /* joint eigenvectors from T_3 */
  my(T3 = brandt(idealprimedec(F, 3)[1])[1]);
  for (k = 1, #Ps, print("  commute with T3: ", Ms[k]*T3 == T3*Ms[k]));
  my(K16 = matker(T3 + 16), K8 = matker(T3 + 8));
  for (k = 1, #Ps, print("  P", k, " on ker(T3+8): ", matsolve(K8~*K8, K8~*Ms[k]*K8), "   on ker(T3+16): ", matsolve(K16~*K16, K16~*Ms[k]*K16)));
  /* Galois action on primes */
  for (k = 1, #Ps, my(img = vector(#autos, a, my(Q = nfgaloisapply(F, autos[a], Ps[k])); select(j -> idealval(F, Q, Ps[j]) > 0, [1..#Ps]))); print("  P", k, " images under Gal: ", img));
);
}
