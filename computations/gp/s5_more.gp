/* S5: Brandt matrices at further inert primes p (p = +-3, +-5 mod 16), cuspidal eigenvalues and genericity a_p not in {0, +-p^2}. */
read("gp/s5_brandt_lib.gp");
ug = vector(h, j, units1(reps[j][1]));
T3 = brandt(idealprimedec(F, 3)[1])[1];
P = [1, 0, 2, 0, 0; 1, -1, 0, 0, 1; 1, 1, -1, 1, 0; 1, 1, -1, -1, 0; 1, -1, 0, 0, -1];
{
foreach([11, 13, 19, 29], p,
  my(Pp = idealprimedec(F, p));
  if (#Pp != 1, print(p, " not inert"); next);
  my(t0 = getabstime(), Tp = brandt(Pp[1])[1]);
  my(D = P^(-1) * Tp * P);
  print("p = ", p, "  N = ", p^4, "  row sums ", vector(h, i, sum(j = 1, h, Tp[i,j])), "  commute T3: ", Tp*T3 == T3*Tp,
        "  diag in T3-basis: ", vector(5, i, D[i,i]), "  offdiag zero: ", D == matdiagonal(vector(5, i, D[i,i])), "  (", (getabstime()-t0)\1000, " s)");
  write("data/s5-more.txt", [p, Tp, vector(5, i, D[i,i])]));
}
