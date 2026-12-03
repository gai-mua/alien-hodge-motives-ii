/* SC 2.0 S5: Brandt module of a maximal order in the definite quaternion algebra B' over F = Q(zeta_16)^+
   (ramified at the 4 real places, q1 | 7 (norm 49), q2 | 2 (norm 2)), and the Hecke operator T_p for p = (3).
   Run:  bin/gp64.exe -q -s 4000000000 gp/s5_brandt.gp
   Output: data/s5-brandt.json  (class number, unit counts, mass check, Brandt matrix T_3, char poly). */

F = nfinit(y^4 - 4*y^2 + 2);
q1 = idealprimedec(F,7)[1]; q2 = idealprimedec(F,2)[1];
A = alginit(F, [2, [[q1,q2],[1,1]], [1,1,1,1]]);
n = 16;
E = matid(n);
bnf = bnfinit(F.pol, 1);

scal(a) = algalgtobasis(A, [Mod(a, F.pol), 0]~);
nrd(x) = lift(algnorm(A, x));
trF(c) = nfelttrace(F, c);

/* lattices: matrices whose columns are a Z-basis (rational coordinates in the maximal-order basis) */
lhnf(M) = { my(d = denominator(M)); mathnf(d*M)/d; }
lsum(L1, L2) = lhnf(concat(L1, L2));
ldual(L) = (L~)^(-1);
lint(L1, L2) = ldual(lsum(ldual(L1), ldual(L2)));
rmat(j) = matconcat(vector(n, i, algmul(A, E[,i], j)));   /* x -> x*j  (columns = images of basis) */
lmat(x) = matconcat(vector(n, i, algmul(A, x, E[,i])));   /* o -> x*o */

/* the lattice {x : x*J in LI} */
colon(LI, J) = {
  my(R = 0);
  for (k = 1, n,
    my(Mk = rmat(J[,k]), Lk = Mk^(-1) * LI);
    R = if (R === 0, lhnf(Lk), lint(R, Lk)));
  R;
}

/* ideal of F (2x... HNF in nf basis) times lattice LI */
idealtimes(P, LI) = {
  my(B = idealhnf(F, P), M = matrix(n, 0));
  for (k = 1, 4, my(s = scal(nfbasistoalg(F, B[,k]))); M = concat(M, lmat(s) * LI));
  lhnf(M);
}

/* Gram matrix (2*bilinear) of Q(x) = Tr_{F/Q}(c * nrd(x)) on lattice L */
gram2(L, c) = {
  my(q = vector(n, a, trF(c * nrd(L[,a]))), G = matrix(n, n));
  for (a = 1, n, G[a,a] = 2*q[a];
    for (b = a+1, n, my(v = trF(c * nrd(L[,a] + L[,b])) - q[a] - q[b]); G[a,b] = v; G[b,a] = v));
  G;
}

/* totally positive generator of a principal ideal of F */
tpgen(P) = {
  my(r = bnfisprincipal(bnf, P, 1), g = nfbasistoalg(F, r[2]), s);
  s = apply(sign, nfeltembed(F, g));
  if (s == [1,1,1,1], return(g));
  /* fix signs with units; all signatures occur */
  my(U = concat([Mod(-1, F.pol)], apply(u -> nfbasistoalg(F, u), bnf.fu)));
  forvec(v = vector(#U, i, [0,1]),
    my(u = prod(i = 1, #U, U[i]^v[i]));
    if (apply(sign, nfeltembed(F, g*u)) == [1,1,1,1], return(g*u)));
  error("no totally positive generator");
}

/* count x in L with nrd(x) = target (an element of F), using Q(x) = Tr(nrd(x)/target) = 4 */
countnrd(L, target) = {
  my(G = gram2(L, 1/target), V = qfminim(G, 8, , 0)[3], cnt = 0);
  for (k = 1, #V, my(x = L * V[,k]); if (Mod(nrd(x), F.pol) == Mod(lift(target), F.pol), cnt += 2));
  cnt;
}

Om = E;
leftorder(J) = colon(J, J);
units1(J) = countnrd(leftorder(J), 1);

/* isomorphism test: J ~ LI iff exists x with xJ in LI, nrd(x) = nu_I/nu_J (Q(x) = 4 is the minimum) */
isiso(LI, nuI, J, nuJ) = {
  my(L = colon(LI, J), G = gram2(L, nuJ/nuI), V = qfminim(G, 8, 1, 0)[3]);
  #V > 0;
}

/* m-neighbours of LI (m a prime of F, split in B'): J = m*LI + x*Om, x in LI, nrd(x) in m * nrd(LI) */
neighbours(LI, nuI, m, tries) = {
  my(mI = idealtimes(m, LI), res = List(), seen = List(), gm = tpgen(m));
  for (t = 1, tries,
    my(v = vectorv(n, i, random(17)), x = LI * v);
    if (x == 0, next);
    my(c = nrd(x) / lift(nuI));
    if (denominator(content(c)) != 1, next); if (idealval(F, nfalgtobasis(F, Mod(c, F.pol)), m) < 1, next);
    my(J = lsum(mI, lmat(x)));
    if (abs(matdet(J)/matdet(LI)) != idealnorm(F, m)^2, next);
    if (setsearch(Set(seen), J), next);
    listput(seen, J); listput(res, [J, nuI*gm]));
  Vec(res);
}

/* --- class set by neighbour BFS (m | 17) --- */
m17 = idealprimedec(F, 17)[1];
reps = List([[Om, Mod(1, F.pol)]]);
masssum = 2/units1(Om);
target = 2^(1-4) * 5/6 * (49-1) * (2-1);
print("Om^1 = ", units1(Om), "  start mass ", masssum);
queue = List([1]); qi = 1;
{
while (masssum < target && qi <= #queue,
  my(LI = reps[queue[qi]][1], nuI = reps[queue[qi]][2]);
  qi++;
  my(Ns = neighbours(LI, nuI, m17, 3000));
  for (k = 1, #Ns,
    my(J = Ns[k][1], nuJ = Ns[k][2], new = 1);
    for (r = 1, #reps, if (isiso(reps[r][1], reps[r][2], J, nuJ), new = 0; break));
    if (new,
      listput(reps, [J, nuJ]); listput(queue, #reps);
      my(u = units1(J)); masssum += 2/u;
      print("class ", #reps, "  |O_l^1| = ", u, "  mass so far ", masssum);
      if (masssum >= target, break))));
}
print("classes: ", #reps, "   mass ", masssum, "  (target ", target, ")");
h = #reps;

/* --- Brandt matrices T_m for a prime m: generator g totally positive of minimal trace (g * unit^2) --- */
mingen(P) = {
  my(g = tpgen(P), U = apply(u -> nfbasistoalg(F, u), bnf.fu), best = g, bt = trF(lift(g)));
  forvec(v = vector(#U, i, [-3, 3]),
    my(h = g * prod(i = 1, #U, U[i]^(2*v[i])), t = trF(lift(h)));
    if (t < bt, best = h; bt = t));
  best;
}
brandt(P) = {
  my(g = mingen(P), h = #reps, ug = vector(h, j, units1(reps[j][1])), Bm = matrix(h, h), bound = 2*trF(lift(g)));
  for (i = 1, h, for (j = 1, h,
    my(L = colon(reps[i][1], reps[j][1]), c = reps[j][2] / reps[i][2]);
    my(G = gram2(L, lift(c)), V = qfminim(G, bound, , 0)[3], cnt = 0);
    for (k = 1, #V, my(x = L * V[,k]); if (Mod(nrd(x), F.pol) * c == g, cnt += 2));
    Bm[i,j] = cnt / ug[j]));
  [Bm, g];
}
ug = vector(h, j, units1(reps[j][1]));
T3 = brandt(idealprimedec(F, 3)[1]);
print("T_3 (generator ", T3[2], "): ", T3[1]);
print("  row sums ", vector(h, i, sum(j = 1, h, T3[1][i,j])), "  charpoly ", factor(charpoly(T3[1])));
P17 = idealprimedec(F, 17)[1];
T17 = brandt(P17);
print("T_17 (generator ", T17[2], ", trace ", trF(lift(T17[2])), "): ", T17[1]);
print("  row sums ", vector(h, i, sum(j = 1, h, T17[1][i,j])), "  charpoly ", factor(charpoly(T17[1])));
print("commute: ", T3[1]*T17[1] == T17[1]*T3[1]);
T5 = brandt(idealprimedec(F, 5)[1]);
print("T_5 (N = 625): row sums ", vector(h, i, sum(j = 1, h, T5[1][i,j])), "  charpoly ", factor(charpoly(T5[1])));
print("commute T3,T5: ", T3[1]*T5[1] == T5[1]*T3[1]);
write("data/s5-brandt.txt", [h, ug, masssum, T3, T17, T5, vector(h, i, reps[i][2])]);
