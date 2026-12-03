T3 = [10, 18, 18, 18, 18; 18, 6, 18, 18, 22; 18, 18, 6, 22, 18; 18, 18, 22, 6, 18; 18, 22, 18, 18, 6];
T17 = [2, 6, 2, 2, 6; 6, 4, 4, 4, 0; 2, 4, 6, 2, 4; 2, 4, 2, 6, 4; 6, 0, 4, 4, 4];
T5c = 0;
K82 = matkerint(T3 - 82*matid(5)); K8 = matkerint(T3 + 8*matid(5)); K16 = matkerint(T3 + 16*matid(5));
print("ker 82: ", K82); print("ker -8: ", K8); print("ker -16: ", K16);
P = concat(concat(K82, K8), K16); print("P = ", P, "  det ", matdet(P));
print("T17 on ker(-8): ", matsolve(K8~*K8, K8~*T17*K8));
print("T17 on ker(-16): ", matsolve(K16~*K16, K16~*T17*K16));
