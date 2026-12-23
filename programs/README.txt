Programs for "Loops of Calabi-Yau vacua that no charge detects" (Arhan Canli, Quantavane), version 1.0
https://github.com/arhancanli/quantavane-calabi-yau-loops

Python 3.9 or newer, no packages. Exact arithmetic only. Run everything inside this folder. Each program takes less than one second.
Each program stops with an error if a check fails; otherwise its last line is RESULT ALL CHECKS PASSED.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
All proofs are written out in the paper; the programs are a second check.

1. python3 loops_matrices.py
   Theorem 3 with integer matrices built from the exponents: the seven words act as the identity, v and gv are independent, and the
   words are not trivial in the group <a, b | b^n = 1> (shown with permutations). Lemma 1 for |k| <= 12.
   Controls: words with one exponent changed are not the identity; a search finds pairs v, gv with <v, gv> = 0 in the seven families of
   Table 1 and none in the other seven.

2. python3 loops_branes.py
   The same seven identities from the numbers h^3 and c2.h of Y and the Riemann-Roch formula. Written separately from program 1: no
   matrices, no exponents. Also chi(O(k)) for k <= 12, the order of b, and chi(O, b^k O).
   Controls: the words with the numbers of other families, or with h^3 changed by 1, are not the identity. (A word can be trivial for another
   family by accident, where a power of b in it is 1 or -1; the program lists these cases.)

3. python3 hom_dimensions.py
   Section 6: the dimensions N_k, the signed numbers, the lower bounds 140, 208 and 18, and the ranks for X_10. Proposition 17 is checked
   for X_6 and k <= 5 from ranks in the bar complex, modulo the prime 2^31 - 1.
   Controls: without the equations of Y the signed numbers are wrong; for the quintic, X_6 and X_10 a full turn gives 2, as for a shift.
