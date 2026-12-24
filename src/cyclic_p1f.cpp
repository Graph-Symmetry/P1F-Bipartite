// cyclic_p1f n out.txt : every perfect 1-factorisation of K(n,n), n an odd prime, with an automorphism of order n.
// Such an automorphism is an autotopism (a,b,c) of the Latin square of order n (some conjugate of the factorisation).
// All three parts n-cycles: the square is diagonally cyclic, L[i][j] = i + s(j-i), s an orthomorphism with s(0) = 0.
// One part trivial: L is the cyclic group table, which is diagonally cyclic as well.
// So: all orthomorphisms, and for each the 3 conjugate factorisations. Output: class file format, not reduced
// (many isomorphic copies; "p1f_bip merge" removes them). Only squares s that are smallest under the multipliers
// s(x) -> m s(x/m) are used: multipliers give isomorphic squares.
#include <cstdio>
#include <cstdlib>
int n, sg[32]; bool uv[32], ud[32]; long long sq, reps, out; FILE* fo; int L[32][32];
static bool perfect(int F[32][32]) {
  for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) {
    int inv[32]; for (int i = 0; i < n; i++) inv[F[a][i]] = i;
    int j = 0, c = 0; do { j = inv[F[b][j]]; c++; } while (j); if (c != n) return false; }
  return true;
}
static void test() {
  sq++;
  for (int m = 2; m < n; m++) { int d = 0; for (int x = 1; x < n && !d; x++) { d = m * sg[x] % n - sg[m * x % n]; if (d) {
        // compare image t (t(mx) = m s(x)) with s at the first index where they differ
        int mi = 1; while (mi * m % n != 1) mi++; int e = 0; for (int y = 1; y < n && !e; y++) e = m * sg[y * mi % n] % n - sg[y];
        if (e < 0) return; } } }
  reps++;
  static int F[3][32][32];
  for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) { int s = (r + sg[((c - r) % n + n) % n]) % n; F[0][r][c] = s; F[1][c][r] = s; F[2][s][r] = c; }
  for (int k = 0; k < 3; k++) if (perfect(F[k])) { out++; fprintf(fo, "#%lld |Aut| = 0\n", out);
    for (int f = 0; f < n; f++) { for (int v = 0; v < n; v++) fprintf(fo, "%d %d ", 2 * v, 2 * F[k][f][v] + 1); fprintf(fo, "\n"); } }
}
static void go(int x) {
  if (x == n) { test(); return; }
  for (int v = 1; v < n; v++) if (!uv[v]) { int d = ((v - x) % n + n) % n; if (ud[d]) continue; uv[v] = ud[d] = true; sg[x] = v; go(x + 1); uv[v] = ud[d] = false; }
}
int main(int argc, char** argv) {
  n = atoi(argv[1]); fo = fopen(argv[2], "w"); sg[0] = 0; uv[0] = ud[0] = true; go(1); fclose(fo);
  printf("n=%d: diagonally cyclic squares %lld, up to multipliers %lld, perfect factorisations %lld (3 conjugates each)\n", n, sq, reps, out);
}
