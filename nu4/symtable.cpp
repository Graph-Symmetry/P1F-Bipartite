// Symmetry table of Latin squares of odd prime order n with nu >= 2 (nu = number of row-Hamiltonian conjugates).
// symtable n files...   A file holds P1F classes of K(n,n) ("#..." then n lines of 2n numbers, even = column, odd = symbol)
// or Latin squares (n lines of n numbers). Every main class (species) is counted once.
// Autotopisms = frames with the smallest form in one row-Hamiltonian conjugate. All symmetries = autotopisms times the number
// of conjugates isotopic to the square.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
using namespace std;
typedef vector<vector<int>> Sq; static int n;
// smallest form under isotopism; "" when not row-Hamiltonian; cnt = number of autotopisms
static string iso(const Sq& S, long long& cnt) {
  vector<vector<int>> I(n, vector<int>(n)); for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) I[r][S[r][x]] = x;
  string best, cur(n * n, 0); bool have = false; cnt = 0; vector<int> col(n), sl(n), at(n);
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) for (int s = 0; s < n; s++) {
    int x = s, t = 0; do { col[t] = x; sl[S[i][x]] = t++; x = I[i][S[j][x]]; } while (x != s && t < n); if (t != n || x != s) return "";
    for (int r = 0; r < n; r++) at[sl[S[r][s]]] = r;
    int c = have ? 0 : -1, p = 0; for (int q = 0; q < n && c <= 0; q++) { const auto& R = S[at[q]]; for (int k = 0; k < n; k++, p++) { char v = (char)sl[R[col[k]]]; cur[p] = v; if (!c) { if (v < best[p]) c = -1; else if (v > best[p]) { c = 1; break; } } } }
    if (c > 0) continue; if (c < 0) { best = cur; cnt = 0; have = true; } cnt++; }
  return best;
}
int main(int argc, char** argv) {
  n = atoi(argv[1]); struct Sp { long long at, par; int nu; string src; }; map<string, Sp> sp; int bad = 0;
  for (int a = 2; a < argc; a++) { FILE* f = fopen(argv[a], "r"); if (!f) { printf("cannot open %s\n", argv[a]); return 1; } static char B[8192]; Sq S; string h; int k = 0, fresh = 0;
    while (fgets(B, sizeof B, f)) { if (B[0] == '#') { h = B; h = h.substr(0, h.find(' ')); S.clear(); continue; }
      vector<int> v; bool ok = true; for (char* p = B; *p;) { if (*p >= '0' && *p <= '9') v.push_back(strtol(p, &p, 10)); else if (strchr(" \r\n\t", *p)) p++; else { ok = false; break; } }
      if (!ok || ((int)v.size() != n && (int)v.size() != 2 * n)) continue;
      if ((int)v.size() == 2 * n) { vector<int> w(n, -1); for (int q = 0; q < 2 * n; q += 2) { int x = v[q], y = v[q + 1]; if (x & 1) swap(x, y); w[x / 2] = y / 2; } v = w; }
      S.push_back(v); if ((int)S.size() < n) continue; k++;
      for (int r = 0; r < n; r++) { set<int> A(S[r].begin(), S[r].end()), C; for (int q = 0; q < n; q++) C.insert(S[q][r]); if ((int)A.size() != n || (int)C.size() != n) { printf("NOT LATIN %s\n", h.c_str()); return 1; } }
      static const int P[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; string key[6], sk; int nu = 0; long long at = 0; 
      for (int c = 0; c < 6; c++) { Sq T(n, vector<int>(n)); for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) { int t[3] = {r, x, S[r][x]}; T[t[P[c][0]]][t[P[c][1]]] = t[P[c][2]]; }
        long long z; key[c] = iso(T, z); if (key[c].empty()) continue; nu++; if (at && at != z) { printf("ERROR autotopism counts differ\n"); return 1; } at = z; if (sk.empty() || key[c] < sk) sk = key[c]; }
      if (!nu) { bad++; S.clear(); continue; }
      int same = 0; for (int c = 0; c < 6; c++) if (key[c] == sk) same++;    // conjugates isotopic to each other form classes of equal size
      auto it = sp.find(sk); if (it == sp.end()) { sp[sk] = {at, at * same, nu, h}; fresh++; } S.clear(); }
    printf("%s: %d read, %d new species\n", argv[a], k, fresh); fclose(f); }
  if (bad) printf("%d squares with nu = 0 left out\n", bad);
  map<vector<long long>, int> T; map<int, int> N; for (auto& e : sp) { T[{e.second.at, e.second.par, e.second.nu}]++; N[e.second.nu]++; }
  printf("species %zu:", sp.size()); for (auto& e : N) printf("  nu=%d: %d", e.first, e.second); printf("\n\n| species | autotopisms | all symmetries | nu |\n|---|---|---|---|\n");
  for (auto& e : T) printf("| %d | %lld | %lld | %lld |\n", e.second, e.first[0], e.first[1], e.first[2]);
}
