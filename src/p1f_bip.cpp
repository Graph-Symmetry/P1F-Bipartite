// Perfect 1-factorisations of K(n,n), n odd, with a prescribed group of automorphisms.
//
//   p1f_bip search n out.txt            classes with a prescribed group that keeps the two sides:
//       P1F_K=2, 3 or 4                 cyclic of this order (default 2);  P1F_V4=1: the four-group
//       P1F_FULLSYM=1                   use all symmetries of the normal form (always use it)
//       P1F_SLICE=i/P                   only the first rows number i, i+P, ... (P runs together = everything)
//       P1F_EST=D P1F_SEC=s P1F_SEED=x  sampling estimate instead of a search; P1F_REPLAY="t1 t2 ...": repeat probes
//   p1f_bip swap n out.txt [first]      classes with an involution tau that keeps the sides and a symmetry s that
//                                       exchanges them, s tau = tau s, s*s = 1 or tau
//   p1f_bip merge n out.txt files...    every class once, sorted by |Aut|, with the files it comes from (at most 32)
//   p1f_bip canon n files...            check a list: recompute |Aut|, count duplicates and involutions
//
// Vertices: left x = 2x, right y = 2y+1. A factor is a matching array F[v] on the 2n vertices.
// Normal form: the group fixes exactly one factor and one vertex on each side (see METHOD.md). The fixed factor is
// the identity, the fixed vertices are 0, the group acts in the same way on both sides, and row j is the factor that
// takes left vertex 0 to right vertex j. So an element g takes row j to row g(j).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <map>
#include <algorithm>
#include <chrono>
#include <intrin.h>
using namespace std;
static int n, V;
typedef vector<vector<int>> Fact;   // n factors x V

// ---------- canonical form + automorphisms ----------
struct Canon { string key; int aut; int invSide, invSwap; };
static Canon canon(const Fact& F) {
  static int fo[64][64]; // fo[s][u] = factor with F[k][s]=u
  for (int k = 0; k < n; k++) for (int v = 0; v < V; v++) fo[v][F[k][v]] = k;
  vector<int> best(n * V, 1 << 30), cur(n * V);
  vector<vector<int>> labs; bool have = false;
  vector<int> lab(V), linv(V);
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) for (int s = 0; s < V; s++) {
    int v = s, t = 0;
    do { lab[v] = t++; v = F[i][v]; lab[v] = t++; v = F[j][v]; } while (v != s && t < V);
    if (t != V || v != s) continue;
    for (int u = 0; u < V; u++) linv[lab[u]] = u;
    int cmp = have ? 0 : -1; int pos = 0;
    for (int p = 1; p < V && cmp <= 0; p += 2) {
      int k = fo[s][linv[p]];
      for (int x = 0; x < V; x++, pos++) {
        int g = lab[F[k][linv[x]]]; cur[pos] = g;
        if (cmp == 0) { if (g < best[pos]) cmp = -1; else if (g > best[pos]) { cmp = 1; break; } }
      }
    }
    if (cmp > 0) continue;
    if (cmp < 0) { best = cur; labs.clear(); have = true; }
    labs.push_back(lab);
  }
  Canon c; c.key.resize(n * V); for (int q = 0; q < n * V; q++) c.key[q] = (char)best[q];
  c.aut = (int)labs.size(); c.invSide = c.invSwap = 0;
  vector<int> l0inv(V); for (int u = 0; u < V; u++) l0inv[labs[0][u]] = u;
  for (auto& L : labs) {               // g = l0^{-1} o L
    vector<int> g(V); bool id = true, inv = true;
    for (int u = 0; u < V; u++) { g[u] = l0inv[L[u]]; if (g[u] != u) id = false; }
    if (id) continue;
    for (int u = 0; u < V; u++) if (g[g[u]] != u) { inv = false; break; }
    if (!inv) continue;
    if ((g[0] & 1) == 0) c.invSide++; else c.invSwap++;
  }
  return c;
}

// ---------- reading class files (oracle or U1F format) ----------
static void readFile(const char* path, vector<pair<int, Fact>>& out, bool onlyAutGt1) {
  FILE* f = fopen(path, "r"); if (!f) { fprintf(stderr, "cannot open %s\n", path); return; }
  char line[4096]; int aut = -1; Fact cur;
  auto flush = [&]() { if ((int)cur.size() == n && (!onlyAutGt1 || aut != 1)) out.push_back({aut, cur}); cur.clear(); };
  while (fgets(line, sizeof line, f)) {
    char* a = strstr(line, "|Aut");
    if (a) { flush(); char* e = strchr(a, '='); aut = e ? atoi(e + 1) : -1; continue; }
    vector<int> v; char* p = line;
    while (*p) { if (*p >= '0' && *p <= '9') { v.push_back(strtol(p, &p, 10)); } else p++; }
    if ((int)v.size() != V || aut == -1) continue;
    if (onlyAutGt1 && aut == 1) continue;
    vector<int> m(V); for (int q = 0; q < V; q += 2) { m[v[q]] = v[q + 1]; m[v[q + 1]] = v[q]; }
    cur.push_back(m);
  }
  flush(); fclose(f);
}

// ---------- search ----------
static int tau[16];   // the prescribed symmetry g (order gk) on points, fixing 0
static int gk = 2;
// P1F_V4=1: the prescribed group is the four-group instead of a cyclic one (gk = 4). Every involution fixes one point,
// so the group is regular on m = (n-1)/4 blocks {4q+1..4q+4}: element i maps 4q+1+j to 4q+1+(j xor i). All three
// involutions have the same fixed factor (they commute and each has only one), so it is again the identity.
static bool v4 = false;
static int gtab[4][16];   // the non-trivial elements 1..gk-1 of the prescribed group; gtab[1] = tau
static int shift(int j, int i) { return v4 ? j ^ i : (j + i) % gk; }   // action inside a block
static int S[16][16], Sinv[16][16];   // rows: S[j][x] = y  (left x -> right y)
static bool asg[16][16];
static unsigned colUsed[16], rowUsed[16];
static long long nodes, leaves, sols;
static unordered_map<string, Canon> found;
static FILE* outF;

static void emit() {
  Fact F(n, vector<int>(V));
  for (int j = 0; j < n; j++) for (int x = 0; x < n; x++) { F[j][2 * x] = 2 * S[j][x] + 1; F[j][2 * S[j][x] + 1] = 2 * x; }
  sols++;
  Canon c = canon(F);
  if (found.emplace(c.key, c).second) {
    fprintf(outF, "#%zu |Aut| = %d (side-inv %d, swap-inv %d)\n", found.size(), c.aut, c.invSide, c.invSwap);
    for (int j = 0; j < n; j++) { for (int x = 0; x < n; x++) fprintf(outF, "%d %d ", 2 * x, 2 * S[j][x] + 1); fprintf(outF, "\n"); }
    fflush(outF);
  }
}
static int m;              // number of blocks (n-1)/gk
#include <random>
#include <cmath>
static double kw; static mt19937_64 rnd(12345);
static vector<vector<int>> Cg[16];   // Cg[r] = elements pi of C(tau) with pi(r) = 1 (stored as pi)
static void buildC() {   // C(g) in Sym(n) fixing 0: permute the m cycles of g and rotate each
  vector<int> pr(m); for (int q = 0; q < m; q++) pr[q] = q;
  int rots = 1; for (int q = 0; q < m; q++) rots *= gk;
  do for (int code = 0; code < rots; code++) {
    vector<int> pi(n); pi[0] = 0; int c = code;
    for (int q = 0; q < m; q++) { int rt = c % gk; c /= gk;
      for (int i = 0; i < gk; i++) pi[gk * q + 1 + i] = gk * pr[q] + 1 + shift(i, rt); }
    for (int r = 1; r < n; r++) if (pi[r] == 1) Cg[r].push_back(pi);
  } while (next_permutation(pr.begin(), pr.end()));
}
static bool leaderOK(int r) {   // row r conjugated into row 1 must not be smaller than row 1
  int pinv[16];
  for (auto& pi : Cg[r]) { for (int q = 0; q < n; q++) pinv[pi[q]] = q;
    for (int x = 0; x < n; x++) { int c = pi[S[r][pinv[x]]]; if (c < S[1][x]) return false; if (c > S[1][x]) break; } }
  return true;
}
// P1F_FULLSYM=1: two more symmetries of the normal form in the leader test. (1) pi may invert g (normalizer of <g>;
// nothing new for order 2). (2) The two sides may be exchanged: row r becomes its inverse, whose image of 0 is
// Sinv[r][0]. Without them every class with Aut = <g> of order 3 is found 4 times (2 times for order 2).
// Completeness: a class is found from the form whose row 1 is smallest over all rows and all these symmetries.
static bool countFull = getenv("P1F_COUNTFULL") != nullptr;   // only count the first pairs
static bool fullSym = false; static vector<vector<int>> Ng[16]; static long long fullDone;
static void buildN() {
  for (int r = 1; r < n; r++) Ng[r] = Cg[r];
  if (gk == 2) return;
  // the non-trivial automorphisms of the group, the same one in every block: inversion, or for the four-group the
  // permutations of its three involutions
  vector<vector<int>> au;
  if (!v4) { vector<int> q(gk); for (int i = 0; i < gk; i++) q[i] = (gk - i) % gk; au.push_back(q); }
  else { vector<int> q = {0, 1, 2, 3}; while (next_permutation(q.begin() + 1, q.end())) au.push_back(q); }
  for (auto& f : au) {
    vector<int> neg(n), ninv(n); neg[0] = 0; for (int q = 0; q < m; q++) for (int i = 0; i < gk; i++) neg[gk * q + 1 + i] = gk * q + 1 + f[i];
    for (int x = 0; x < n; x++) ninv[neg[x]] = x;
    for (int r = 1; r < n; r++) for (auto& pi : Cg[r]) { vector<int> t(n); for (int x = 0; x < n; x++) t[x] = pi[neg[x]]; Ng[ninv[r]].push_back(t); }
  }
}
static bool rowOK(const int* row, int r) {   // row = a permutation with row[0] = r
  int pinv[16];
  for (auto& pi : Ng[r]) { for (int q = 0; q < n; q++) pinv[pi[q]] = q;
    for (int x = 0; x < n; x++) { int c = pi[row[pinv[x]]]; if (c < S[1][x]) return false; if (c > S[1][x]) break; } }
  return true;
}
static bool leaderFull(int r) { return rowOK(S[r], r) && rowOK(Sinv[r], Sinv[r][0]); }
static chrono::steady_clock::time_point T0, Tlast;
static long long top, topDone;
static void progress() {
  auto t = chrono::steady_clock::now();
  if (chrono::duration<double>(t - Tlast).count() < 30) return;
  Tlast = t;
  fprintf(stderr, "[%.0f s] first pairs done %lld, nodes %lld, solutions %lld, classes %zu\n",
    chrono::duration<double>(t - T0).count(), topDone, nodes, sols, found.size());
}
// ---------- global search: whole-square most-constrained cell, cycle checks against every row ----------
static unsigned tauMask[1 << 13];
static int filled[16];
static bool cyc2(int i, int r, int x) {   // rho = Sinv[i] o S[r] (both partial); cycle through x closed early?
  int z = x, cnt = 0;
  for (;;) {
    if (!asg[r][z]) return false;
    int w = S[r][z]; if (!(rowUsed[i] >> w & 1)) return false;
    z = Sinv[i][w]; cnt++;
    if (z == x) return cnt < n;
  }
}
static void un2(int r, int x) { int y = S[r][x]; asg[r][x] = false; rowUsed[r] &= ~(1u << y); colUsed[x] &= ~(1u << y); filled[r]--; }
static bool as2(int r, int x, int y) {   // state unchanged on failure
  if ((rowUsed[r] >> y & 1) || (colUsed[x] >> y & 1)) return false;
  S[r][x] = y; Sinv[r][y] = x; asg[r][x] = true; rowUsed[r] |= 1u << y; colUsed[x] |= 1u << y; filled[r]++;
  for (int i = 0; i < n; i++) if (i != r && rowUsed[i] >> y & 1) {
    // new edge in rho_{i,r}: x -> Sinv[i][y]; check the cycle through x
    if (cyc2(i, r, x)) { un2(r, x); return false; }
  }
  return true;
}

static int sliceI = 0, sliceP = 1;   // P1F_SLICE=i/P: this process takes first row orbits i, i+P, ...
// P1F_EST=D (with P1F_SEC, P1F_SEED): sampling estimate of the number of order-gk normal forms, no leader test. One
// probe = a random branch (weight *= number of valid children) through row 1 and D more levels, then the complete
// search below it. The mean of weight * solutions is unbiased for the number of labelled normal forms L.
// For order 2 a class has 2 |C(tau)| i / |Aut| normal forms, i = its side-preserving involutions.
static int estD = -1, estDepth; static bool estRand; static double pSol, pSol2;
// P1F_REPLAY="t1 t2 ..." with P1F_EST and the same P1F_SEED: repeats only these probes of a sampling run and writes
// their solutions as classes. The random numbers are used only in the random branch, so the other probes are cheap.
static bool estSkip = false, estSave = false;
static bool useS = false; static int alphaP[16], piR[16];
struct Cell { int r, x; };
static bool assignOrbit(int r, int x, int y, vector<Cell>& done) {
  int cr[8], cx[8], cy[8], k = 0;
  cr[k] = r; cx[k] = x; cy[k] = y; k++;
  for (int i = 1; i < gk; i++) { cr[k] = gtab[i][r]; cx[k] = gtab[i][x]; cy[k] = gtab[i][y]; k++; }
  if (useS) { for (int q = 0; q < 2; q++) { cr[k] = piR[cr[q]]; cx[k] = alphaP[cy[q]]; cy[k] = alphaP[cx[q]]; k++; } }
  for (int q = 0; q < k; q++) {
    if (asg[cr[q]][cx[q]]) { if (S[cr[q]][cx[q]] != cy[q]) return false; continue; }
    if (!as2(cr[q], cx[q], cy[q])) return false;
    done.push_back({cr[q], cx[q]});
  }
  return true;
}
static void undoOrbit(vector<Cell>& done) { for (int q = (int)done.size() - 1; q >= 0; q--) un2(done[q].r, done[q].x); done.clear(); }
static unsigned dom2(int r, int x) {
  unsigned full = (1u << n) - 1;
  unsigned a = ~(rowUsed[r] | colUsed[x]) & full;
  unsigned b = ~(rowUsed[tau[r]] | colUsed[tau[x]]) & full;
  return a & tauMask[b];
}
static void search() {
  nodes++;
  if ((nodes & 0xFFFFF) == 0) progress();
  int br = -1, bx = -1, bc = 99; unsigned bd = 0;
  bool row1 = filled[1] < n;
  for (int r = 1; r < n; r++) {
    if (row1 && r != 1) break;
    if (filled[r] == n) continue;
    for (int x = 1; x < n; x++) if (!asg[r][x]) {
      unsigned d = dom2(r, x); int c = __popcnt(d);
      if (c < bc) { bc = c; br = r; bx = x; bd = d; if (c == 0) return; }
    }
  }
  if (br < 0 && estD >= 0) { leaves++; Fact F(n, vector<int>(V));
    for (int j = 0; j < n; j++) for (int x = 0; x < n; x++) { F[j][2 * x] = 2 * S[j][x] + 1; F[j][2 * S[j][x] + 1] = 2 * x; }
    Canon c = canon(F); if (c.aut < 1) { printf("BAD SOLUTION\n"); exit(1); }
    if (estSave) { emit(); return; }
    pSol += kw; if (c.aut == 2) pSol2 += kw; sols++; return; }
  if (br < 0) { leaves++; emit(); return; }
  int ok[16], cnt = 0;
  for (int y = 0; y < n; y++) if (bd >> y & 1) ok[cnt++] = y;
  bool rnd1 = estD >= 0 && estRand && (row1 || estDepth < estD);
  if (rnd1 && !row1) estDepth++;
  if (estD >= 0 && !rnd1) { estRand = false; if (estSkip) return; }   // from here on: complete search
  if (rnd1) {
    int v = 0, vv[16];
    vector<Cell> dd; for (int q = 0; q < cnt; q++) { int y = ok[q]; if (assignOrbit(br, bx, y, dd)) vv[v++] = y; undoOrbit(dd); }
    if (!v) return; ok[0] = vv[rnd() % v]; cnt = 1; kw *= v;
  }
  vector<Cell> done; done.reserve(8);
  for (int q = 0; q < cnt; q++) {
    int y = ok[q];
    if (!assignOrbit(br, bx, y, done)) { undoOrbit(done); continue; }
    bool good = true;
    if (estD >= 0) { search(); undoOrbit(done); continue; }
    if (filled[1] == n) {
      bool justDone = false; for (auto& c : done) if (c.r <= gk) justDone = true;
      if (justDone) { for (int r = 1; r <= gk && good; r++) if (!leaderOK(r)) good = false;
        if (good) { topDone++; if (sliceP > 1 && (topDone - 1) % sliceP != sliceI) good = false;
          if (good && fullSym) { for (int r = 1; r <= gk && good; r++) if (!leaderFull(r)) good = false; if (good) fullDone++; if (countFull) good = false; } } }
    }
    if (good) for (auto& c : done) if (c.r > gk && filled[c.r] == n && !(fullSym ? leaderFull(c.r) : leaderOK(c.r))) { good = false; break; }
    if (good) search();
    undoOrbit(done);
  }
}
int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage: p1f_bip search|swap|merge n out.txt ... | p1f_bip canon n files...\n"); return 1; }
  n = atoi(argv[2]); V = 2 * n; m = (n - 1) / 2;
  if (!strcmp(argv[1], "canon")) {
    map<string, int> hist; long long tot = 0, side = 0, swp = 0, any = 0; unordered_set<string> seen; long long dup = 0;
    for (int q = 3; q < argc; q++) {
      vector<pair<int, Fact>> cl; readFile(argv[q], cl, true);
      for (auto& pr : cl) {
        Canon c = canon(pr.second); tot++;
        if (!seen.insert(c.key).second) dup++;
        if (c.aut != pr.first) printf("AUT MISMATCH file %d computed %d\n", pr.first, c.aut);
        if (c.invSide) side++; if (c.invSwap) swp++; if (c.invSide || c.invSwap) any++;
        char b[64]; snprintf(b, 64, "|Aut| %d side %s swap %s", c.aut, c.invSide ? "y" : "n", c.invSwap ? "y" : "n"); hist[b]++;
      }
    }
    printf("classes with |Aut|>1: %lld (duplicates %lld); with side-preserving involution %lld, with side-swapping involution %lld, with any involution %lld\n", tot, dup, side, swp, any);
    for (auto& h : hist) printf("  %s : %d\n", h.first.c_str(), h.second);
    return 0;
  }

  if (!strcmp(argv[1], "merge")) {   // merge n out.txt files... : each class once (canonical form), sorted by |Aut|, with its source files
    struct Rec { Canon c; unsigned src; };
    unordered_map<string, Rec> all; vector<long long> cnt, dist;
    for (int q = 4; q < argc; q++) {
      vector<pair<int, Fact>> cl; readFile(argv[q], cl, false); long long d = 0;
      for (auto& pr : cl) {
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {   // perfect?
          int v = 0, t = 0; do { v = pr.second[j][pr.second[i][v]]; t += 2; } while (v != 0 && t < V + 2);
          if (t != V) { printf("NOT PERFECT: file %s\n", argv[q]); return 1; } }
        Canon c = canon(pr.second);
        if (pr.first > 0 && c.aut != pr.first) printf("AUT MISMATCH file %d computed %d\n", pr.first, c.aut);
        Rec& r = all.emplace(c.key, Rec{c, 0}).first->second; if (!(r.src >> (q - 4) & 1)) d++; r.src |= 1u << (q - 4);
      }
      printf("source %d: %s: %zu records, %lld distinct classes\n", q - 3, argv[q], cl.size(), d);
    }
    vector<const Rec*> o; for (auto& e : all) o.push_back(&e.second);
    sort(o.begin(), o.end(), [](const Rec* a, const Rec* b) { return a->c.aut != b->c.aut ? a->c.aut > b->c.aut : a->c.key < b->c.key; });
    FILE* f = fopen(argv[3], "w"); if (!f) return 1; map<string, int> h; int k = 0;
    fprintf(f, "=== perfect 1-factorisations of K(%d,%d): %zu classes\n", n, n, o.size());
    for (auto* r : o) {
      string src; for (int q = 0; q < argc - 4; q++) if (r->src >> q & 1) src += (src.empty() ? "" : "+") + to_string(q + 1);
      fprintf(f, "#%d |Aut| = %d (side-inv %d, swap-inv %d, source %s)\n", ++k, r->c.aut, r->c.invSide, r->c.invSwap, src.c_str());
      for (int j = 0; j < n; j++) { for (int x = 0; x < V; x++) { int g = (unsigned char)r->c.key[j * V + x]; if (g > x) fprintf(f, "%d %d ", x, g); } fprintf(f, "\n"); }
      char b[96]; snprintf(b, 96, "|Aut| %5d side-inv %d swap-inv %d source %s", r->c.aut, r->c.invSide, r->c.invSwap, src.c_str()); h[b]++;
    }
    fclose(f); printf("merged: %zu classes in %s\n", o.size(), argv[3]);
    for (auto& e : h) printf("  %s : %d\n", e.first.c_str(), e.second);
    return 0;
  }

  if (!strcmp(argv[1], "swap")) {   // involution tau + a side-swapping symmetry s commuting with tau
    outF = fopen(argv[3], "w");
    tau[0] = 0; for (int q = 1; q < n; q += 2) { tau[q] = q + 1; tau[q + 1] = q; }
    for (int q = 0; q < n; q++) gtab[1][q] = tau[q];
    for (unsigned b = 0; b < (1u << n); b++) { unsigned t = 0; for (int y = 0; y < n; y++) if (b >> tau[y] & 1) t |= 1u << y; tauMask[b] = t; }
    for (int x = 0; x < n; x++) { S[0][x] = x; Sinv[0][x] = x; asg[0][x] = true; colUsed[x] = 1u << x; }
    rowUsed[0] = (1u << n) - 1; filled[0] = n;
    for (int r = 1; r < n; r++) { S[r][0] = r; Sinv[r][r] = 0; asg[r][0] = true; rowUsed[r] = 1u << r; colUsed[0] |= 1u << r; filled[r] = 1; }
    // all elements of C(tau)
    vector<vector<int>> all; { vector<int> pr(m); for (int q = 0; q < m; q++) pr[q] = q;
      do for (int fl = 0; fl < (1 << m); fl++) { vector<int> pi(n); pi[0] = 0;
        for (int q = 0; q < m; q++) { int src = 2 * q + 1, dst = 2 * pr[q] + 1; bool f = fl >> q & 1; pi[src] = f ? dst + 1 : dst; pi[src + 1] = f ? dst : dst + 1; }
        all.push_back(pi); } while (next_permutation(pr.begin(), pr.end())); }
    auto enc = [&](const vector<int>& g) { unsigned long long e = 0; for (int q = 0; q < n; q++) e = e * 16 + g[q]; return e; };
    auto mul = [&](const vector<int>& a, const vector<int>& b) { vector<int> c(n); for (int q = 0; q < n; q++) c[q] = a[b[q]]; return c; };  // a o b
    auto inv = [&](const vector<int>& a) { vector<int> c(n); for (int q = 0; q < n; q++) c[a[q]] = q; return c; };
    vector<int> id(n), tv(tau, tau + n); for (int q = 0; q < n; q++) id[q] = q;
    auto conjReps = [&](const vector<vector<int>>& cand, const vector<vector<int>>& grp) {
      unordered_set<unsigned long long> seen; vector<vector<int>> reps;
      for (auto& g : cand) { if (seen.count(enc(g))) continue; reps.push_back(g);
        for (auto& h : grp) seen.insert(enc(mul(mul(h, g), inv(h)))); }
      return reps; };
    vector<vector<int>> acand; for (auto& g : all) { auto g2 = mul(g, g); if (g2 == id || g2 == tv) acand.push_back(g); }
    auto areps = conjReps(acand, all);
    printf("C(tau) %zu elements; alpha candidates %zu, classes %zu\n", all.size(), acand.size(), areps.size());
    auto t0 = chrono::steady_clock::now(); T0 = Tlast = t0; useS = true; int pairs = 0;
    int startCls = argc > 4 ? atoi(argv[4]) : 0;
    for (auto& al : areps) {
      if ((int)(&al - &areps[0]) < startCls) continue;
      vector<vector<int>> Ca; for (auto& h : all) if (mul(h, al) == mul(al, h)) Ca.push_back(h);
      auto a2 = mul(al, al);
      vector<vector<int>> pc; for (auto& g : all) if (mul(g, g) == a2) pc.push_back(g);
      auto preps = conjReps(pc, Ca);
      for (auto& pr : preps) {
        pairs++;
        for (int q = 0; q < n; q++) { alphaP[q] = al[q]; piR[q] = pr[q]; }
        for (int r = 0; r < 16; r++) Cg[r].clear();
        for (auto& h : Ca) if (mul(h, pr) == mul(pr, h)) for (int r = 1; r < n; r++) if (h[r] == 1) Cg[r].push_back(h);
        size_t before = found.size(); long long nb = nodes;
        vector<Cell> pre; bool ok = true;
        for (int r = 1; r < n && ok; r++) ok = assignOrbit(r, 0, r, pre);
        if (ok) search();
        undoOrbit(pre);
        printf("alpha-class %zu pi %d: nodes %lld, new classes %zu (total %zu), %.1f s\n", (size_t)(&al - &areps[0]), pairs, nodes - nb, found.size() - before, found.size(),
          chrono::duration<double>(chrono::steady_clock::now() - t0).count());
        fflush(stdout);
      }
    }
    map<int, int> ah; for (auto& f : found) ah[f.second.aut]++;
    printf("n=%d swap case: %d (alpha, pi) pairs, classes %zu\n", n, pairs, found.size());
    for (auto& h : ah) printf("  |Aut| %d : %d\n", h.first, h.second);
    fclose(outF); return 0;
  }
  // search
  outF = fopen(argv[3], "w");
  if (getenv("P1F_K")) { gk = atoi(getenv("P1F_K")); m = (n - 1) / gk; }
  if (getenv("P1F_V4")) { v4 = true; gk = 4; m = (n - 1) / 4; }
  if ((n - 1) % gk) { printf("n-1 is not a multiple of the group order\n"); return 1; }
  if (getenv("P1F_SLICE")) sscanf(getenv("P1F_SLICE"), "%d/%d", &sliceI, &sliceP);
  tau[0] = 0; for (int q = 0; q < m; q++) for (int i = 0; i < gk; i++) tau[gk * q + 1 + i] = gk * q + 1 + shift(i, 1);
  for (int e = 1; e < gk && e < 4; e++) { gtab[e][0] = 0; for (int q = 0; q < m; q++) for (int i = 0; i < gk; i++) gtab[e][gk * q + 1 + i] = gk * q + 1 + shift(i, e); }
  if (gk > 4) { printf("group order above 4 is not supported\n"); return 1; }
  for (int x = 0; x < n; x++) { S[0][x] = x; Sinv[0][x] = x; asg[0][x] = true; colUsed[x] = 1u << x; }
  rowUsed[0] = (1u << n) - 1;
  buildC(); if (getenv("P1F_FULLSYM")) { fullSym = true; buildN(); }
  T0 = Tlast = chrono::steady_clock::now(); auto t0 = T0;
  for (unsigned b = 0; b < (1u << n); b++) { unsigned t = 0; for (int y = 0; y < n; y++) if (b >> tau[y] & 1) t |= 1u << y; tauMask[b] = t; }
  filled[0] = n;
  for (int r = 1; r < n; r++) { S[r][0] = r; Sinv[r][r] = 0; asg[r][0] = true; rowUsed[r] = 1u << r; colUsed[0] |= 1u << r; filled[r] = 1; }
  if (getenv("P1F_EST")) {
    estD = atoi(getenv("P1F_EST")); double lim = getenv("P1F_SEC") ? atof(getenv("P1F_SEC")) : 60;
    rnd.seed(getenv("P1F_SEED") ? atoi(getenv("P1F_SEED")) : 1); double a = 0, a2 = 0, b = 0, wn = 0; long long T = 0, hit = 0;
    if (const char* s = getenv("P1F_REPLAY")) {
      vector<long long> want; long long v; int used; while (sscanf(s, "%lld%n", &v, &used) == 1) { want.push_back(v); s += used; }
      estSave = true;
      for (long long k : want) for (; T < k; ) { T++; estSkip = T < k; kw = 1; estDepth = 0; estRand = true; search(); }
      printf("replayed %zu probes: %lld solutions, %zu classes\n", want.size(), sols, found.size()); fclose(outF); return 0;
    }
    for (;;) {
      if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() > lim) break;   // tested between probes only
      kw = 1; pSol = pSol2 = 0; estDepth = 0; estRand = true; long long n0 = nodes; search(); wn += kw * (nodes - n0);
      T++; a += pSol; a2 += pSol * pSol; b += pSol2; if (pSol > 0) hit++;
      if (pSol > 0) fprintf(outF, "%lld %.6g %.6g\n", T, pSol, pSol2); }
    fprintf(outF, "T %lld sum %.10g sum2 %.10g sumAut2 %.10g hits %lld sols %lld nodes %lld weightedNodes %.6g\n", T, a, a2, b, hit, sols, nodes, wn);
    fclose(outF); return 0;
  }
  search();
  double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  map<int, int> ah; long long side = 0, swp = 0; for (auto& f : found) { ah[f.second.aut]++; if (f.second.invSide) side++; if (f.second.invSwap) swp++; }
  printf("n=%d: nodes %lld, first-pair reps %lld, solutions %lld, classes %zu (side-inv %lld, also swap-inv %lld), %.1f s\n", n, nodes, topDone, sols, found.size(), side, swp, sec);
  if (fullSym) printf("full symmetry: %lld first pairs searched\n", fullDone);
  for (auto& h : ah) printf("  |Aut| %d : %d\n", h.first, h.second);
  fclose(outF);
}
