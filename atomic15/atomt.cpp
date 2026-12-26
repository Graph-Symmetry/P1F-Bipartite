// Atomic Latin squares of order n with an autotopism of prime order p without fixed rows (n = 0 mod p, or p = n).
// One block type (which cycles meet in which cycle) from each class under renaming is searched.
//   atomt n p search out.txt [i P SD]   part i of P, split at depth SD;   atomt n p est D sec seed
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <chrono>
#include <random>
#include <intrin.h>
using namespace std;
static int n, V, m, tau[16];
static unsigned FULL;
typedef vector<vector<int>> Sq;      // Sq[r][x] = y

// ---------- canonical form of one 1-factorisation (rows = factors); key and |Aut| ----------
static pair<string, int> canon(const Sq& S) {
  vector<vector<int>> F(n, vector<int>(V)); static int fo[64][64];
  for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) { F[r][2 * x] = 2 * S[r][x] + 1; F[r][2 * S[r][x] + 1] = 2 * x; }
  for (int k = 0; k < n; k++) for (int v = 0; v < V; v++) fo[v][F[k][v]] = k;
  vector<int> best(n * V, 1 << 30), cur(n * V), lab(V), linv(V); int cnt = 0; bool have = false;
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) for (int s = 0; s < V; s++) {
    int v = s, t = 0;
    do { lab[v] = t++; v = F[i][v]; lab[v] = t++; v = F[j][v]; } while (v != s && t < V);
    if (t != V || v != s) return {"", 0};                       // not perfect
    for (int u = 0; u < V; u++) linv[lab[u]] = u;
    int cmp = have ? 0 : -1, pos = 0;
    for (int p = 1; p < V && cmp <= 0; p += 2) { int k = fo[s][linv[p]];
      for (int x = 0; x < V; x++, pos++) { int g = lab[F[k][linv[x]]]; cur[pos] = g;
        if (cmp == 0) { if (g < best[pos]) cmp = -1; else if (g > best[pos]) { cmp = 1; break; } } } }
    if (cmp > 0) continue;
    if (cmp < 0) { best = cur; cnt = 0; have = true; }
    cnt++;
  }
  string k(n * V, 0); for (int q = 0; q < n * V; q++) k[q] = (char)best[q];
  return {k, cnt};
}
// main class key = the three keys, sorted; empty when not atomic
static string mainKey(const Sq& S, string& auts) {
  Sq C(n, vector<int>(n)), Y(n, vector<int>(n));
  for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) { C[x][r] = S[r][x]; Y[S[r][x]][x] = r; }
  vector<pair<string, int>> k = {canon(S), canon(C), canon(Y)}; auts.clear();
  for (auto& e : k) { if (!e.second) return ""; }
  sort(k.begin(), k.end()); string s; for (auto& e : k) { s += e.first; auts += (auts.empty() ? "" : ",") + to_string(e.second); }
  return s;
}

// ---------- state ----------
// view 0: lines = rows, fwd[r][x]=y, bwd[r][y]=x; view 1: lines = columns, fwd[x][r]=y, bwd[x][y]=r;
// view 2: lines = symbols, fwd[y][x]=r, bwd[y][r]=x
static signed char fwd[3][16][16], bwd[3][16][16];
typedef unsigned short u16;
alignas(32) static u16 rowSym[16], rowCol[16], colSym[16], colRow[16], symRow[16], symCol[16];
alignas(32) static u16 bRX[16][16], bRY[16][16], bXY[16][16];         // forbidden: they would close a short cycle
struct Tr { signed char r, x, y; };
static Tr banT[8000], setT[400]; static int nb = 0, ns = 0;
static long long nodes, sols; static const bool oneView = getenv("VIEWS") != nullptr;

static const bool noBan = getenv("NOBAN") != nullptr;
static inline void banAll(int v, int l, int q, int z);
static inline void ban(int v, int l, int q, int z) { if (!noBan) banAll(v, l, q, z); }
static inline void banAll(int v, int l, int q, int z) {
  int r, x, y; if (v == 0) { r = l; x = q; y = z; } else if (v == 1) { x = l; r = q; y = z; } else { y = l; x = q; r = z; }
  if (bRX[r][x] >> y & 1) return;
  bRX[r][x] |= 1u << y; bRY[r][y] |= 1u << x; bXY[x][y] |= 1u << r; banT[nb++] = {(signed char)r, (signed char)x, (signed char)y};
}
// Two lines a, b of one view form paths on the 2n points (q, and z+16). oth = the other end of the path that ends here
// (the point itself when it has no edge). A path with ends of different kind has its two end edges on the same line,
// so one entry of the other line would close it: that entry is forbidden, unless the path contains all points.
static unsigned char oth[3][16][16][32];                       // a < b
static int cnt[3][16];                                         // entries on a line
static unsigned char endT[30000]; static int ne = 0;
static inline void link(int v, int a, int q, int z) {
  int ca = ++cnt[v][a]; const signed char *fa = fwd[v][a]; unsigned char* e = endT + ne;
  for (int b = 0; b < n; b++) if (b != a) {
    unsigned char* o = a < b ? oth[v][a][b] : oth[v][b][a];
    int e1 = o[q], e2 = o[z + 16]; *e++ = e1; *e++ = e2; o[e1] = e2; o[e2] = e1;
    if (!((e1 ^ e2) & 16) || ca + cnt[v][b] >= 2 * n - 1) continue;
    if (e1 & 16) swap(e1, e2);
    ban(v, fa[e1] >= 0 ? b : a, e1, e2 & 15);
  }
  ne += 2 * (n - 1);
}
static inline void unlink(int v, int a, int q, int z) {
  cnt[v][a]--; ne -= 2 * (n - 1); const unsigned char* e = endT + ne;
  for (int b = 0; b < n; b++) if (b != a) { unsigned char* o = a < b ? oth[v][a][b] : oth[v][b][a]; o[e[0]] = q; o[e[1]] = z + 16; o[q] = e[0]; o[z + 16] = e[1]; e += 2; }
}
static bool put(int r, int x, int y) {
  if (rowSym[r] >> y & 1 || rowCol[r] >> x & 1 || colSym[x] >> y & 1 || bRX[r][x] >> y & 1) return false;
  fwd[0][r][x] = y; bwd[0][r][y] = x; fwd[1][x][r] = y; bwd[1][x][y] = r; fwd[2][y][x] = r; bwd[2][y][r] = x;
  rowSym[r] |= 1u << y; rowCol[r] |= 1u << x; colSym[x] |= 1u << y; colRow[x] |= 1u << r; symRow[y] |= 1u << r; symCol[y] |= 1u << x;
  setT[ns++] = {(signed char)r, (signed char)x, (signed char)y};
  link(0, r, x, y); if (!oneView) { link(1, x, r, y); link(2, y, x, r); }
  return true;
}
static void undo(int s0, int b0) {
  while (nb > b0) { Tr t = banT[--nb]; bRX[t.r][t.x] &= ~(1u << t.y); bRY[t.r][t.y] &= ~(1u << t.x); bXY[t.x][t.y] &= ~(1u << t.r); }
  while (ns > s0) { Tr t = setT[--ns]; int r = t.r, x = t.x, y = t.y;
    if (!oneView) { unlink(2, y, x, r); unlink(1, x, r, y); } unlink(0, r, x, y);
    fwd[0][r][x] = bwd[0][r][y] = fwd[1][x][r] = bwd[1][x][y] = fwd[2][y][x] = bwd[2][y][r] = -1;
    rowSym[r] &= ~(1u << y); rowCol[r] &= ~(1u << x); colSym[x] &= ~(1u << y); colRow[x] &= ~(1u << r); symRow[y] &= ~(1u << r); symCol[y] &= ~(1u << x); }
}
// invariant: for every line of each view the sorted cycle types with the other lines
static string invKey(const Sq& S) {
  vector<string> V3; for (int v = 0; v < 3; v++) { Sq A(n, vector<int>(n)), I(n, vector<int>(n));
    for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) { int y = S[r][x]; if (v == 0) A[r][x] = y; if (v == 1) A[x][r] = y; if (v == 2) A[y][r] = x; }
    for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) I[r][A[r][x]] = x;
    vector<string> R; for (int a = 0; a < n; a++) { vector<string> q; for (int b = 0; b < n; b++) if (a != b) { string c; unsigned s = 0; for (int x = 0; x < n; x++) if (!(s >> x & 1)) { int l = 0, z = x; do { s |= 1u << z; z = I[b][A[a][z]]; l++; } while (z != x); c += (char)('a' + l); } sort(c.begin(), c.end()); q.push_back(c); } sort(q.begin(), q.end()); string w; for (auto& c : q) w += c + "."; R.push_back(w); }
    sort(R.begin(), R.end()); string w; for (auto& c : R) w += c + "|"; V3.push_back(w); }
  sort(V3.begin(), V3.end()); return V3[0] + "/" + V3[1] + "/" + V3[2]; }
// one line at a time with AVX2: 16 cells, number of candidates of each, the first smallest one
alignas(32) static const u16 BIT[16] = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768};
static inline int lineMin(const u16* bans, const u16* other, unsigned own, unsigned done, int& at, unsigned& d) {
  const __m256i lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4), lo = _mm256_set1_epi8(15);
  __m256i w = _mm256_or_si256(_mm256_or_si256(_mm256_load_si256((const __m256i*)bans), _mm256_load_si256((const __m256i*)other)), _mm256_set1_epi16((short)own));
  w = _mm256_andnot_si256(w, _mm256_set1_epi16((short)FULL));
  __m256i c = _mm256_add_epi8(_mm256_shuffle_epi8(lut, _mm256_and_si256(w, lo)), _mm256_shuffle_epi8(lut, _mm256_and_si256(_mm256_srli_epi16(w, 4), lo)));
  c = _mm256_and_si256(_mm256_add_epi16(c, _mm256_srli_epi16(c, 8)), _mm256_set1_epi16(255));
  __m256i bit = _mm256_load_si256((const __m256i*)BIT), f = _mm256_cmpeq_epi16(_mm256_and_si256(_mm256_set1_epi16((short)(done | ~FULL)), bit), bit);
  c = _mm256_or_si256(c, _mm256_and_si256(f, _mm256_set1_epi16(255)));
  __m128i a = _mm256_castsi256_si128(c), b = _mm256_extracti128_si256(c, 1), ma = _mm_minpos_epu16(a), mb = _mm_minpos_epu16(b);
  unsigned va = _mm_cvtsi128_si32(ma), vb = _mm_cvtsi128_si32(mb); int m0 = va & 0xffff, m1 = vb & 0xffff;
  if (m0 <= m1) at = va >> 16; else { at = (vb >> 16) + 8; m0 = m1; }
  d = FULL & ~(bans[at] | other[at] | own); return m0;
}
// ---- version with block types: n = m p, tau moves all rows, columns and symbols in m cycles of length p ----
// N[R][C][S] = number of tau-orbits of entries with row cycle R, column cycle C, symbol cycle S; every line sum of N is p.
// One N from each class under renaming of cycles and exchange of roles is searched. Then only rotations of the cycles
// and powers of tau are left. A value in an untouched cycle is only tried for its first element. The multipliers
// (position i of every cycle -> k i mod p) map tau to a power of tau. As long as all entries are orbits of (0,0,0) positions
// they keep the partial square (mfix): then a cell with positions 0, 0 is taken and the values at positions 1..p-1 of a
// cycle are equivalent, only position 1 is tried.
// VIEWS=1 (test): only the rows must form a perfect 1-factorisation (then only columns and symbols are exchanged).
static int gp, m1, NT[8][8][8], used3[8][8][8];
static const bool rowsOnly = getenv("VIEWS") != nullptr;
static vector<vector<int>> types;
static void makeTypes() {
  int m = m1, M = m * m * m; vector<int> N(M, 0); set<vector<int>> seen; vector<vector<int>> P; vector<int> p(m); for (int i = 0; i < m; i++) p[i] = i;
  do P.push_back(p); while (next_permutation(p.begin(), p.end()));
  int ro[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}; long long all = 0;
  auto at = [&](int a, int b, int c) -> int& { return N[(a * m + b) * m + c]; };
  auto go = [&](auto&& self, int q) -> void {
    if (q == M) { all++; if (seen.count(N)) return; types.push_back(N); vector<int> K(M); int e[3];
      for (int t = 0; t < (rowsOnly ? 2 : 6); t++) for (auto& a : P) for (auto& b : P) for (auto& c : P) {
        for (int i = 0; i < M; i++) { e[0] = a[i / m / m]; e[1] = b[i / m % m]; e[2] = c[i % m]; K[(e[ro[t][0]] * m + e[ro[t][1]]) * m + e[ro[t][2]]] = N[i]; } seen.insert(K); }
      return; }
    int a = q / m / m, b = q / m % m, c = q % m, lo = 0, hi = gp, s1 = 0, s2 = 0, s3 = 0;
    for (int i = 0; i < c; i++) s1 += at(a, b, i); for (int i = 0; i < b; i++) s2 += at(a, i, c); for (int i = 0; i < a; i++) s3 += at(i, b, c);
    hi = min(gp - s1, min(gp - s2, gp - s3)); if (c == m - 1) lo = max(lo, gp - s1); if (b == m - 1) lo = max(lo, gp - s2); if (a == m - 1) lo = max(lo, gp - s3);
    for (int v = lo; v <= hi; v++) { N[q] = v; self(self, q + 1); } N[q] = 0; };
  go(go, 0); printf("block types %lld, up to renaming %zu\n", all, types.size());
}
static inline int nx(int v) { return v % gp == gp - 1 ? v - gp + 1 : v + 1; }
static void full(int R, int C, int S) { for (int r = R * gp; r < R * gp + gp; r++) for (int x = C * gp; x < C * gp + gp; x++) for (int y = S * gp; y < S * gp + gp; y++) if (fwd[0][r][x] != y) banAll(0, r, x, y); }
static bool step(int r, int x, int y) {
  int R = r / gp, C = x / gp, S = y / gp;
  for (int q = 0; q < gp; q++) { if (!put(r, x, y)) return false; used3[R][C][S]++; r = nx(r); x = nx(x); y = nx(y); }
  if (used3[R][C][S] == gp * NT[R][C][S]) full(R, C, S);
  return true;
}
static void undoT(int s0, int b0) {                            // a refused triple is not in setT, so the counts agree
  for (int i = s0; i < ns; i++) used3[setT[i].r / gp][setT[i].x / gp][setT[i].y / gp]--;
  undo(s0, b0);
}
static map<string, string> found; static FILE* outF;
static void emit() {
  sols++; Sq S(n, vector<int>(n)); for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) S[r][x] = fwd[0][r][x];
  string au, k; if (rowsOnly) { auto c = canon(S); if (c.second) { k = c.first; au = to_string(c.second); } } else k = mainKey(S, au);
  if (noBan) { k = invKey(S); if (found.emplace(k, "").second && outF) fprintf(outF, "%s\n", k.c_str()); return; }
  if (k.empty()) { printf("ERROR: a solution is not atomic\n"); exit(1); }
  if (!found.emplace(k, au).second) return;
  printf("FOUND: class %zu, |Aut| %s\n", found.size(), au.c_str()); fflush(stdout);
  if (!outF) return;
  fprintf(outF, "#%zu |Aut| = %s\n", found.size(), au.c_str());
  for (auto& w : S) { for (int y : w) fprintf(outF, "%d ", y); fprintf(outF, "\n"); } fflush(outF);
}
static bool mfix = true, mcell = false;                          // mcell: the chosen cell has positions 0, 0
static int choose(int& kind, int& a, int& b, unsigned& d) {
  unsigned nz = 0; if (mfix) for (int v = 0; v < n; v++) if (v % gp) nz |= 1u << v;
 again:;
  int bc = 99, at = 0, bs = 1 << 30; unsigned w = 0;
  for (int l = 0; l < n; l += gp) for (int k = 0; k < 3; k++) {
    const u16 *bans = k == 0 ? bRX[l] : k == 1 ? bRY[l] : bXY[l], *other = k == 0 ? colSym : k == 1 ? symCol : symRow;
    unsigned own = k == 0 ? rowSym[l] : k == 1 ? rowCol[l] : colRow[l], done = k == 0 ? rowCol[l] : k == 1 ? rowSym[l] : colSym[l];
    int c = lineMin(bans, other, own, done | nz, at, w); if (c >= 99) continue;
    if (c == 0) return 0;
    int open = n - __popcnt(done), s = c * 4096;
    if (c >= 2) s = 2 * 4096 + (k == 2) * 2048 + open * 32 + c;
    if (s < bs) { bs = s; bc = c; kind = k; a = l; b = at; d = w; } }
  if (bc == 99 && nz) { nz = 0; goto again; }
  if (bc == 99) return -1;
  mcell = nz != 0;
  const u16* t = kind == 0 ? symCol : kind == 1 ? colSym : rowSym;
  for (int v = 0; v < n; v += gp) if (!t[v]) d &= ~(((1u << gp) - 2) << v);
  if (mcell) for (int v = 0; v < n; v += gp) d &= ~(((1u << gp) - 4) << v);
  return bc;
}
static inline bool stepK(int k, int a, int b, int c) { return k == 0 ? step(a, b, c) : k == 1 ? step(a, c, b) : step(c, a, b); }
static int SD = -1, PI = 0, PP = 1; static long long leaf = 0;
static void search(int dep) {
  if (dep == SD && leaf++ % PP != PI) return;
  nodes++; int k, a, b; unsigned d; int c = choose(k, a, b, d);
  if (!c) return; if (c < 0) { if (dep < SD && PI) return; emit(); return; }
  int s0 = ns, b0 = nb; unsigned long i; bool mf = mfix, mc = mcell;
  while (d) { _BitScanForward(&i, d); d &= d - 1; mfix = mf && mc && i % gp == 0; if (stepK(k, a, b, i)) search(dep + 1); undoT(s0, b0); }
  mfix = mf;
}
static bool start(int q) {
  mfix = true;
  int m = m1, bR = 0, bC = 0, bS = 0, bn = 99; bool ok = true;
  for (int i = 0; i < m * m * m; i++) { int v = types[q][i]; NT[i / m / m][i / m % m][i % m] = v; if (v && v < bn) { bn = v; bR = i / m / m; bC = i / m % m; bS = i % m; } }
  for (int R = 0; R < m; R++) for (int C = 0; C < m; C++) for (int S = 0; S < m; S++) if (!NT[R][C][S]) full(R, C, S);
  return step(bR * gp, bC * gp, bS * gp);
}
static mt19937_64 rnd;
int main(int argc, char** argv) {
  if (argc < 5) { printf("atomt n p search out.txt [i P SD] | atomt n p est D sec seed\n"); return 1; }
  n = atoi(argv[1]); gp = atoi(argv[2]); m1 = n / gp; V = 2 * n; FULL = (1u << n) - 1; if (n % gp) return 1;
  auto t0 = chrono::steady_clock::now(); auto sec = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
  for (auto& v : oth) for (auto& a : v) for (auto& b : a) for (int q = 0; q < 32; q++) b[q] = q;
  memset(fwd, -1, sizeof fwd); memset(bwd, -1, sizeof bwd); makeTypes();
  if (!strcmp(argv[3], "search")) {
    if (argc > 7) { PI = atoi(argv[5]); PP = atoi(argv[6]); SD = atoi(argv[7]); } outF = fopen(argv[4], "w");
    for (size_t q = 0; q < types.size(); q++) { if (start((int)q)) search(0); undoT(0, 0); }
    printf("n=%d p=%d types part %d/%d: starts %lld, nodes %lld, solutions %lld, classes %zu, %.1f s\n", n, gp, PI, PP, leaf, nodes, sols, found.size(), sec());
    return 0;
  }
  int D = atoi(argv[4]); double lim = atof(argv[5]); rnd.seed(atoi(argv[6])); double a = 0, a2 = 0, mx = 0; long long T = 0;
  while (sec() < lim) {
    double w = (double)types.size(), W = 0; T++; bool dead = !start(rnd() % types.size());
    for (int q = 0; q < D && !dead; q++) {
      int k, x, y; unsigned d; int c = choose(k, x, y, d); W += w; nodes++;
      if (c < 0) { emit(); dead = true; break; }
      bool mc = mcell; int o[16], v = 0, s2 = ns, b2 = nb; unsigned long i; if (!c) d = 0;
      while (d) { _BitScanForward(&i, d); d &= d - 1; if (stepK(k, x, y, i)) o[v++] = i; undoT(s2, b2); }
      if (!v) { dead = true; break; }
      w *= v; int z = o[rnd() % v]; stepK(k, x, y, z); mfix = mfix && mc && z % gp == 0;
    }
    if (!dead) { long long n0 = nodes; search(0); W += w * (nodes - n0); }
    a += W; a2 += W * W; mx = max(mx, W); undoT(0, 0);
  }
  double mu = a / T, se = sqrt(max(0., a2 / T - mu * mu) / T);
  printf("n=%d p=%d types D=%d: probes %lld, %.3g nodes/s | search size %.4g +- %.2g nodes, max probe share %.2f, solutions %lld\n", n, gp, D, T, nodes / sec(), mu, se, mx / a, sols);
  return 0;
}
