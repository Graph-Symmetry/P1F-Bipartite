// Atomic Latin squares of odd order n with a symmetry. Three cases, see README.md:
//   side   (default)   autotopism tau of order 2. tau fixes row 0, column 0 and symbol 0 and acts in the same way on rows,
//                      columns and symbols; row 0 and column 0 are the identity (normal form of ../METHOD.md).
//   swap   (PAIRS=1)   symmetry of order 2 that exchanges columns and symbols and fixes one row: row 0 is the identity,
//                      rows 2i-1 and 2i are inverse to each other, row 1 is x -> x+1 (possible: it is an n-cycle).
//   rotate (ROT=1)     symmetry of order 3 that rotates rows, columns and symbols: L(x,y)=z => L(y,z)=x.
// Usage:
//   atomic search n out.txt [i P]      complete search (part i of P: starts number i, i+P, ...)
//   atomic est n D sec seed            estimate of the number of nodes: random start, D random levels, then complete
//   atomic merge n out.txt files...    all squares of the files, each main class once, with the places it is found
//   atomic known n list.txt            the atomic squares in a list of ../classes
//   atomic rows n x                    side: only compute the starts (rows<n>.txt)
// Starts and duplicates:
//   side: row 1, which must be the smallest over all rows, columns and symbols (all six conjugates) and C(tau).
//   swap: the pairs of values that the inverse rows have in column 0; this pairing must be the smallest over all columns
//         and all choices of row 1.
//   rotate: the diagonal d(x) = L(x,x), all maps up to renaming, from diagonals.py (rot<n>.txt). When d is the identity,
//         row 0 is fixed too, one start for each cycle type. The square must not become smaller (cells in a fixed order)
//         under the renamings that keep the start, also combined with the transpose.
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
static long long nodes, sols;

static inline void ban(int v, int l, int q, int z) {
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
  link(0, r, x, y); link(1, x, r, y); link(2, y, x, r);
  return true;
}
static void undo(int s0, int b0) {
  while (nb > b0) { Tr t = banT[--nb]; bRX[t.r][t.x] &= ~(1u << t.y); bRY[t.r][t.y] &= ~(1u << t.x); bXY[t.x][t.y] &= ~(1u << t.r); }
  while (ns > s0) { Tr t = setT[--ns]; int r = t.r, x = t.x, y = t.y;
    unlink(2, y, x, r); unlink(1, x, r, y); unlink(0, r, x, y);
    fwd[0][r][x] = bwd[0][r][y] = fwd[1][x][r] = bwd[1][x][y] = fwd[2][y][x] = bwd[2][y][r] = -1;
    rowSym[r] &= ~(1u << y); rowCol[r] &= ~(1u << x); colSym[x] &= ~(1u << y); colRow[x] &= ~(1u << r); symRow[y] &= ~(1u << r); symCol[y] &= ~(1u << x); }
}
// Is a line (a permutation w, w[0] = its index, -1 = not known yet) after some element pi of C(tau) surely smaller than
// row 1? pi is built step by step: position x of the new line is column q = pi^-1(x) (a branch when it is still free),
// its value is pi(w[q]); a free value gets the smallest free name, every other name would give a larger line.
struct Pi { signed char pi[16], inv[16]; int nxt; };           // names 1..nxt-1 are used (nxt is odd)
static bool smaller(const signed char* w, int x, const Pi& P0) {
  Pi P = P0; const signed char* T = fwd[0][1];
  for (; x < n; x++) {
    int q = P.inv[x];
    if (q < 0) {                                               // here x == P.nxt
      for (int c = 1; c < n; c++) if (P.pi[c] < 0) { Pi R = P; R.pi[c] = x; R.pi[tau[c]] = x + 1; R.inv[x] = c; R.inv[x + 1] = tau[c]; R.nxt = x + 2; if (smaller(w, x, R)) return true; }
      return false;
    }
    int v = w[q]; if (v < 0) return false;
    if (P.pi[v] < 0) { P.pi[v] = P.nxt; P.pi[tau[v]] = P.nxt + 1; P.inv[P.nxt] = v; P.inv[P.nxt + 1] = tau[v]; P.nxt += 2; }
    if (P.pi[v] != T[x]) return P.pi[v] < T[x];
  }
  return false;
}
static bool oneOK(const signed char* w) {
  int r = w[0]; if (r < 0) return true;
  Pi P; memset(&P, -1, sizeof P); P.pi[0] = P.inv[0] = 0; P.pi[r] = 1; P.pi[tau[r]] = 2; P.inv[1] = r; P.inv[2] = tau[r]; P.nxt = 3;
  return !smaller(w, 1, P);
}
static bool symOK(int y) {
  signed char p[16], i[16]; memset(p, -1, 16); memset(i, -1, 16);
  for (int x = 0; x < n; x++) { int r = fwd[2][y][x], v = r < 0 ? -1 : bwd[2][0][r]; p[x] = v; if (v >= 0) i[v] = x; }
  return oneOK(p) && oneOK(i);
}
static const bool pairs = getenv("PAIRS") != nullptr;
static const bool rot = getenv("ROT") != nullptr;
struct Gel { signed char g[16], gi[16]; bool anti; };
static vector<Gel> grpS; static vector<pair<int, int>> cellO;  // ROT: symmetries of the start, order of the free cells
static const size_t GMAX = 200;                                // at most so many symmetries are used
static bool rotOK() {
  for (auto& e : grpS) for (auto& c : cellO) {
    int a = fwd[0][c.first][c.second]; if (a < 0) break;
    int x = e.gi[c.first], y = e.gi[c.second], b = e.anti ? fwd[0][y][x] : fwd[0][x][y]; if (b < 0) break;
    b = e.g[b]; if (b < a) return false; if (b > a) break;
  }
  return true;
}
static void rotGroup() {                                       // renamings that keep the partial square (all, or a sample)
  grpS.clear(); cellO.clear();
  vector<Gel> all; Gel e; bool used[16];
  auto L = [&](int x, int y) { return e.anti ? fwd[0][y][x] : fwd[0][x][y]; };
  auto dfs = [&](auto&& self, int k) -> void {
    if (all.size() >= 100000) return;
    if (k == n) { bool id = !e.anti; for (int q = 0; q < n; q++) { e.gi[e.g[q]] = q; if (e.g[q] != q) id = false; } if (!id) all.push_back(e); return; }
    for (int v = 0; v < n; v++) if (!used[v]) {
      e.g[k] = v; bool ok = true;
      for (int i = 0; i <= k && ok; i++) for (int t = 0; t < 2 && ok; t++) {
        int x = t ? k : i, y = t ? i : k, a = fwd[0][x][y], b = L(e.g[x], e.g[y]);
        if ((a < 0) != (b < 0) || (a >= 0 && a <= k && e.g[a] != b) || (a > k && used[b])) ok = false; }
      if (ok) { used[v] = true; self(self, k + 1); used[v] = false; }
    } };
  for (int t = 0; t < 2; t++) { e.anti = t; memset(used, 0, sizeof used); dfs(dfs, 0); }
  // a filled cell whose value has a larger name than its place is only tested by the value: test everything again
  for (auto& f : all) { e = f; bool ok = true; for (int x = 0; x < n && ok; x++) for (int y = 0; y < n; y++) { int a = fwd[0][x][y], b = L(e.g[x], e.g[y]); if (a < 0 ? b >= 0 : b != e.g[a]) { ok = false; break; } } if (ok) grpS.push_back(f); }
  if (grpS.size() > GMAX) { vector<Gel> k; for (size_t q = 0; q < GMAX; q++) k.push_back(grpS[q * grpS.size() / GMAX]); grpS = k; }
  vector<int> o(n); for (int q = 0; q < n; q++) o[q] = q;
  stable_sort(o.begin(), o.end(), [](int a, int b) { return __popcnt(rowCol[a]) > __popcnt(rowCol[b]); });
  for (int r : o) for (int x = 0; x < n; x++) if (fwd[0][r][x] < 0) cellO.push_back({r, x});
}
static int par0[16];                                           // PAIRS: the pairing in column 0
static bool baseOK(int b, int x) {                             // PAIRS: row b as row 1, column x as column 0
  int L[16], k = 0, z = x; do { L[z] = k++; z = fwd[0][b][z]; } while (z != x);
  signed char par[16]; memset(par, -1, 16);
  auto add = [&](int r) { int c = fwd[0][r][x], d = fwd[0][r + 1][x]; if (c >= 0 && d >= 0) { par[L[c]] = L[d]; par[L[d]] = L[c]; } };
  for (int r = 3; r < n; r += 2) add(r);
  if (b > 2) add(1);
  par[1] = n - 1; par[n - 1] = 1;
  for (int q = 2; q < n - 1; q++) { if (par[q] < 0) return true; if (par[q] < par0[q]) return false; if (par[q] > par0[q]) return true; }
  return true;
}
static bool pairStep(int r, int x, int y) {
  if (!put(r, x, y) || !put(tau[r], y, x)) return false;
  int nx = 0, cx[2]; cx[nx++] = x; cx[nx++] = y;
  for (int q = 0; q < nx; q++) for (int b = 1; b < n; b++) if (rowSym[b] == FULL && !baseOK(b, cx[q])) return false;
  if (rowSym[r] == FULL) for (int c = 0; c < n; c++) if (!baseOK(r, c) || !baseOK(tau[r], c)) return false;
  return true;
}
static bool step(int r, int x, int y) {
  if (rot) return put(r, x, y) && put(x, y, r) && put(y, r, x) && rotOK();
  if (pairs) return pairStep(r, x, y);                        // one orbit of entries, then the tests of finished lines
  if (!put(r, x, y) || !put(tau[r], tau[x], tau[y])) return false;
  if (rowSym[1] != FULL) return true;
  if (!(oneOK(fwd[0][r]) && oneOK(bwd[0][r]))) return false;
  if (x && !(oneOK(fwd[1][x]) && oneOK(bwd[1][x]))) return false;
  if (y) return symOK(y);
  for (int s = 1; s < n; s += 2) if (!symOK(s)) return false;
  return true;
}
static map<string, string> found; static FILE* outF;
static void emit() {
  sols++; Sq S(n, vector<int>(n)); for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) S[r][x] = fwd[0][r][x];
  string au, k = mainKey(S, au);
  if (k.empty()) { printf("ERROR: a solution is not atomic\n"); exit(1); }
  if (!found.emplace(k, au).second || !outF) return;
  fprintf(outF, "#%zu |Aut| of the three 1-factorisations = %s\n", found.size(), au.c_str());
  for (auto& w : S) { for (int y : w) fprintf(outF, "%d ", y); fprintf(outF, "\n"); } fflush(outF);
}
// most constrained cell over (row, column), (row, symbol), (column, symbol); 0 = dead end, -1 = complete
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
// The search finishes one row after the other: a forced cell anywhere first, then the row with the fewest open cells and
// in it the cell with the fewest candidates; in the rotate case any cell with two candidates comes before that. This needs
// 13 to 40 times fewer nodes than taking the most constrained cell of the whole square.
static int choose(int& kind, int& a, int& b, unsigned& d) {
  int bc = 99, at, bs = 1 << 30; unsigned w;
  auto look = [&](int k, int l, const u16* bans, const u16* other, unsigned own, unsigned done) {
    int c = lineMin(bans, other, own, done, at, w); if (c >= 99) return false;
    int open = n - __popcnt(done), s = c * 4096;
    if (c >= 2) s = (rot && c > 2 ? 3 : 2) * 4096 + (k == 2) * 2048 + open * 32 + c;   // k = 2: (column, symbol)
    if (s < bs) { bs = s; bc = c; kind = k; a = l; b = at; d = w; } return c == 0; };
  if (rot) {                                                   // the other two kinds are images of (row, column)
    for (int r = 0; r < n; r++) if (look(0, r, bRX[r], colSym, rowSym[r], rowCol[r])) return 0;
    return bc == 99 ? -1 : bc;
  }
  if (pairs) {                                                 // (row, symbol) is the image of (row, column)
    for (int r = 3; r < n; r++) if (look(0, r, bRX[r], colSym, rowSym[r], rowCol[r])) return 0;
    for (int x = 0; x < n; x++) if (look(2, x, bXY[x], symRow, colRow[x], colSym[x])) return 0;
    return bc == 99 ? -1 : bc;
  }
  if (rowSym[1] != FULL) { look(0, 1, bRX[1], colSym, rowSym[1], rowCol[1]); return bc; }
  for (int r = 1; r < n; r += 2) {
    if (look(0, r, bRX[r], colSym, rowSym[r], rowCol[r]) || look(1, r, bRY[r], symCol, rowCol[r], rowSym[r]) || look(2, r, bXY[r], symRow, colRow[r], colSym[r])) return 0;
  }
  return bc == 99 ? -1 : bc;
}
static inline bool stepK(int k, int a, int b, int c) { return k == 0 ? step(a, b, c) : k == 1 ? step(a, c, b) : step(c, a, b); }
static void search() {
  nodes++; int k, a, b; unsigned d; int c = choose(k, a, b, d);
  if (!c) return; if (c < 0) { emit(); return; }
  int s0 = ns, b0 = nb; unsigned long i;
  while (d) { _BitScanForward(&i, d); d &= d - 1; if (stepK(k, a, b, i)) search(); undo(s0, b0); }
}
static vector<vector<int>> reps;
static void firstRows() {                                      // all smallest first rows
  int x = 1; while (x < n && rowCol[1] >> x & 1) x++;
  if (x == n) { vector<int> w(n); for (int q = 0; q < n; q++) w[q] = fwd[0][1][q]; reps.push_back(w); return; }
  int s0 = ns, b0 = nb;
  for (int y = 0; y < n; y++) { if (step(1, x, y)) firstRows(); undo(s0, b0); }
}
static void pairings(vector<int>& w, unsigned used) {          // w[r] = value of row r in column 0
  int a = 2; while (a < n - 1 && used >> a & 1) a++;
  if (a == n - 1) { int p[16]; for (int r = 3; r < n; r += 2) { p[w[r]] = w[r + 1]; p[w[r + 1]] = w[r]; }
    for (int q = 2; q < n - 1; q++) { int c = n - p[n - q]; if (c < p[q]) return; if (c > p[q]) break; }   // row 2 as row 1
    reps.push_back(w); return; }
  for (int b = a + 1; b < n - 1; b++) if (!(used >> b & 1)) { w.push_back(a); w.push_back(b); pairings(w, used | 1u << a | 1u << b); w.pop_back(); w.pop_back(); }
}
static bool setRow(const vector<int>& w) {
  if (rot) { for (int x = 0; x < n; x++) { int y = w[x]; if (!put(x, x, y)) return false; if (y != x && (!put(x, y, x) || !put(y, x, x))) return false; }
    if ((int)w.size() == 2 * n) for (int x = 1; x < n; x++) { int y = w[n + x]; if (fwd[0][0][x] == y) continue; if (!put(0, x, y) || !put(x, y, 0) || !put(y, 0, x)) return false; }
    rotGroup(); return true; }
  if (pairs) { for (int r = 3; r < n; r += 2) { par0[w[r]] = w[r + 1]; par0[w[r + 1]] = w[r]; }
    for (int x = 0; x < n; x++) if (!put(1, x, (x + 1) % n) || !put(2, (x + 1) % n, x)) return false;
    for (int r = 3; r < n; r++) if (!put(r, 0, w[r]) || !put(tau[r], w[r], 0)) return false;
    return true; }
  for (int x = 1; x < n; x++) if (!put(1, x, w[x]) || !put(2, tau[x], tau[w[x]])) return false; return true; }
static mt19937_64 rnd;

int main(int argc, char** argv) {
  if (argc < 4) { printf("see the first lines of atomic.cpp\n"); return 1; }
  n = atoi(argv[2]); V = 2 * n; m = (n - 1) / 2; FULL = (1u << n) - 1; auto t0 = chrono::steady_clock::now();
  auto sec = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
  if (!strcmp(argv[1], "merge")) {
    struct R { Sq S; string au, src; }; map<string, R> all; int bad = 0;
    for (int q = 4; q < argc; q++) { FILE* f = fopen(argv[q], "r"); if (!f) { printf("cannot open %s\n", argv[q]); return 1; } static char L[8192]; Sq S; int k = 0;
      while (fgets(L, sizeof L, f)) { if (L[0] == '#') { S.clear(); continue; }
        vector<int> v; char* p = L; while (*p) { if (*p >= '0' && *p <= '9') v.push_back(strtol(p, &p, 10)); else if (*p == ' ' || *p == '\n' || *p == '\r') p++; else { v.clear(); break; } }
        if ((int)v.size() != n) continue;
        S.push_back(v); if ((int)S.size() < n) continue;
        k++; string au, key = mainKey(S, au); if (key.empty()) { bad++; printf("NOT ATOMIC: %s square %d\n", argv[q], k); }
        else { R& r = all[key]; if (r.S.empty()) { r.S = S; r.au = au; } r.src += " " + to_string(q - 3) + ":" + to_string(k); } S.clear(); }
      printf("file %d: %s, %d squares\n", q - 3, argv[q], k); fclose(f); }
    FILE* f = fopen(argv[3], "w"); int k = 0; printf("%zu main classes\n", all.size());
    for (auto& e : all) { ++k; printf("  #%d |Aut| of the three 1-factorisations %s; found in (file:square)%s\n", k, e.second.au.c_str(), e.second.src.c_str());
      fprintf(f, "#%d |Aut| of the three 1-factorisations = %s\n", k, e.second.au.c_str()); for (auto& w : e.second.S) { for (int y : w) fprintf(f, "%d ", y); fprintf(f, "\n"); } }
    fclose(f); return bad ? 1 : 0;
  }
  if (!strcmp(argv[1], "known")) {
    FILE* f = fopen(argv[3], "r"); if (!f) return 1; static char L[8192]; Sq S; string h; int side = 0; map<string, pair<string, bool>> mc; int k = 0;
    while (fgets(L, sizeof L, f)) {
      if (L[0] == '#') { h = L; h = h.substr(0, h.find(' ')); char* s = strstr(L, "side-inv"); side = s ? atoi(s + 8) : -1; S.clear(); continue; }
      vector<int> v; char* p = L; while (*p) { if (*p >= '0' && *p <= '9') v.push_back(strtol(p, &p, 10)); else p++; }
      if (L[0] == '=' || (int)v.size() != V) continue;
      vector<int> w(n); for (int q = 0; q < V; q += 2) { int a = v[q], b = v[q + 1]; if (a & 1) swap(a, b); w[a / 2] = b / 2; } S.push_back(w);
      if ((int)S.size() == n) { k++; string au, key = mainKey(S, au); if (!key.empty()) { auto& e = mc[key]; e.first += h + "(" + au + ") "; e.second = side > 0; } }
    }
    printf("%d classes read, %zu atomic main classes\n", k, mc.size()); for (auto& e : mc) printf("  involution %s  %s\n", e.second.second ? "yes" : "no ", e.second.first.c_str());
    return 0;
  }
  for (auto& v : oth) for (auto& a : v) for (auto& b : a) for (int q = 0; q < 32; q++) b[q] = q;
  memset(fwd, -1, sizeof fwd); memset(bwd, -1, sizeof bwd);
  tau[0] = 0; for (int q = 1; q < n; q += 2) { tau[q] = q + 1; tau[q + 1] = q; }
  if (!rot) for (int x = 0; x < n; x++) if (!put(0, x, x)) return 2;
  if (rot) {}
  else if (pairs) { vector<int> w = {0, 1, n - 1}; pairings(w, 0); }
  else for (int r = 1; r < n; r++) if (!put(r, 0, r)) return 2;
  string rf = (rot ? "rot" : "rows") + to_string(n) + ".txt";                   // the first rows are saved, for n = 13 they take long
  if (FILE* f = pairs ? nullptr : fopen(rf.c_str(), "r")) { int v; vector<int> w; bool end = false; while (fscanf(f, "%d", &v) == 1) { if (v < 0) { end = true; break; } w.push_back(v); if ((int)w.size() == n) { reps.push_back(w); w.clear(); } } fclose(f); if (!end) reps.clear(); }
  if (rot && reps.empty()) { printf("run diagonals.py %d first\n", n); return 1; }
  if (reps.empty()) { firstRows(); FILE* f = fopen(rf.c_str(), "w"); for (auto& w : reps) { for (int y : w) fprintf(f, "%d ", y); fprintf(f, "\n"); } fprintf(f, "-1\n"); fclose(f); }
  if (rot) for (size_t q = 0; q < reps.size(); q++) {            // d = identity: one start for each cycle type of row 0
    bool id = true; for (int x = 0; x < n; x++) if (reps[q][x] != x) id = false; if (!id) continue;
    vector<int> b = reps[q]; reps.erase(reps.begin() + q); vector<int> t;
    auto part = [&](auto&& self, int left, int mx) -> void {
      if (!left) { vector<int> w = b; w.resize(2 * n); w[n] = 0; int at = 1; for (int l : t) { for (int i = 0; i < l; i++) w[n + at + i] = at + (i + 1) % l; at += l; } reps.push_back(w); return; }
      for (int l = min(left, mx); l >= 2; l--) { t.push_back(l); self(self, left - l, l); t.pop_back(); } };
    part(part, n - 1, n - 1); break; }
  int s0 = ns, b0 = nb; double tr = sec();
  if (!strcmp(argv[1], "rows")) { printf("n=%d: %zu first rows, %.1f s\n", n, reps.size(), tr); return 0; }
  if (!strcmp(argv[1], "search")) {
    int i = argc > 5 ? atoi(argv[4]) : 0, P = argc > 5 ? atoi(argv[5]) : 1; outF = fopen(argv[3], "w");
    for (size_t q = i; q < reps.size(); q += P) { if (setRow(reps[q])) search(); undo(s0, b0); }
    printf("n=%d part %d/%d: first rows %zu (%.1f s), nodes %lld, solutions %lld, classes %zu, %.1f s\n", n, i, P, reps.size(), tr, nodes, sols, found.size(), sec());
    for (auto& e : found) printf("  |Aut| %s\n", e.second.c_str());
    return 0;
  }
  if (!strcmp(argv[1], "est")) {
    int D = atoi(argv[3]); double lim = atof(argv[4]); rnd.seed(atoi(argv[5])); double a = 0, a2 = 0, mx = 0, h = 0; long long T = 0; 
    while (sec() - tr < lim) {
      double w = (double)reps.size(), W = 0; T++; const vector<int>& lastRep = reps[rnd() % reps.size()]; if (!setRow(lastRep)) { undo(s0, b0); continue; }
      bool dead = false; long long s1 = sols;
      for (int q = 0; q < D; q++) {
        int k, x, y; unsigned d; int c = choose(k, x, y, d); W += w; nodes++;
        if (c < 0) { emit(); dead = true; break; }
        int ok[16], v = 0, s2 = ns, b2 = nb; unsigned long i;
        while (d) { _BitScanForward(&i, d); d &= d - 1; if (stepK(k, x, y, i)) ok[v++] = i; undo(s2, b2); }
        if (!v) { dead = true; break; }
        w *= v; stepK(k, x, y, ok[rnd() % v]);
      }
      if (!dead) { long long n0 = nodes; search(); W += w * (nodes - n0); }
      h += w * (sols - s1); a += W; a2 += W * W; mx = max(mx, W); undo(s0, b0);
    }
    double mu = a / T, se = sqrt(max(0., a2 / T - mu * mu) / T), dt = sec() - tr;
    printf("n=%d D=%d seed %s: first rows %zu, probes %lld, nodes %lld, %.3g nodes/s | search size %.4g +- %.2g nodes, max probe share %.2f, solutions found %lld (weighted %.3g)\n",
      n, D, argv[5], reps.size(), T, nodes, nodes / dt, mu, se, mx / a, sols, h / T);
    for (auto& e : found) printf("  |Aut| %s\n", e.second.c_str());
  }
  return 0;
}
