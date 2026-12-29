// Latin squares of odd prime order n with nu >= 4 and an autotopism tau of order 2: every two rows and every two columns
// differ by an n-cycle, the symbols are free (squares where they are perfect too, nu = 6, are found as well).
// tau fixes row 0, column 0 and symbol 0 and acts in the same way on rows, columns and symbols; row 0 and column 0 are the
// identity (normal form of ../METHOD.md). Row 1 must be the smallest over all rows and columns and all renamings that
// commute with tau; these rows are the starts (saved in rowsnu<n>.txt). See README.md.
// Usage:
//   nu4 fast n out.txt [i P]       complete search, fast method (part i of P: starts number i, i+P, ...)
//   nu4 search n out.txt [i P]     the same by a plain backtrack, one entry at a time (slow; for n = 11)
//   nu4 estf n frac sec seed       time estimate for "fast": random starts, a part of the first list
//   nu4 est n D sec seed           estimate of the nodes of "search"
//   nu4 merge n out.txt files...   all squares of the files, each main class once, with the places it is found
//   nu4 known n list.txt           the squares with nu >= 4 in a list of ../classes
//   nu4 rows n x                   only compute the starts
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
// main class key = the three keys, sorted; empty when nu < 4
static string mainKey(const Sq& S, string& auts) {
  Sq C(n, vector<int>(n)), Y(n, vector<int>(n));
  for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) { C[x][r] = S[r][x]; Y[S[r][x]][x] = r; }
  vector<pair<string, int>> k = {canon(S), canon(C), canon(Y)}; auts.clear();
  int ok = 0; for (auto& e : k) ok += e.second > 0; if (ok < 2) return "";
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
  link(0, r, x, y); link(1, x, r, y);
  return true;
}
static void undo(int s0, int b0) {
  while (nb > b0) { Tr t = banT[--nb]; bRX[t.r][t.x] &= ~(1u << t.y); bRY[t.r][t.y] &= ~(1u << t.x); bXY[t.x][t.y] &= ~(1u << t.r); }
  while (ns > s0) { Tr t = setT[--ns]; int r = t.r, x = t.x, y = t.y;
    unlink(1, x, r, y); unlink(0, r, x, y);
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
static bool step(int r, int x, int y) {
  if (!put(r, x, y) || !put(tau[r], tau[x], tau[y])) return false;
  if (rowSym[1] != FULL) return true;
  if (!oneOK(fwd[0][r])) return false;
  if (x && !oneOK(fwd[1][x])) return false;
  return true;
}
static map<string, string> found; static FILE* outF;
static void emit() {
  sols++; Sq S(n, vector<int>(n)); for (int r = 0; r < n; r++) for (int x = 0; x < n; x++) S[r][x] = fwd[0][r][x];
  string au, k = mainKey(S, au);
  if (k.empty()) { printf("ERROR: a solution has nu < 4\n"); exit(1); }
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
    if (c >= 2) s = 2 * 4096 + (k == 2) * 2048 + open * 32 + c;   // k = 2: (column, symbol)
    if (s < bs) { bs = s; bc = c; kind = k; a = l; b = at; d = w; } return c == 0; };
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
static bool setRow(const vector<int>& w) {
  for (int x = 1; x < n; x++) if (!put(1, x, w[x]) || !put(2, tau[x], tau[w[x]])) return false; return true; }
static mt19937_64 rnd;
// ---------- fast method ----------
// The rows 0, 1, 2 are given. For r = 3, 5, ... list all complete rows r (with row r+1 = image under tau) that fit to them,
// with the program above. Then one row of each list is taken: two rows fit when a^-1 b has no cycle of length <= n/2
// (n prime: then it is an n-cycle). The partial columns are tested in the same way.
struct alignas(32) RP { __m256i v; };                          // low half = row r, high half = row r+1
static vector<RP> LS[8]; static int genR; static long long cnt1, cnt2, cnt3; static double frac = 1; static long long lsz[8];
static __m256i ID, IDp; static unsigned MM; static int HK;
static void gen() {
  nodes++; int bc = 99, k = 0, at, b = 0; unsigned d = 0, w;
  auto look = [&](int kk, const u16* bans, const u16* other, unsigned own, unsigned done) { int c = lineMin(bans, other, own, done, at, w); if (c < bc) { bc = c; k = kk; b = at; d = w; } };
  int r = genR; look(0, bRX[r], colSym, rowSym[r], rowCol[r]); look(1, bRY[r], symCol, rowCol[r], rowSym[r]);
  if (!bc) return;
  if (bc == 99) { RP p; alignas(32) signed char t[32]; for (int q = 0; q < 32; q++) t[q] = q & 15; for (int x = 0; x < n; x++) { t[x] = fwd[0][r][x]; t[x + 16] = fwd[0][r + 1][x]; } p.v = _mm256_load_si256((__m256i*)t); LS[(r - 3) / 2].push_back(p); return; }
  int s0 = ns, b0 = nb; unsigned long i;
  while (d) { _BitScanForward(&i, d); d &= d - 1; if (stepK(k, r, b, i)) gen(); undo(s0, b0); }
}
static inline __m256i invOf(const RP& a) { const signed char* t = (const signed char*)&a; alignas(16) signed char q[16]; for (int x = 0; x < 16; x++) q[x] = x; for (int x = 0; x < n; x++) q[t[x]] = x; return _mm256_broadcastsi128_si256(_mm_load_si128((__m128i*)q)); }
static inline bool fits(__m256i ai, __m256i b) {
  __m256i p = _mm256_shuffle_epi8(ai, b); if (_mm256_movemask_epi8(_mm256_cmpeq_epi8(p, ID)) & MM) return false;
  __m256i q = _mm256_shuffle_epi8(p, p), e = _mm256_cmpeq_epi8(q, ID);
  q = _mm256_shuffle_epi8(p, q); e = _mm256_or_si256(e, _mm256_cmpeq_epi8(q, ID)); if (_mm256_movemask_epi8(e) & MM) return false;
  for (int k = 4; k <= HK; k++) { q = _mm256_shuffle_epi8(p, q); e = _mm256_or_si256(e, _mm256_cmpeq_epi8(q, ID)); }
  return !(_mm256_movemask_epi8(e) & MM);
}
static inline bool fits2(__m256i ai, __m256i b) {             // the same when there is no fixed point
  __m256i p = _mm256_shuffle_epi8(ai, b), q = _mm256_shuffle_epi8(p, p), e = _mm256_cmpeq_epi8(q, ID);
  for (int k = 3; k <= HK; k++) { q = _mm256_shuffle_epi8(p, q); e = _mm256_or_si256(e, _mm256_cmpeq_epi8(q, ID)); }
  return !(_mm256_movemask_epi8(e) & MM);
}
// columns: symbols have labels 1..n, 0 = not known; the rows of level l have the labels 2l+4, 2l+5, the tested row pair 14, 15
alignas(32) static unsigned char cS[8][16][16], cR[8][16][16], H14[16][16], H15[16][16];  // [level][column][row] = symbol, [level][column][symbol] = row
static inline void colPut(int l, int p, const RP& a) { const signed char* t = (const signed char*)&a;
  for (int x = 0; x < n; x++) { int y = t[x], z = t[x + 16]; cS[l][x][p] = y + 1; cR[l][x][y + 1] = p; cS[l][x][p + 1] = z + 1; cR[l][x][z + 1] = p + 1; } }
static inline bool colOK(int l, const RP& a) {                 // by tau only the pairs (c,d) with c = 0 or odd
  alignas(32) __m256i S[8]; const signed char* t = (const signed char*)&a;
  __m128i lo = _mm_load_si128((__m128i*)t), hi = _mm_load_si128((__m128i*)(t + 16)), one = _mm_set1_epi8(1);
  alignas(16) unsigned short yz[16]; _mm_store_si128((__m128i*)yz, _mm_add_epi8(_mm_unpacklo_epi8(lo, hi), one)); _mm_store_si128((__m128i*)(yz + 8), _mm_add_epi8(_mm_unpackhi_epi8(lo, hi), one));
  for (int d = 1, k = 0; d < n; d += 2, k++) S[k] = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_insert_epi16(_mm_load_si128((__m128i*)cS[l][d]), yz[d], 7)), _mm_insert_epi16(_mm_load_si128((__m128i*)cS[l][d + 1]), yz[d + 1], 7), 1);
  for (int c = 0; c < n; c += c ? 2 : 1) {
    __m128i R1 = _mm_or_si128(_mm_or_si128(_mm_load_si128((__m128i*)cR[l][c]), _mm_load_si128((__m128i*)H14[t[c] + 1])), _mm_load_si128((__m128i*)H15[t[c + 16] + 1]));
    __m256i R = _mm256_broadcastsi128_si256(R1), e = _mm256_setzero_si256();
    for (int k = c / 2; k < n / 2; k++) {                      // for odd c the pair (c, c) is masked by its first half
      __m256i p = _mm256_shuffle_epi8(R, S[k]), q = _mm256_shuffle_epi8(p, p), f = _mm256_setzero_si256();
      for (int j = 3; j <= HK; j++) { q = _mm256_shuffle_epi8(p, q); f = _mm256_or_si256(f, _mm256_cmpeq_epi8(q, IDp)); }
      if (c && k == c / 2) f = _mm256_permute2x128_si256(f, f, 0x81);
      e = _mm256_or_si256(e, f);
    }
    if (_mm256_movemask_epi8(e)) return false;
  }
  return true;
}
static int pickR[8]; static RP pickV[8]; static vector<RP> LV[8][8];
static void finish(int L) {                                    // the full square again through the exact tests
  int s0 = ns, b0 = nb; bool ok = true;
  for (int q = 0; q < L && ok; q++) { const signed char* t = (const signed char*)&pickV[q]; for (int x = 1; x < n && ok; x++) ok = step(pickR[q], x, t[x]); }
  if (ok) emit(); undo(s0, b0);
}
// bit table of a full list: BT[q][(x * n + y) * words + ...] = the rows with value y at place x in one of its two rows
static vector<__m256i> BT[8]; static size_t BW[8];
static void bitTable(int q) {
  size_t N = LS[q].size(), W = BW[q] = (N + 255) / 256; BT[q].assign(W * n * n, _mm256_setzero_si256()); auto* b = (unsigned long long*)BT[q].data();
  for (size_t i = 0; i < N; i++) { const signed char* t = (const signed char*)&LS[q][i]; for (int x = 0; x < n; x++) for (int h = 0; h < 32; h += 16) b[(x * n + t[x + h]) * W * 4 + (i >> 6)] |= 1ull << (i & 63); }
}
static size_t scanAll(const RP& a, __m256i ai, int q, vector<RP>& C) {
  const RP* B = LS[q].data(); size_t m = LS[q].size(), W = BW[q], k = 0; const signed char* t = (const signed char*)&a; if (C.size() < m + 1) C.resize(m + 1); RP* c = C.data();
  const __m256i* p[16]; for (int x = 0; x < n; x++) p[x] = BT[q].data() + (x * n + t[x]) * W;
  for (size_t w = 0; w < W; w++) {
    __m256i o = p[0][w]; for (int x = 1; x < n; x++) o = _mm256_or_si256(o, p[x][w]);
    alignas(32) unsigned long long u[4]; _mm256_store_si256((__m256i*)u, o);
    for (int j = 0; j < 4; j++) { size_t base = w * 256 + j * 64; if (base >= m) break; unsigned long long z = ~u[j]; if (m - base < 64) z &= (1ull << (m - base)) - 1; unsigned long i;
      while (z) { _BitScanForward64(&i, z); z &= z - 1; const RP& r = B[base + i]; c[k] = r; k += fits2(ai, r.v); } }
  }
  return k;
}
static vector<RP> F[8]; static size_t scan(__m256i ai, const RP* B, size_t m, vector<RP>& C) {
  if (C.size() < m) C.resize(m); RP* c = C.data(); size_t k = 0; for (size_t i = 0; i < m; i++) { c[k] = B[i]; k += fits(ai, B[i].v); } return k; }
static size_t cols(int l, vector<RP>& C, size_t k) { size_t j = 0; for (size_t i = 0; i < k; i++) if (colOK(l, C[i])) C[j++] = C[i]; return j; }
static void down(int l, int p, const RP& a) { memcpy(cS[l + 1], cS[l], sizeof cS[0]); memcpy(cR[l + 1], cR[l], sizeof cR[0]); colPut(l + 1, 2 * l + 4, a); pickR[l] = 3 + 2 * p; pickV[l] = a; }
// the lists o[0], o[1], ... one after the other; list k is scanned with row pair 0 only when it is needed, then once
static int ord[8]; static bool haveF[8]; static size_t nF[8]; static __m256i inv0;
static void deep(int l, int L) {                               // l row pairs are taken, l >= 2
  if (l == L) { finish(L); return; }
  int q = ord[l]; if (!haveF[l]) { nF[l] = scanAll(pickV[0], inv0, q, F[l]); haveF[l] = true; }
  size_t k = nF[l]; const RP* B = F[l].data();
  for (int j = 1; j < l && k; j++) { k = scan(invOf(pickV[j]), B, k, LV[l][j & 1 ? 0 : 1]); B = LV[l][j & 1 ? 0 : 1].data(); }
  vector<RP> T(B, B + k); k = cols(l, T, k);
  for (size_t i = 0; i < k; i++) { down(l, q, T[i]); deep(l + 1, L); }
}
static void join(int L) {
  for (int q = 0; q < L; q++) ord[q] = q; sort(ord, ord + L, [](int x, int y) { return LS[x].size() < LS[y].size(); });
  static vector<RP> C;
  for (const RP& a : LS[ord[0]]) {
    if (frac < 1 && (rnd() >> 11) * 0x1p-53 > frac) continue;
    down(0, ord[0], a); inv0 = invOf(a); memset(haveF, 0, sizeof haveF);
    size_t k1 = scanAll(a, inv0, ord[1], F[1]); cnt1 += k1; k1 = cols(1, F[1], k1); if (!k1) continue;
    size_t k2 = scanAll(a, inv0, ord[2], F[2]); k2 = cols(1, F[2], k2); if (!k2) continue;
    cnt2 += k1 + k2; nF[2] = k2; haveF[2] = true;
    for (size_t i = 0; i < k1; i++) {
      size_t k = scan(invOf(F[1][i]), F[2].data(), k2, C); if (!k) continue;
      down(1, ord[1], F[1][i]); k = cols(2, C, k); cnt3 += k;
      for (size_t j = 0; j < k; j++) { down(2, ord[2], C[j]); deep(3, L); }
    }
  }
}
static double tGen, tJoin;
static void fastStart() {                                      // rows 1, 2 are set
  alignas(32) signed char t[32]; for (int q = 0; q < 32; q++) t[q] = q & 15; ID = _mm256_load_si256((__m256i*)t);
  for (int q = 0; q < 32; q++) t[q] = q & 15 ? q & 15 : 127; IDp = _mm256_load_si256((__m256i*)t);
  MM = FULL | FULL << 16; HK = n / 2; int L = (n - 3) / 2; auto T0 = chrono::steady_clock::now();
  for (int q = 0; q < L; q++) { LS[q].clear(); genR = 3 + 2 * q; gen(); lsz[q] += LS[q].size(); }
  for (int q = 0; q < L; q++) bitTable(q);
  auto T1 = chrono::steady_clock::now(); tGen += chrono::duration<double>(T1 - T0).count();
  memset(cS[0], 0, sizeof cS[0]); memset(cR[0], 0, sizeof cR[0]);
  for (int x = 0; x < n; x++) for (int r = 0; r < 3; r++) { int y = fwd[0][r][x]; cS[0][x][r + 1] = y + 1; cR[0][x][y + 1] = r + 1; }
  bool ok = true; for (int q = 0; q < L; q++) if (LS[q].empty()) ok = false;
  for (int y = 1; y <= n; y++) { H14[y][y] = 14; H15[y][y] = 15; }
  if (ok) join(L);
  tJoin += chrono::duration<double>(chrono::steady_clock::now() - T1).count();
}

int main(int argc, char** argv) {
  if (argc < 4) { printf("see the first lines of nu4.cpp\n"); return 1; }
  n = atoi(argv[2]); V = 2 * n; m = (n - 1) / 2; FULL = (1u << n) - 1; auto t0 = chrono::steady_clock::now();
  auto sec = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
  if (!strcmp(argv[1], "merge")) {
    struct R { Sq S; string au, src; }; map<string, R> all; int bad = 0;
    for (int q = 4; q < argc; q++) { FILE* f = fopen(argv[q], "r"); if (!f) { printf("cannot open %s\n", argv[q]); return 1; } static char L[8192]; Sq S; int k = 0;
      while (fgets(L, sizeof L, f)) { if (L[0] == '#') { S.clear(); continue; }
        vector<int> v; char* p = L; while (*p) { if (*p >= '0' && *p <= '9') v.push_back(strtol(p, &p, 10)); else if (*p == ' ' || *p == '\n' || *p == '\r') p++; else { v.clear(); break; } }
        if ((int)v.size() != n) continue;
        S.push_back(v); if ((int)S.size() < n) continue;
        k++; string au, key = mainKey(S, au); if (key.empty()) { bad++; printf("NU < 4: %s square %d\n", argv[q], k); }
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
    printf("%d classes read, %zu nu>=4 main classes\n", k, mc.size()); for (auto& e : mc) printf("  involution %s  %s\n", e.second.second ? "yes" : "no ", e.second.first.c_str());
    return 0;
  }
  for (auto& v : oth) for (auto& a : v) for (auto& b : a) for (int q = 0; q < 32; q++) b[q] = q;
  memset(fwd, -1, sizeof fwd); memset(bwd, -1, sizeof bwd);
  tau[0] = 0; for (int q = 1; q < n; q += 2) { tau[q] = q + 1; tau[q + 1] = q; }
  for (int x = 0; x < n; x++) if (!put(0, x, x)) return 2;
  for (int r = 1; r < n; r++) if (!put(r, 0, r)) return 2;
  string rf = "rowsnu" + to_string(n) + ".txt";                   // the first rows are saved, for n = 13 they take long
  if (FILE* f = fopen(rf.c_str(), "r")) { int v; vector<int> w; bool end = false; while (fscanf(f, "%d", &v) == 1) { if (v < 0) { end = true; break; } w.push_back(v); if ((int)w.size() == n) { reps.push_back(w); w.clear(); } } fclose(f); if (!end) reps.clear(); }
  if (reps.empty()) { firstRows(); FILE* f = fopen(rf.c_str(), "w"); for (auto& w : reps) { for (int y : w) fprintf(f, "%d ", y); fprintf(f, "\n"); } fprintf(f, "-1\n"); fclose(f); }
  int s0 = ns, b0 = nb; double tr = sec();
  if (!strcmp(argv[1], "rows")) { printf("n=%d: %zu first rows, %.1f s\n", n, reps.size(), tr); return 0; }
  if (!strcmp(argv[1], "search")) {
    int i = argc > 5 ? atoi(argv[4]) : 0, P = argc > 5 ? atoi(argv[5]) : 1; outF = fopen(argv[3], "w");
    for (size_t q = i; q < reps.size(); q += P) { if (setRow(reps[q])) search(); undo(s0, b0); }
    printf("n=%d part %d/%d: first rows %zu (%.1f s), nodes %lld, solutions %lld, classes %zu, %.1f s\n", n, i, P, reps.size(), tr, nodes, sols, found.size(), sec());
    for (auto& e : found) printf("  |Aut| %s\n", e.second.c_str());
    return 0;
  }
  if (!strcmp(argv[1], "fast")) {                               // fast n out i P
    int i = argc > 5 ? atoi(argv[4]) : 0, P = argc > 5 ? atoi(argv[5]) : 1; outF = fopen(argv[3], "w");
    for (size_t q = i; q < reps.size(); q += P) { if (setRow(reps[q])) fastStart(); undo(s0, b0); }
    printf("n=%d part %d/%d: first rows %zu, solutions %lld, classes %zu, lists %.1f s, join %.1f s, 7 rows %lld -> %lld, 9 rows %lld\n", n, i, P, reps.size(), sols, found.size(), tGen, tJoin, cnt1, cnt2, cnt3);
    for (auto& e : found) printf("  |Aut| %s\n", e.second.c_str());
    return 0;
  }
  if (!strcmp(argv[1], "estf")) {                               // estf n frac sec seed: random starts, a part of the first list
    frac = atof(argv[3]); double lim = atof(argv[4]); rnd.seed(atoi(argv[5])); int T = 0; double e = 0, e2 = 0;
    while (sec() - tr < lim) { double g = tGen, j = tJoin; if (setRow(reps[rnd() % reps.size()])) fastStart(); undo(s0, b0); T++; double c = tGen - g + (tJoin - j) / frac; e += c; e2 += c * c; }
    double mu = e / T, se = sqrt(max(0., e2 / T - mu * mu) / T), N = reps.size() / 3600.;
    printf("starts %d, one start %.2f +- %.2f s (lists %.2f), all %zu: %.1f +- %.1f thread-hours; list sizes", T, mu, se, tGen / T, reps.size(), mu * N, se * N);
    for (int q = 0; q < (n - 3) / 2; q++) printf(" %lld", lsz[q] / T); printf("; 7 rows %lld -> %lld, 9 rows %lld, solutions %lld\n", cnt1, cnt2, cnt3, sols); return 0;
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
