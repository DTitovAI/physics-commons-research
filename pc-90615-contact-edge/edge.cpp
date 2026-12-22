#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
using namespace std;
// Matrix-free BiCGSTAB. This section supplies guesses only.
template <class T> T op(int n, int s, T *f, int a, int b) {
  unsigned m = (1u << n) - 1, up = ((s << 1) | 1u) & m;
  int j = s ? 1 + __builtin_ctz(s) : n + 1;
  unsigned down = j >= n ? m : (s >> j) | (m ^ (m >> j));
  auto v = f[s];
  T z = a * (f[up] - v) + b * (f[down] - v);
  for (unsigned k = s; k; k &= k - 1)
    z += b * (f[s ^ (k & -k)] - v);
  unsigned l = up & ~s, r = ((s >> 1) | (1u << (n - 1))) & ~s;
  for (unsigned k = l; k; k &= k - 1)
    z += a * (f[s | (k & -k)] - v);
  for (unsigned k = r; k; k &= k - 1)
    z += a * (f[s | (k & -k)] - v);
  return z;
}
using V = vector<double>;
double dot(V &a, V &b) {
  double s = 0;
  for (size_t i = 0; i < a.size(); i++)
    s += a[i] * b[i];
  return s;
}
void act(int n, V &x, V &y) {
  int m = (1 << n) - 1;
  double c = x[m];
  x[m] = 0;
  for (int i = 0; i <= m; i++)
    y[i] = c - op(n, i, x.data(), 158, 100) * .01;
  x[m] = c;
}
void run(int n, V &x) {
  int N = 1 << n, m = N - 1;
  V b(N), r(N), p(N), u(N), v(N), w(N);
  for (int i = 0; i < N; i++)
    b[i] = 1.58 - (i ? 1 + __builtin_ctz(i) : n + 1);
  act(n, x, u);
  for (int i = 0; i < N; i++)
    p[i] = v[i] = r[i] = b[i] - u[i];
  double rr = dot(r, v);
  for (int k = 1; k <= 600; k++) {
    act(n, p, u);
    double a = rr / dot(u, v);
    for (int i = 0; i < N; i++)
      r[i] -= a * u[i];
    act(n, r, w);
    double o = dot(r, w) / dot(w, w), ma = 0;
    for (int i = 0; i < N; i++) {
      x[i] += a * p[i] + o * r[i];
      r[i] -= o * w[i];
      ma = max(ma, abs(r[i]));
    }
    if (ma < .00001)
      break;
    double rn = dot(r, v), d = rn * a / (o * rr);
    rr = rn;
    for (int i = 0; i < N; i++)
      p[i] = r[i] + d * (p[i] - o * u[i]);
  }
  x[m] = 0;
}

// All decisions below are integer comparisons. No solver residual is used.
using I = int64_t;
static_assert(numeric_limits<unsigned>::digits >= 32);
static_assert(numeric_limits<int>::digits >= 31);
constexpr int n = 25, N = 1 << n;
constexpr I scale = 1000000000LL;
constexpr unsigned mask = N - 1;
int verify(const vector<I> &f) {
  if (f.size() != N)
    return 1;
  for (I t : f)
    if (t < -256 * scale || t > 256 * scale)
      return 2;
  I upper = numeric_limits<I>::min(), lower = numeric_limits<I>::max();
  I lo = lower;
  for (unsigned s = 0; s < N; ++s) {
    unsigned j = 1;
    while (j <= n && ((s >> (j - 1)) & 1u) == 0)
      ++j;
    unsigned up = ((s << 1) | 1u) & mask;
    // Extend by ones before the retreat. Even n+1+n fits in 64 bits.
    uint64_t extended = uint64_t(s) | (~uint64_t(mask));
    unsigned down = unsigned((extended >> j) & mask);
    I a = scale + f[up] - f[s], b = -I(j) * scale + f[down] - f[s];
    for (unsigned bit = 1; bit <= mask; bit <<= 1) {
      I diff = f[s ^ bit] - f[s];
      if (s & bit)
        b += diff;
      else {
        if (bit == 1 || (s & (bit >> 1)))
          a += diff;
        if (bit == (1u << (n - 1)) || (s & (bit << 1)))
          a += diff;
      }
    }
    upper = max(upper, 158 * a + 100 * b);
    lower = min(lower, 1581 * a + 1000 * b);
    lo = min(lo, a);
  }
  if (upper > -40000000 || lower < 400000000 || lo <= 0)
    return 3;
  puts("33554432 states, positive slopes, integer test passed");
  puts("rate 79/50: corrected drift <= -1/2500");
  puts("rate 1581/1000: corrected drift >= 1/2500");
  return 0;
}
int main() {
  vector<double> x(N);
  run(n, x);
  vector<I> f(N);
  for (unsigned i = 0; i < N; ++i) {
    if (!(x[i] >= -256 && x[i] <= 256))
      return 4;
    f[i] = llround(x[i] * scale);
  }
  return verify(f);
}
