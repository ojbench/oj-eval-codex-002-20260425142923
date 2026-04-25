// Generated single-file submission: code.cpp




// Integer 1:
// Implement a signed big integer class that only needs to support simple addition and subtraction

// Integer 2:
// Implement a signed big integer class that supports addition, subtraction, multiplication, and division, and overload related operators

// Do not use any header files other than the following
#include <complex>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <vector>
#include <string>

// Do not use "using namespace std;"

namespace sjtu {
class int2048 {
  // Internal representation: base 1e9, little-endian
  std::vector<int> _d; // digits
  int _sign;           // 0 zero, +1 positive, -1 negative
public:
  // Constructors
  int2048();
  int2048(long long);
  int2048(const std::string &);
  int2048(const int2048 &);

  // The parameter types of the following functions are for reference only, you can choose to use constant references or not
  // If needed, you can add other required functions yourself
  // ===================================
  // Integer1
  // ===================================

  // Read a big integer
  void read(const std::string &);
  // Output the stored big integer, no need for newline
  void print();

  // Add a big integer
  int2048 &add(const int2048 &);
  // Return the sum of two big integers
  friend int2048 add(int2048, const int2048 &);

  // Subtract a big integer
  int2048 &minus(const int2048 &);
  // Return the difference of two big integers
  friend int2048 minus(int2048, const int2048 &);

  // ===================================
  // Integer2
  // ===================================

  int2048 operator+() const;
  int2048 operator-() const;

  int2048 &operator=(const int2048 &);

  int2048 &operator+=(const int2048 &);
  friend int2048 operator+(int2048, const int2048 &);

  int2048 &operator-=(const int2048 &);
  friend int2048 operator-(int2048, const int2048 &);

  int2048 &operator*=(const int2048 &);
  friend int2048 operator*(int2048, const int2048 &);

  int2048 &operator/=(const int2048 &);
  friend int2048 operator/(int2048, const int2048 &);

  int2048 &operator%=(const int2048 &);
  friend int2048 operator%(int2048, const int2048 &);

  friend std::istream &operator>>(std::istream &, int2048 &);
  friend std::ostream &operator<<(std::ostream &, const int2048 &);

  friend bool operator==(const int2048 &, const int2048 &);
  friend bool operator!=(const int2048 &, const int2048 &);
  friend bool operator<(const int2048 &, const int2048 &);
  friend bool operator>(const int2048 &, const int2048 &);
  friend bool operator<=(const int2048 &, const int2048 &);
  friend bool operator>=(const int2048 &, const int2048 &);
};
} // namespace sjtu



// Implementation of int2048 using private members in header.


namespace sjtu {

static const int BASE = 1000000000; // 1e9
static const int BASE_DIG = 9;

static void trim(std::vector<int> &a) {
  while (!a.empty() && a.back() == 0) a.pop_back();
}

static int cmp_abs(const std::vector<int> &a, const std::vector<int> &b) {
  if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
  for (int i = (int)a.size() - 1; i >= 0; --i) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
  return 0;
}

static std::vector<int> add_abs(const std::vector<int> &a, const std::vector<int> &b) {
  size_t n = a.size(), m = b.size();
  size_t L = (n > m ? n : m);
  std::vector<int> r(L + 1, 0);
  long long carry = 0;
  for (size_t i = 0; i < L || carry; ++i) {
    long long x = carry;
    if (i < n) x += a[i];
    if (i < m) x += b[i];
    if (i >= r.size()) r.push_back(0);
    r[i] = int(x % BASE);
    carry = x / BASE;
  }
  trim(r);
  return r;
}

static std::vector<int> sub_abs(const std::vector<int> &a, const std::vector<int> &b) {
  // assume |a| >= |b|
  std::vector<int> r(a.size(), 0);
  long long carry = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    long long x = (long long)a[i] - (i < b.size() ? b[i] : 0) - carry;
    if (x < 0) { x += BASE; carry = 1; } else carry = 0;
    r[i] = int(x);
  }
  trim(r);
  return r;
}

// FFT-based convolution on base 1000 digits
static void fft(std::vector<std::complex<double>> &a, bool invert) {
  int n = (int)a.size();
  for (int i = 1, j = 0; i < n; ++i) {
    int bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) std::swap(a[i], a[j]);
  }
  const double PI = 3.141592653589793238462643383279502884;
  for (int len = 2; len <= n; len <<= 1) {
    double ang = 2 * PI / len * (invert ? -1 : 1);
    std::complex<double> wlen = std::polar(1.0, ang);
    for (int i = 0; i < n; i += len) {
      std::complex<double> w(1);
      for (int j = 0; j < len / 2; ++j) {
        std::complex<double> u = a[i + j];
        std::complex<double> v = a[i + j + len / 2] * w;
        a[i + j] = u + v;
        a[i + j + len / 2] = u - v;
        w *= wlen;
      }
    }
  }
  if (invert) for (int i = 0; i < n; ++i) a[i] /= n;
}

static std::vector<long long> conv_base1e3(const std::vector<int> &a, const std::vector<int> &b) {
  std::vector<int> aa; aa.reserve(a.size() * 3);
  std::vector<int> bb; bb.reserve(b.size() * 3);
  for (size_t i = 0; i < a.size(); ++i) {
    int x = a[i]; aa.push_back(x % 1000); x /= 1000; aa.push_back(x % 1000); x /= 1000; aa.push_back(x);
  }
  for (size_t i = 0; i < b.size(); ++i) {
    int x = b[i]; bb.push_back(x % 1000); x /= 1000; bb.push_back(x % 1000); x /= 1000; bb.push_back(x);
  }
  while (!aa.empty() && aa.back() == 0) aa.pop_back();
  while (!bb.empty() && bb.back() == 0) bb.pop_back();
  if (aa.empty() || bb.empty()) return {};
  int n1 = (int)aa.size(), n2 = (int)bb.size();
  int n = 1; while (n < n1 + n2) n <<= 1;
  std::vector<std::complex<double>> fa(n), fb(n);
  for (int i = 0; i < n1; ++i) fa[i] = std::complex<double>(aa[i], 0);
  for (int i = 0; i < n2; ++i) fb[i] = std::complex<double>(bb[i], 0);
  fft(fa, false); fft(fb, false);
  for (int i = 0; i < n; ++i) fa[i] *= fb[i];
  fft(fa, true);
  std::vector<long long> res(n);
  for (int i = 0; i < n; ++i) {
    double x = fa[i].real();
    long long v = (long long)(x + (x >= 0 ? 0.5 : -0.5));
    res[i] = v;
  }
  // carry in base 1000
  long long carry = 0;
  for (size_t i = 0; i < res.size(); ++i) {
    long long cur = res[i] + carry;
    res[i] = cur % 1000;
    carry = cur / 1000;
  }
  while (carry) { res.push_back(carry % 1000); carry /= 1000; }
  while (!res.empty() && res.back() == 0) res.pop_back();
  return res;
}

static std::vector<int> mul_abs(const std::vector<int> &a, const std::vector<int> &b) {
  if (a.empty() || b.empty()) return {};
  size_t n = a.size(), m = b.size();
  if (std::max(n, m) <= 64) {
    std::vector<int> r(n + m, 0);
    for (size_t i = 0; i < n; ++i) {
      long long carry = 0;
      for (size_t j = 0; j < m || carry; ++j) {
        long long cur = r[i + j] + carry + (j < m ? 1LL * a[i] * (long long)b[j] : 0);
        r[i + j] = int(cur % BASE);
        carry = cur / BASE;
      }
    }
    trim(r);
    return r;
  }
  // FFT on base 1000 then compress back to base 1e9
  std::vector<long long> c = conv_base1e3(a, b);
  std::vector<int> r;
  r.reserve((c.size() + 2) / 3);
  for (size_t i = 0; i < c.size(); ) {
    long long g0 = (i < c.size() ? c[i++] : 0);
    long long g1 = (i < c.size() ? c[i++] : 0);
    long long g2 = (i < c.size() ? c[i++] : 0);
    long long val = g0 + g1 * 1000 + g2 * 1000000; // 1e6
    r.push_back(int(val % BASE));
    long long carry = val / BASE;
    // propagate carry into next c positions
    if (carry) {
      if (i < c.size()) c[i] += carry % 1000, carry /= 1000;
      if (carry) {
        if (i + 1 < c.size()) c[i + 1] += carry % 1000, carry /= 1000;
        if (carry) {
          if (i + 2 < c.size()) c[i + 2] += carry; else { c.resize(i + 3, 0); c[i + 2] += carry; }
        }
      }
    }
  }
  trim(r);
  return r;
}

static void divmod_abs(const std::vector<int> &a, const std::vector<int> &b, std::vector<int> &q, std::vector<int> &r) {
  q.assign(a.size(), 0);
  r.clear();
  std::vector<int> cur; // abs
  for (int i = (int)a.size() - 1; i >= 0; --i) {
    // cur = cur * BASE + a[i]
    if (!cur.empty() || a[i] != 0) {
      cur.insert(cur.begin(), 1, 0);
      cur[0] = a[i];
    } else {
      cur.insert(cur.begin(), 1, 0);
    }
    trim(cur);
    if (cur.empty()) { q[i] = 0; continue; }
    // find digit by binary search 0..BASE-1
    int lo = 0, hi = BASE - 1, best = 0;
    while (lo <= hi) {
      int mid = (lo + hi) >> 1;
      // t = b * mid
      long long carry = 0;
      size_t m = b.size();
      std::vector<int> t(m + 1, 0);
      for (size_t j = 0; j < m; ++j) {
        long long curv = 1LL * b[j] * mid + carry;
        t[j] = int(curv % BASE);
        carry = curv / BASE;
      }
      t[m] = (int)carry; trim(t);
      int cmp = cmp_abs(t, cur);
      if (cmp <= 0) { best = mid; lo = mid + 1; }
      else { hi = mid - 1; }
    }
    // cur -= b * best
    if (best) {
      long long carry2 = 0; size_t m = b.size();
      for (size_t j = 0; j < m || carry2; ++j) {
        long long sub = (long long)(j < cur.size() ? cur[j] : 0) - (j < m ? 1LL * b[j] * best : 0) - carry2;
        if (sub < 0) { long long borrow = (-sub + BASE - 1) / BASE; sub += borrow * BASE; carry2 = borrow; } else carry2 = 0;
        if (j < cur.size()) cur[j] = int(sub % BASE); else cur.push_back(int(sub % BASE));
      }
      trim(cur);
    }
    q[i] = best;
  }
  trim(q); r = cur; trim(r);
}

// Member functions

int2048::int2048() { _sign = 0; _d.clear(); }

int2048::int2048(long long v) {
  _d.clear(); if (v == 0) { _sign = 0; return; }
  _sign = v < 0 ? -1 : 1; unsigned long long x = (v < 0) ? (unsigned long long)(-(v + 0LL)) : (unsigned long long)v;
  while (x) { _d.push_back(int(x % BASE)); x /= BASE; }
}

int2048::int2048(const std::string &s) { read(s); }

int2048::int2048(const int2048 &o) { _d = o._d; _sign = o._sign; }

void int2048::read(const std::string &s) {
  _d.clear(); _sign = 0; size_t i = 0; int sign = 1; if (i < s.size() && (s[i] == '+' || s[i] == '-')) { if (s[i] == '-') sign = -1; ++i; }
  while (i < s.size() && s[i] == '0') ++i;
  std::vector<int> chunks;
  for (size_t j = s.size(); j > i; ) {
    size_t start = (j >= (size_t)BASE_DIG ? j - BASE_DIG : i); if (start < i) start = i;
    long long x = 0; long long p10 = 1;
    for (size_t k = j; k > start; ) { --k; x += (s[k] - '0') * p10; p10 *= 10; }
    chunks.push_back(int(x)); j = start;
  }
  _d.swap(chunks); trim(_d); _sign = _d.empty() ? 0 : sign;
}

void int2048::print() {
  if (_sign == 0) { std::cout << 0; return; }
  if (_sign < 0) std::cout << '-';
  std::cout << _d.back();
  char buf[16];
  for (int i = (int)_d.size() - 2; i >= 0; --i) { std::snprintf(buf, sizeof(buf), "%09d", _d[i]); std::cout << buf; }
}

int2048 &int2048::add(const int2048 &o) {
  if (_sign == 0) { _d = o._d; _sign = o._sign; return *this; }
  if (o._sign == 0) { return *this; }
  if (_sign == o._sign) { _d = add_abs(_d, o._d); _sign = _d.empty() ? 0 : _sign; }
  else {
    int cmp = cmp_abs(_d, o._d);
    if (cmp == 0) { _d.clear(); _sign = 0; }
    else if (cmp > 0) { _d = sub_abs(_d, o._d); }
    else { _d = sub_abs(o._d, _d); _sign = o._sign; }
  }
  return *this;
}

int2048 add(int2048 lhs, const int2048 &rhs) { lhs.add(rhs); return lhs; }

int2048 &int2048::minus(const int2048 &o) {
  if (o._sign == 0) return *this;
  int2048 tmp = o; tmp._sign = -tmp._sign; return add(tmp);
}

int2048 minus(int2048 lhs, const int2048 &rhs) { lhs.minus(rhs); return lhs; }

int2048 int2048::operator+() const { return *this; }
int2048 int2048::operator-() const { int2048 r(*this); r._sign = -r._sign; if (r._d.empty()) r._sign = 0; return r; }

int2048 &int2048::operator=(const int2048 &o) { if (this != &o) { _d = o._d; _sign = o._sign; } return *this; }

int2048 &int2048::operator+=(const int2048 &o) { return add(o); }
int2048 operator+(int2048 a, const int2048 &b) { a += b; return a; }

int2048 &int2048::operator-=(const int2048 &o) { return minus(o); }
int2048 operator-(int2048 a, const int2048 &b) { a -= b; return a; }

int2048 &int2048::operator*=(const int2048 &o) {
  if (_sign == 0 || o._sign == 0) { _d.clear(); _sign = 0; return *this; }
  std::vector<int> r = mul_abs(_d, o._d);
  _d.swap(r); _sign = _d.empty() ? 0 : (_sign == o._sign ? 1 : -1);
  return *this;
}
int2048 operator*(int2048 a, const int2048 &b) { a *= b; return a; }

int2048 &int2048::operator/=(const int2048 &o) {
  if (o._sign == 0) { _d.clear(); _sign = 0; return *this; }
  if (_sign == 0) { _d.clear(); _sign = 0; return *this; }
  std::vector<int> aa = _d, bb = o._d, q, r;
  divmod_abs(aa, bb, q, r);
  int sgn = (_sign == o._sign) ? 1 : -1;
  if (sgn < 0 && !r.empty()) { // floor toward -inf
    // q = q + 1
    long long carry = 1; for (size_t i = 0; i < q.size() || carry; ++i) {
      if (i == q.size()) q.push_back(0);
      long long cur = q[i] + carry; q[i] = int(cur % BASE); carry = cur / BASE;
    }
  }
  trim(q); _d.swap(q); _sign = _d.empty() ? 0 : sgn; return *this;
}
int2048 operator/(int2048 a, const int2048 &b) { a /= b; return a; }

int2048 &int2048::operator%=(const int2048 &o) {
  if (o._sign == 0) { _d.clear(); _sign = 0; return *this; }
  if (_sign == 0) { _d.clear(); _sign = 0; return *this; }
  std::vector<int> aa = _d, bb = o._d, q, r;
  divmod_abs(aa, bb, q, r);
  if (_sign != o._sign && !r.empty()) {
    // r = bb - r to satisfy x % y = x - floor(x/y)*y
    r = sub_abs(bb, r);
  }
  trim(r);
  _d.swap(r);
  _sign = _d.empty() ? 0 : o._sign; // remainder takes divisor's sign under floor semantics
  return *this;
}
int2048 operator%(int2048 a, const int2048 &b) { a %= b; return a; }

std::istream &operator>>(std::istream &is, int2048 &x) {
  std::string s; is >> s; x.read(s); return is;
}
std::ostream &operator<<(std::ostream &os, const int2048 &x) {
  if (x._sign == 0) { os << 0; return os; }
  if (x._sign < 0) os << '-';
  os << x._d.back();
  char buf[16];
  for (int i = (int)x._d.size() - 2; i >= 0; --i) { std::snprintf(buf, sizeof(buf), "%09d", x._d[i]); os << buf; }
  return os;
}

bool operator==(const int2048 &a, const int2048 &b) { return a._sign == b._sign && a._d == b._d; }
bool operator!=(const int2048 &a, const int2048 &b) { return !(a == b); }
bool operator<(const int2048 &a, const int2048 &b) {
  if (a._sign != b._sign) return a._sign < b._sign;
  if (a._sign == 0) return false;
  int cmp = cmp_abs(a._d, b._d);
  return a._sign > 0 ? (cmp < 0) : (cmp > 0);
}
bool operator>(const int2048 &a, const int2048 &b) { return b < a; }
bool operator<=(const int2048 &a, const int2048 &b) { return !(b < a); }
bool operator>=(const int2048 &a, const int2048 &b) { return !(a < b); }

} // namespace sjtu
