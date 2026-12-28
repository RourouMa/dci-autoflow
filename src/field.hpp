#pragma once
#include <cstdint>
#include <stdexcept>
namespace dci {
using Base = int64_t;
inline constexpr Base p = 2147483647;
inline Base norm(Base x) {
  x %= p;
  return x < 0 ? x + p : x;
}
inline Base inverse(Base x) {
  if (!x)
    throw std::runtime_error("zero pivot");
  Base r = 1;
  for (Base k = p - 2; k > 0; k >>= 1, x = x * x % p)
    if (k & 1)
      r = r * x % p;
  return r;
}

struct F {
  Base v, u, w;
  F(Base a = 0, Base b = 0, Base c = 0) : v(norm(a)), u(norm(b)), w(norm(c)) {}
  explicit operator bool() const { return v || u || w; }
  auto operator<=>(const F &) const = default;
  friend F operator+(F x, F y) { return {x.v + y.v, x.u + y.u, x.w + y.w}; }
  friend F operator-(F x, F y) { return {x.v - y.v, x.u - y.u, x.w - y.w}; }
  friend F operator-(F x) { return {-x.v, -x.u, -x.w}; }
  friend F operator*(F x, F y) {
    return {x.v * y.v, x.v * y.u + x.u * y.v, x.v * y.w + x.w * y.v};
  }
  friend F operator%(F x, Base) { return x; }
};
inline F mod(F x) { return x; }
inline F inv(F x) {
  Base y = inverse(x.v);
  return {y, -y * y % p * x.u, -y * y % p * x.w};
}
inline F variable(Base t, int j) { return F(t, j == 0, j == 1); }
inline F coord[2];
} // namespace dci
