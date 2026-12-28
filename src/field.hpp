#pragma once
#include "tape.hpp"
#include <cstdint>
#include <stdexcept>
#include <tuple>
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
  int32_t v, u, w;
  int code;
  F(Base a = 0)
      : v(norm(a)), u(0), w(0), code(tape.literal(v > p / 2 ? v - p : v)) {}
  F(Base a, Base b, Base c, int i)
      : v(norm(a)), u(norm(b)), w(norm(c)), code(i) {}
  explicit operator bool() const { return v || u || w; }
  bool operator==(const F &b) const { return v == b.v && u == b.u && w == b.w; }
  auto operator<=>(const F &b) const {
    return std::tie(v, u, w) <=> std::tie(b.v, b.u, b.w);
  }
  friend F operator+(F x, F y) {
    return {Base(x.v) + y.v, Base(x.u) + y.u, Base(x.w) + y.w,
            tape.op('+', x.code, y.code)};
  }
  friend F operator-(F x, F y) {
    return {x.v - y.v, x.u - y.u, x.w - y.w, tape.op('-', x.code, y.code)};
  }
  friend F operator-(F x) {
    return {-x.v, -x.u, -x.w, tape.op('-', 0, x.code)};
  }
  friend F operator*(F x, F y) {
    return {Base(x.v) * y.v, Base(x.v) * y.u + Base(x.u) * y.v,
            Base(x.v) * y.w + Base(x.w) * y.v, tape.op('*', x.code, y.code)};
  }
  friend F operator%(F x, Base) { return x; }
};
inline F mod(F x) { return x; }
inline F inv(F x) {
  Base y = inverse(x.v);
  return {y, -y * y % p * x.u, -y * y % p * x.w, tape.op('/', x.code)};
}
inline F variable(Base t, int j) { return F(t, j == 0, j == 1, 3 + j); }
inline F coord[2];
} // namespace dci
