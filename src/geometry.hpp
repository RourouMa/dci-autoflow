#pragma once
#include "field.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
namespace dci {
using namespace std;
struct Graph {
  array<int8_t, 22> a{};
  int8_t l = 0;
  auto operator<=>(const Graph &) const = default;
  int size() const { return 4 * l + l * (l - 1) / 2; }
  int edge(int i, int j) const {
    if (j < 4)
      return i * 4 + j;
    j -= 4;
    if (i > j)
      swap(i, j);
    return 4 * l + i * (2 * l - i - 1) / 2 + j - i - 1;
  }
  int at(int i, int j) const { return a[edge(i, j)]; }
  void add(int i, int j, int d) {
    int k = edge(i, j);
    int v = int(a[k]) + d;
    if (v < -127 || v > 127)
      throw runtime_error("index overflow");
    a[k] = v;
  }
  int weight(int i) const {
    int n = 0;
    for (int j = 0; j < l + 4; j++)
      if (j != i + 4)
        n += at(i, j);
    return n;
  }
  bool finite() const {
    for (int m = 3; m < (1 << l); m++) {
      int k = popcount(unsigned(m));
      if (k < 2)
        continue;
      int w = 0;
      for (int i = 0; i < l; i++)
        if (m >> i & 1)
          for (int j = 0; j < i; j++)
            if (m >> j & 1)
              w += at(i, j + 4);
      if (w >= 2 * (k - 1))
        return false;
    }
    return true;
  }
  Graph sub(int mask) const {
    Graph b;
    int idx[4];
    for (int i = 0; i < l; i++)
      if (mask >> i & 1) {
        idx[b.l] = i;
        copy_n(a.begin() + 4 * i, 4, b.a.begin() + 4 * b.l);
        ++b.l;
      }
    for (int i = 0; i < b.l; i++)
      for (int j = 0; j < i; j++)
        b.add(i, 4 + j, at(idx[i], 4 + idx[j]));
    return b;
  }
  Graph merge(int i, int j) const {
    auto b = *this;
    for (int h = 0; h < l + 4; h++)
      if (h != i + 4 && h != j + 4)
        b.add(i, h, at(j, h));
    return b.sub(((1 << l) - 1) ^ (1 << j));
  }
  vector<int> components() const {
    int pending = (1 << l) - 1;
    vector<int> v;
    while (pending) {
      int m = pending & -pending;
      for (int k = 0; k < l; k++)
        for (int i = 0; i < l; i++)
          if (m >> i & 1)
            for (int j = 0; j < l; j++)
              if (j != i && at(i, 4 + j))
                m |= 1 << j;
      v.push_back(m);
      pending ^= m;
    }
    return v;
  }
  Graph orbit() const {
    // Opposite pairs can be interchanged independently. For a fixed external
    // action only ties between equal external rows require internal
    // permutations.
    Graph best = *this;
    for (int s = 0; s < 4; s++) {
      Graph b = *this;
      for (int i = 0; i < l; i++)
        for (int j = 0; j < 2; j++)
          if (s >> j & 1)
            swap(b.a[4 * i + j], b.a[4 * i + 2 + j]);
      array<int, 4> u = {0, 1, 2, 3};
      auto lessrow = [&](int i, int j) {
        return lexicographical_compare(
            b.a.begin() + 4 * i, b.a.begin() + 4 * i + 4, b.a.begin() + 4 * j,
            b.a.begin() + 4 * j + 4);
      };
      for (int i = 1; i < l; i++)
        for (int j = i; j && lessrow(u[j], u[j - 1]); j--)
          swap(u[j], u[j - 1]);
      Graph c;
      c.l = l;
      for (int i = 0; i < l; i++)
        copy_n(b.a.begin() + 4 * u[i], 4, c.a.begin() + 4 * i);
      if (lexicographical_compare(best.a.begin(), best.a.begin() + 4 * l,
                                  c.a.begin(), c.a.begin() + 4 * l))
        continue;
      auto visit = [&](auto &&self, int i) -> void {
        if (i == l) {
          for (int j = 0; j < l; j++)
            for (int k = 0; k < j; k++)
              c.a[c.edge(j, 4 + k)] = b.at(u[j], 4 + u[k]);
          if (c < best)
            best = c;
          return;
        }
        int j = i + 1;
        while (j < l && !lessrow(u[i], u[j]))
          j++;
        do {
          self(self, j);
        } while (next_permutation(u.begin() + i, u.begin() + j));
      };
      visit(visit, 0);
    }
    return best;
  }
};
Graph join(Graph a, Graph b) {
  if (!a.l)
    return b;
  if (!b.l)
    return a;
  Graph c;
  c.l = a.l + b.l;
  if (c.l > 4)
    throw runtime_error("too many vertices");
  for (int i = 0; i < c.l; i++) {
    auto &h = i < a.l ? a : b;
    int d = i < a.l ? 0 : a.l;
    for (int j = 0; j < 4; j++)
      c.add(i, j, h.at(i - d, j));
    for (int j = d; j < i; j++)
      c.add(i, 4 + j, h.at(i - d, 4 + j - d));
  }
  return c;
}
struct Hash {
  size_t operator()(const Graph &g) const {
    size_t z = g.l;
    for (int i = 0; i < g.size(); i++)
      z = (z ^ uint8_t(g.a[i])) * 1099511628211ULL;
    return z;
  }
};
ostream &operator<<(ostream &o, const Graph &g) {
  o << int(g.l);
  for (int i = 0; i < g.size(); i++)
    o << ' ' << int(g.a[i]);
  return o;
}
istream &operator>>(istream &in, Graph &g) {
  int n;
  if (!(in >> n))
    return in;
  if (n < 0 || n > 4)
    throw runtime_error("loop count");
  g = {};
  g.l = n;
  for (int i = 0; i < g.size(); i++) {
    int a;
    if (!(in >> a) || abs(a) > 60)
      throw runtime_error("invalid graph");
    g.a[i] = a;
  }
  return in;
}
struct Pool {
  unordered_map<Graph, pair<int, F>, Hash> seen;
  unordered_map<Graph, int, Hash> ids;
  vector<Graph> graphs;
  pair<int, F> reduce(Graph a) {
    auto result = seen.try_emplace(a);
    if (!result.second)
      return result.first->second;
    vector<Graph> parts;
    F f = 1;
    for (int m : a.components()) {
      auto b = a.sub(m);
      int j = 0;
      if (b.l == 1)
        while (j < 4 && b.a[j] != 4)
          ++j;
      if (b.l == 1 && j < 4 && count(b.a.begin(), b.a.begin() + 4, 0) == 3) {
        F x = coord[j % 2];
        bool keep = tape.enabled;
        tape.enabled = true;
        f = f * inv(6 * x % p * x % p) % p;
        tape.enabled = keep;
      } else
        parts.push_back(b.orbit());
    }
    sort(parts.begin(), parts.end());
    Graph g;
    for (auto b : parts)
      g = join(g, b);
    int id = ids.emplace(g, graphs.size()).first->second;
    if (id == int(graphs.size()))
      graphs.push_back(g);
    return result.first->second = {id, f};
  }
};
using Row = vector<pair<int, F>>;
void clean(Row &r) {
  sort(r.begin(), r.end());
  size_t k = 0;
  for (auto [i, v] : r)
    if (v) {
      if (k && r[k - 1].first == i) {
        if (!(r[k - 1].second = mod(r[k - 1].second + v)))
          --k;
      } else
        r[k++] = {i, v};
    }
  r.resize(k);
}
Row sum_rows(const Row &r, const Row &q, F t) {
  Row h;
  h.reserve(r.size() + q.size());
  size_t i = 0;
  for (auto [j, u] : q) {
    while (i < r.size() && r[i].first < j)
      h.push_back(r[i++]);
    if (i < r.size() && r[i].first == j)
      u = mod(t * u + r[i++].second);
    else
      u = t * u % p;
    if (u)
      h.push_back({j, u});
  }
  h.insert(h.end(), r.begin() + i, r.end());
  return h;
}
void add(Row &r, const Row &q, F t) {
  if (t)
    r = sum_rows(r, q, t);
}
void unit(Row &r) {
  auto d = inv(r[0].second);
  for (auto &[i, v] : r)
    v = v * d % p;
}
} // namespace dci
