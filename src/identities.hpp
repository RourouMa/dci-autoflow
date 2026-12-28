#pragma once
#include "geometry.hpp"
namespace dci {
// Generate cone-tangent differences before imposing any coincidence tests.
// A tag survives only inside a topology: the symmetry quotient is taken
// AFTER its obstruction coefficients cancel, never on the tags themselves.
struct Emitter {
  Emitter(Pool &p, vector<Row> &r) : pool(p), rows(r) {}
  Pool &pool;
  vector<Row> &rows;
  long primitives = 0, combos = 0, blocked = 0, contacts = 0;
  map<tuple<int, int, Graph>, int> tags;
  vector<Row> kernel;
  int tag(int kind, int edge, const Graph &g) {
    return tags.emplace(make_tuple(kind, edge, g), -1 - int(tags.size()))
        .first->second;
  }
  void submit(Row r) {
    ++primitives;
    clean(r);
    bool combined = false;
    while (!r.empty() && r[0].first < 0) {
      int j = -1 - r[0].first;
      if (j >= int(kernel.size()))
        kernel.resize(j + 1);
      if (kernel[j].empty()) {
        unit(r);
        kernel[j] = move(r);
        ++blocked;
        return;
      }
      add(r, kernel[j], p - r[0].second);
      combined = true;
    }
    if (!r.empty()) {
      if (combined)
        ++combos;
      rows.push_back(move(r));
    }
  }
  void term(Row &r, const Graph &g, F c) {
    if (!c)
      return;
    int n = 0;
    bool bad = false;
    for (int j = 4 * g.l; j < g.size(); j++) {
      n += g.a[j] >= 2;
      bad |= g.a[j] >= 3;
    }
    if (n >= 2 || bad) {
      r.emplace_back(tag(1, 0, g), mod(c));
      return;
    }
    if (n)
      for (int i = 0; i < g.l; i++)
        for (int j = 0; j < i; j++)
          if (g.at(i, 4 + j) == 2)
            r.emplace_back(tag(2, g.edge(i, 4 + j), g.merge(i, j)), mod(c));
    auto [u, v] = pool.reduce(g);
    r.emplace_back(u, mod(c) * v % p);
  }
  // Vector pointing from vertex k towards vertex v (external labels 0..3).
  void action(Row &r, Graph s, int k, int v, F sign) {
    for (int w = 0; w < s.l + 4; w++)
      if (w != k + 4) {
        int e = s.at(k, w);
        if (!e)
          continue;
        if (w >= 4 && e >= 2) {
          Graph h = s.merge(k, w - 4);
          if (w == v) {
            term(r, h, 2 * sign);
            ++contacts;
          } else
            r.emplace_back(tag(3, 0, h), mod(2 * sign));
        }
        Graph h = s;
        h.add(k, w, 1);
        F c = e * sign;
        if (v < 4 && w < 4) {
          if ((v ^ w) & 1)
            continue;
          F t = coord[v & 1];
          c = mod(c) * mod(v == w ? 2 * t : t * t + 1) % p;
        } else if (v == w)
          continue;
        else if (w >= 4)
          h.add(w - 4, v, -1);
        else
          h.add(v - 4, w, -1);
        term(r, h, c);
      }
  }
  void topology(Graph top) {
    tags.clear();
    kernel.clear();
    for (int k = 0; k < top.l; k++) {
      // s has weight 3 at k and weight 5 at the vertex of an internal vector.
      // All seeds beneath top are obtained by removing nonnegative edge powers.
      map<Graph, int> base;
      for (int v = 0; v < top.l + 4; v++)
        if (v != k + 4) {
          int need[4] = {};
          bool ok = true;
          int sum = 0;
          for (int i = 0; i < top.l; i++) {
            need[i] = top.weight(i) - 4 + (i == k) - (v == 4 + i);
            sum += need[i];
            if (need[i] < 0)
              ok = false;
          }
          if (!ok)
            continue;
          Graph s = top;
          auto rec = [&](auto &&self, int pos, int left) -> void {
            if (!left) {
              auto g = s;
              g.add(k, v, -1);
              auto [it, fresh] = base.emplace(g, v);
              if (fresh)
                return;
              int u = it->second;
              Graph a = g;
              a.add(k, u, 1);
              Row r;
              action(r, s, k, v, 1);
              action(r, a, k, u, -1);
              submit(move(r));
              return;
            }
            for (int j = pos; j < top.size(); j++) {
              int i = j / 4, h = -1;
              if (j >= 4 * top.l) {
                for (i = 0; i < top.l; i++) {
                  int start = top.edge(i, 4 + i + 1);
                  if (j < start + top.l - i - 1) {
                    h = i + 1 + j - start;
                    break;
                  }
                }
              }
              if (!need[i] || (h >= 0 && !need[h]))
                continue;
              --need[i];
              if (h >= 0)
                --need[h];
              s.a[j]--;
              self(self, j, left - 1 - (h >= 0));
              s.a[j]++;
              ++need[i];
              if (h >= 0)
                ++need[h];
            }
          };
          rec(rec, 0, sum);
        }
    }
  }
  void local(Graph a) {
    tags.clear();
    kernel.clear();
    for (int i = 0; i < a.l; i++)
      for (int v = 0; v < a.l + 4; v++)
        if (v != i + 4)
          for (int w = 0; w < v; w++)
            if (w != i + 4) {
              Graph r = a, s = a;
              r.add(i, v, -1);
              s.add(i, w, -1);
              // An internal vector needs one additional denominator at its
              // endpoint.
              if (v >= 4 || w >= 4)
                continue;
              Row h;
              action(h, r, i, w, 1);
              action(h, s, i, v, -1);
              submit(move(h));
            }
  }
};
Row derivative(Pool &pool, Graph g, int axis) {
  Row r;
  F t = coord[axis], den = inv(mod(t * t - 1));
  int sum = 0;
  for (int k = 0; k < g.l; k++)
    for (int j = axis; j < 4; j += 2) {
      int e = g.at(k, j);
      if (!e)
        continue;
      Graph h = g;
      h.add(k, j, 1);
      h.add(k, j ^ 2, -1);
      auto [i, c] = pool.reduce(h);
      r.emplace_back(i, mod(e) * den % p * c % p);
      sum += e;
    }
  auto [i, c] = pool.reduce(g);
  r.emplace_back(i, mod(-sum * t) * den % p * c % p);
  clean(r);
  return r;
}
using Set = set<Graph>;
void nearby(Graph a, Set &next) {
  next.insert(a.orbit());
  for (int j = 0; j < a.size(); j++)
    if (a.a[j] > 0) {
      Graph b = a;
      b.a[j]++;
      if (j < 4 * a.l || b.a[j] <= 2)
        next.insert(b.orbit());
      if (j < 4 * a.l)
        continue;
      for (int k = 0; k < a.l; k++)
        for (int i = 0; i < k; i++)
          if (j == a.edge(i, k + 4))
            for (int h : {i, k})
              for (int w = 0; w < 4; w++)
                if (a.at(h, w) > 0) {
                  Graph c = b;
                  c.add(h, w, -1);
                  next.insert(c.orbit());
                }
    }
}
void corners(Graph a, Set &out) {
  Graph g = a;
  auto rec = [&](auto &&self, int pos) -> void {
    if (pos == 4 * a.l) {
      out.insert(g.orbit());
      return;
    }
    if (pos >= a.size()) {
      self(self, 0);
      return;
    }
    if (pos > 4 * a.l) {
      for (int i = a.a[pos]; i <= max(0, int(a.a[pos])); i++) {
        g.a[pos] = i;
        self(self, pos + 1);
      }
      return;
    }
    int j = pos / 4;
    int lo = a.a[pos] < 0 ? a.a[pos] : 0, hi = a.a[pos] > 0 ? 5 : 0;
    if (pos % 4 == 3) {
      int w = 4 - g.weight(j) + g.a[pos];
      if (w >= lo && w <= hi) {
        g.a[pos] = w;
        self(self, pos + 1);
      }
      return;
    }
    for (int v = lo; v <= hi; v++) {
      g.a[pos] = v;
      self(self, pos + 1);
    }
  };
  auto inner = [&](auto &&self, int pos) -> void {
    if (pos == a.size()) {
      rec(rec, 0);
      return;
    }
    for (int v = a.a[pos]; v <= max(0, int(a.a[pos])); v++) {
      g.a[pos] = v;
      self(self, pos + 1);
    }
  };
  inner(inner, 4 * a.l);
}
} // namespace dci
