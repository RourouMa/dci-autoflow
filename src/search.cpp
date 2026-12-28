#include "identities.hpp"
#include <random>
using namespace dci;
int style = 0;
using Score = array<int, 11>;
Score score(const Graph &g) {
  int pos = 0, neg = 0, sq = 0, peak = 0, raised = 0, links = 0, den = 0;
  for (int i = 0; i < g.size(); i++) {
    int a = g.a[i];
    pos += max(a, 0);
    neg += max(-a, 0);
    peak = max(peak, abs(a));
    sq += a * a;
    raised += max(a - 1, 0);
    links += i >= 4 * g.l && a;
    den += a > 0;
  }
  int inner = 0, inverse = 0, paircount = 0;
  for (int j = 4 * g.l; j < g.size(); j++) {
    inner += max(0, int(g.a[j]));
    inverse -= min(0, int(g.a[j]));
    paircount += g.a[j] > 0;
  }
  int connected = g.components().size() <= 1;
  if (style == 1)
    return {g.l,  connected, !g.finite(), neg + raised, den,
            peak, sq,        inner,       links};
  if (style == 2)
    return {g.l, !g.finite(), connected, den,  raised,
            neg, inner,       inverse,   peak, sq};
  if (style == 3)
    return {g.l, connected, !g.finite(), inner + inverse, inner, den, raised,
            neg, peak,      sq};
  if (style == 4)
    return {g.l, !g.finite(), connected, pos, den, neg, peak, sq, inner};
  if (style == 5)
    return {g.l, !g.finite(), connected, den, sq, raised, neg, peak, inner};
  if (style == 6)
    return {g.l, !g.finite(), connected, neg + raised, sq, den, peak, inner};
  return {g.l,
          !g.finite(),
          int(g.components().size() <= 1),
          den,
          neg,
          raised,
          peak,
          sq,
          links,
          pos,
          0};
}
struct System {
  Pool pool;
  vector<Row> equations, piv;
  vector<int> id, order;
  vector<Graph> inputs;
  Set covered, local;
  int epoch = 0;

  Set prefer;
  // Sparse elimination with a degree bucket for each live column. Eliminate
  // four-loop and auxiliary columns first, then sources, then preferred labels.
  // The final stage can still remove a redundant preferred direction.
  void sparse() {
    const int n = pool.graphs.size();
    auto a = equations;
    vector<vector<int>> use(n);
    vector<int> deg(n), prev(n, -1), next(n, -1), head(a.size() + 1, -1);
    int low = head.size();
    auto unlink = [&](int j) {
      if (!deg[j])
        return;
      if (prev[j] < 0)
        head[deg[j]] = next[j];
      else
        next[prev[j]] = next[j];
      if (next[j] >= 0)
        prev[next[j]] = prev[j];
    };
    auto delta = [&](int j, int d) {
      unlink(j);
      deg[j] += d;
      if (!deg[j])
        return;
      int b = deg[j];
      low = min(low, b);
      prev[j] = -1;
      next[j] = head[b];
      if (head[b] != -1)
        prev[head[b]] = j;
      head[b] = j;
    };
    for (int i = 0; i < int(a.size()); i++)
      for (auto [j, v] : a[i])
        use[j].push_back(i);
    vector<int> level(n);
    for (int i = 0; i < n; i++)
      level[i] =
          prefer.contains(pool.graphs[i])
              ? 2
              : ((pool.graphs[i].l == 4 || pool.graphs[i].a[0] == -127) ? 0
                                                                        : 1);
    order.clear();
    id.assign(n, -1);
    piv.clear();
    piv.resize(n);
    size_t work = 0;
    auto lookup = [](Row &r, int j) {
      auto it = lower_bound(r.begin(), r.end(), make_pair(j, F(0)));
      return it == r.end() || it->first != j ? F(0) : it->second;
    };
    for (int stage : {0, 1, 2}) {
      for (int j = n - 1; j >= 0; j--)
        if (level[j] == stage) {
          int nn = 0;
          if (!stage)
            nn = use[j].size();
          else {
            sort(use[j].begin(), use[j].end());
            use[j].erase(unique(use[j].begin(), use[j].end()), use[j].end());
            for (int i : use[j])
              if (lookup(a[i], j))
                nn++;
          }
          if (nn)
            delta(j, nn);
        }
      while (true) {
        while (low < int(head.size()) && head[low] < 0)
          low++;
        if (low == int(head.size()))
          break;
        int j = head[low], k = -1;
        auto &b = use[j];
        for (int i : b)
          if ((k < 0 || a[i].size() < a[k].size()) && lookup(a[i], j))
            k = i;
        if (k < 0)
          throw runtime_error("empty pivot");
        int t = order.size();
        order.push_back(j);
        id[j] = t;
        piv[t] = move(a[k]);
        auto &r = piv[t];
        F z = inv(lookup(r, j));
        for (auto &[c, v] : r) {
          v = v * z % p;
          if (level[c] == stage)
            delta(c, -1);
        }
        for (int i : b) {
          F x = lookup(a[i], j);
          if (!x)
            continue;
          Row h = move(a[i]);
          a[i] = h;
          add(a[i], r, p - x);
          auto &after = a[i];
          size_t m = 0, u = 0;
          while (m < h.size() || u < after.size()) {
            int c = m < h.size() ? h[m].first : n,
                d = u < after.size() ? after[u].first : n;
            if (c < d && level[c] == stage)
              delta(c, -1);
            if (d < c) {
              if (level[d] == stage)
                delta(d, 1);
              use[d].push_back(i);
            }
            m += c <= d;
            u += d <= c;
          }
          work += after.size();
        }
        vector<int>().swap(b);
        if ((t + 1) % 50000 == 0)
          cerr << "pivot " << t + 1 << " work " << work << endl;
        if (work > 9600000000ULL)
          throw runtime_error("dense core");
      }
    }
    cerr << "rank " << order.size() << " of " << n << " work " << work << endl;
    for (int j = 0; j < n; j++)
      if (id[j] == -1) {
        id[j] = order.size();
        order.push_back(j);
      }
    for (auto &r : piv)
      for (auto &[j, x] : r)
        j = id[j];
  }
  void rank() {
    int n = pool.graphs.size();
    id.resize(n);
    order.resize(n);
    iota(order.begin(), order.end(), 0);
    vector<Score> scores;
    for (const auto &g : pool.graphs)
      scores.push_back(score(g));
    for (int j = 0; j < n; j++)
      if (prefer.contains(pool.graphs[j]))
        scores[j] = {-1};
    sort(order.begin(), order.end(), [&](int a, int b) {
      return tie(scores[a], pool.graphs[a]) > tie(scores[b], pool.graphs[b]);
    });
    for (int i = 0; i < n; i++)
      id[order[i]] = i;
    vector<Row> mat = equations;
    piv.clear();
    piv.resize(n);
    vector<vector<int>> bucket(n);
    for (int i = 0; i < int(mat.size()); i++) {
      auto &r = mat[i];
      for (auto &[j, v] : r)
        j = id[j];
      sort(r.begin(), r.end());
      bucket[r[0].first].push_back(i);
    }
    size_t rank = 0, work = 0;
    for (int j = 0; j < n; j++)
      if (!bucket[j].empty()) {
        auto &b = bucket[j];
        int k = *min_element(b.begin(), b.end(), [&](int x, int y) {
          return mat[x].size() < mat[y].size();
        });
        piv[j] = move(mat[k]);
        unit(piv[j]);
        ++rank;
        for (int i : b)
          if (i != k) {
            Row &r = mat[i];
            add(r, piv[j], p - r[0].second);
            work += r.size();
            if (!r.empty())
              bucket[r[0].first].push_back(i);
          }
        if (work > 820000000ULL)
          throw runtime_error("fill limit");
      }
    cerr << "rank " << rank << " of " << n << " work " << work << endl;
  }
  vector<F> sum;
  vector<uint64_t> bits;
  Row project(Row r) {
    Row result;
    sum.resize(id.size());
    bits.resize((id.size() + 63) / 64);
    size_t first = bits.size();
    for (auto [j, v] : r) {
      int k = id.at(j);
      sum[k] = mod(sum[k] + v);
      bits[k / 64] |= uint64_t(1) << (k % 64);
      first = min(first, size_t(k / 64));
    }
    for (size_t w = first; w < bits.size(); w++)
      while (bits[w]) {
        int j = int(64 * w + countr_zero(bits[w]));
        bits[w] &= bits[w] - 1;
        F v = sum[j];
        if (!v)
          continue;
        sum[j] = 0;
        if (piv[j].empty()) {
          result.emplace_back(order[j], v);
          continue;
        }
        for (auto [k, x] : piv[j])
          if (k != j) {
            sum[k] = mod(sum[k] - v * x);
            bits[k / 64] |= uint64_t(1) << (k % 64);
          }
      }
    return result;
  }
  void generate(Set &next, Set &extra) {
    Emitter e{pool, equations};
    for (auto &g : next)
      if (covered.insert(g).second)
        e.topology(g);
    for (auto &g : extra)
      if (local.insert(g).second)
        e.local(g);
    cerr << "round " << ++epoch << " tops " << covered.size() << " vectors "
         << e.primitives << " blocked " << e.blocked << " combined " << e.combos
         << " contacts " << e.contacts << " rows " << equations.size() << endl;
    next.clear();
    extra.clear();
  }
  // Evaluate the entire original system and every requested projection on
  // two independent assignments of its free columns. Keep first derivatives
  // in these checks so a wrong chain rule also fails.
  using Samples = std::array<F, 2>;
  vector<Samples> values;
  Samples sample(const Row &r) {
    Samples z{};
    for (auto [j, c] : r)
      for (int i = 0; i < 2; i++)
        z[i] = z[i] + c * values.at(j)[i];
    return z;
  }
  void audit() {
    mt19937_64 rng(20261228);
    values.resize(order.size());
    for (int j = int(order.size()) - 1; j >= 0; j--) {
      auto &z = values[order[j]];
      if (piv[j].empty())
        for (auto &v : z)
          v = Base(rng() % p);
      else {
        bool found = false;
        for (auto [k, c] : piv[j]) {
          if (k < j)
            throw runtime_error("pivot order");
          if (k == j) {
            found = (c == F(1));
            continue;
          }
          for (int i = 0; i < 2; i++)
            z[i] = z[i] - c * values[order[k]][i];
        }
        if (!found)
          throw runtime_error("unnormalized pivot");
      }
    }
    for (auto &r : equations)
      if (sample(r) != Samples{})
        throw runtime_error("IBP replay failed");
    cerr << "checked " << equations.size() << " equations on 2 assignments"
         << endl;
  }
  // A factorized integral is a product of lower integrals. Expand the factors
  // through the existing pivots before selecting an extra direction. Formal
  // monomials need no numerical values for the integrals themselves.
  bool products(const Set &basis) {
    using Monomial = vector<int>;
    using Poly = map<Monomial, F>;
    auto one = pool.reduce(Graph{});
    if (one.first >= int(id.size()))
      return false;
    auto unit_image = project({one});
    if (unit_image.size() != 1)
      return false;
    auto [scalar, mult] = unit_image.front();
    F constant = inv(mult);
    // Recurse only to lower loop orders. Missing factors remain independent.
    auto expand = [&](auto &&self, int j) -> Poly {
      if (j == scalar)
        return {{Monomial{}, constant}};
      Graph g = pool.graphs[j];
      auto parts = g.components();
      if (parts.size() < 2)
        return {{Monomial{j}, F(1)}};
      Poly result{{Monomial{}, F(1)}};
      for (int m : parts) {
        auto item = pool.reduce(g.sub(m));
        if (item.first >= int(id.size()))
          return {{Monomial{j}, F(1)}};
        Poly q;
        for (auto [k, c] : project({item})) {
          if (pool.graphs[k].l >= g.l)
            return {{Monomial{j}, F(1)}};
          for (auto &[v, b] : self(self, k)) {
            for (auto &[u, a] : result) {
              Monomial w = u;
              w.insert(w.end(), v.begin(), v.end());
              sort(w.begin(), w.end());
              q[w] = q[w] + a * b * c;
            }
          }
        }
        result = move(q);
      }
      return result;
    };
    map<Monomial, pair<Poly, Row>> pivot;
    bool added = false;
    for (bool first : {true, false})
      for (auto g : basis)
        if (prefer.contains(g) == first) {
          int j = pool.reduce(g).first;
          Poly poly = expand(expand, j);
          Row witness{{j, F(1)}};
          while (!poly.empty()) {
            auto [m, c] = *poly.begin();
            if (!c) {
              poly.erase(poly.begin());
              continue;
            }
            auto it = pivot.find(m);
            if (it == pivot.end()) {
              F d = inv(c);
              for (auto &[key, v] : poly)
                v = v * d;
              for (auto &[i, v] : witness)
                v = v * d;
              pivot.emplace(m, make_pair(poly, witness));
              break;
            }
            for (auto &[key, v] : it->second.first)
              poly[key] = poly[key] - c * v;
            add(witness, it->second.second, -c);
          }
          if (poly.empty() && !witness.empty()) {
            cerr << "product identity " << witness.size() << " terms" << endl;
            equations.push_back(move(witness));
            added = true;
          }
        }
    return added;
  }
  void export_matrix(const Set &basis) {
    audit();
    map<Graph, int> col;
    for (auto g : basis)
      col[g] = col.size();
    ofstream h("connection.txt");
    int i = 0;
    auto emit = [&](Row r) {
      Row reduced = project(r);
      if (sample(r) != sample(reduced))
        throw runtime_error("query mismatch");
      for (auto [j, y] : reduced) {
        h << i << " " << col.at(pool.graphs[j]) << " ";
        h << y.v << " " << y.u << " " << y.w;

        h << "\n";
      }
      ++i;
    };
    for (int a = 0; a < 2; a++)
      for (auto g : basis)
        emit(derivative(pool, g, a));
    ofstream probes("probes.txt");
    vector<Graph> check = inputs;
    for (auto g : prefer)
      if (!basis.contains(g))
        check.push_back(g);
    for (auto g : check) {
      probes << g << "\n";
      emit({pool.reduce(g)});
      for (int axis : {0, 1})
        emit(derivative(pool, g, axis));
    }
    probes.close();
    if (!probes)
      throw runtime_error("write");
    h.close();
    if (!h)
      throw runtime_error("write");
  }
  bool run(int steps) {
    Set next, extra, c;
    for (auto &g : inputs) {
      if (g.l < 1 || !g.finite())
        throw runtime_error("invalid input graph");
      for (int i = 0; i < g.l; i++)
        if (g.weight(i) != 4)
          throw runtime_error("weight");
      pool.reduce(g);
      corners(g, c);
    }
    for (auto &g : c)
      nearby(g, next);
    cerr << "start " << c.size() << " " << next.size() << endl;
    Set request(inputs.begin(), inputs.end());
    request.insert(prefer.begin(), prefer.end());
    for (int round = 0; round < steps; round++) {
      generate(next, extra);
      for (auto g : request)
        for (int k = 0; k < 2; k++)
          derivative(pool, g, k);
      rank();
      Set basis, seen;
      auto enqueue = [&](Row r) {
        for (auto [j, w] : project(r))
          basis.insert(pool.graphs[j]);
      };
      for (auto g : inputs) {
        auto h = pool.reduce(g);
        enqueue({h});
      }
      // Complete the declared source sector, including independent homogeneous
      // directions that need not occur on a path from a target at this point.
      for (auto g : prefer)
        enqueue({pool.reduce(g)});
      for (int k = 0; k <= 600; k++) {
        size_t before = seen.size();
        for (auto g : Set(basis))
          if (request.contains(g) && seen.insert(g).second)
            for (int axis : {0, 1})
              enqueue(derivative(pool, g, axis));
        if (before == seen.size())
          break;
      }
      int bad = 0;
      int levels[5] = {};
      for (auto &g : basis) {
        if (!g.finite() || g.a[0] == -127)
          bad++;
        levels[g.l]++;
        request.insert(g);
        if (!g.l)
          continue;
        if (!local.contains(g)) {
          extra.insert(g);
          nearby(g, next);
          for (int i = 0; i < g.l; i++)
            for (int j = 0; j < g.l; j++)
              if (i != j && g.at(i, 4 + j) < 0) {
                Graph h = g;
                h.add(i, j + 4, 1);
                next.insert(h.orbit());
              }
        }
        for (int k = 0; k < 2; k++)
          for (auto [j, v] : derivative(pool, g, k)) {
            if (j >= int(id.size()))
              nearby(pool.graphs[j], next);
          }
      }
      for (auto &g : covered)
        next.erase(g);
      cerr << "reach " << basis.size() << " levels ";
      for (int i : levels)
        cerr << i << " ";
      cerr << " unsafe " << bad << " pending " << next.size() << " "
           << extra.size() << endl;
      {
        ofstream o("miss");
        for (auto g : basis)
          if (!prefer.contains(g))
            o << g << "\n";
      }
      if (basis.size() > 600 || next.size() > 50000)
        return false;
      if (!basis.empty() && seen.size() == basis.size() && next.empty() &&
          extra.empty() && !bad) {
        export_matrix(basis);
        ofstream file("basis.txt");
        for (auto &g : basis)
          file << g << '\n';
        file.close();
        return bool(file);
      }
    }
    return false;
  }
};
int main(int argc, char **argv) try {
  if (argc > 2)
    style = stoi(argv[2]);
  System s;
  coord[0] = variable(argc > 3 ? stoi(argv[3]) : 11, 0);
  coord[1] = variable(argc > 4 ? stoi(argv[4]) : 17, 1);
  Graph g;
  while (cin >> g)
    s.inputs.push_back(g);
  if (s.inputs.empty())
    return 1;
  return s.run(argc > 1 ? stoi(argv[1]) : 12) ? 0 : 2;
} catch (exception &e) {
  cerr << e.what() << endl;
  return 1;
}
