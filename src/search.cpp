#include "policy.hpp"
#include <random>
using namespace dci;
struct System {
  Pool pool;
  vector<Row> equations, piv;
  vector<int> id, order;
  vector<Graph> inputs;
  Set covered, local;
  int epoch = 0;
  size_t last_work = 0;

  Set prefer;
  // During the numerical pass store the lower part of the elimination. One
  // reverse sweep transports a mixture of entire differential rows back to
  // the original generated IBPs, including cancellations between pivot paths.
  struct Seed {
    size_t offset, limit;
    Graph top;
    bool local;
  };
  vector<Seed> seeds;
  bool tracing = false, collect = false;
  vector<Row> parents;
  vector<int> owner;
  vector<F> scale;
  void begin_lookup() {
    if (!collect)
      return;
    parents.clear();
    parents.resize(equations.size());
    owner.assign(pool.graphs.size(), -1);
    scale.assign(owner.size(), 0);
  }
  vector<int> locate(const vector<Row> &queries) {
    vector<F> z(order.size());
    mt19937_64 gen(178401);
    for (auto &r : queries) {
      F weight = Base(gen() % p);
      for (auto [j, a] : r)
        z[id.at(j)] = z[id.at(j)] + a * weight;
    }
    for (int j = 0; j < int(order.size()); j++)
      if (z[j] && owner[j] >= 0) {
        for (auto [k, a] : piv[j])
          if (k != j)
            z[k] = z[k] - z[j] * a;
      }
    vector<int> used;
    for (int j = int(order.size()) - 1; j >= 0; --j)
      if (z[j] && owner[j] >= 0) {
        int i = owner[j];
        used.push_back(i);
        F x = z[j] * scale[j];
        for (auto [k, a] : parents[i])
          z[k] = z[k] - x * a;
      }
    sort(used.begin(), used.end());
    return used;
  }
  void trace_queries(const Set &basis, vector<Row> &queries) {
    vector<Row> old;
    for (auto r : queries) {
      auto q = project(r);
      sort(q.begin(), q.end());
      old.push_back(move(q));
    }
    auto used = locate(queries);
    collect = false;
    cerr << "located " << used.size() << " of " << equations.size()
         << " native IBPs" << endl;
    vector<Row> selected;
    ofstream ids("selection.txt");
    tape.enabled = true;
    size_t pos = 0;
    for (auto seed : seeds) {
      if (pos == used.size())
        break;
      size_t first = seed.offset;
      if (size_t(used[pos]) < first)
        throw runtime_error("seed index order");
      if (size_t(used[pos]) >= seed.limit)
        continue;
      vector<Row> fresh;
      Emitter e{pool, fresh};
      if (seed.local)
        e.local(seed.top);
      else
        e.topology(seed.top);
      while (pos < used.size() && size_t(used[pos]) < first + fresh.size()) {
        int k = used[pos++];
        if (fresh.at(k - first) != equations.at(k))
          throw runtime_error("symbolic IBP mismatch");
        ids << k << " " << seed.local << " " << k - first << " " << seed.top
            << "\n";
        selected.push_back(move(fresh[k - first]));
      }
    }
    if (pos != used.size())
      throw runtime_error("missing seed for selected equation");
    sum.clear();
    bits.clear();
    ids.close();
    if (!ids)
      throw runtime_error("selection write");
    equations.swap(selected);
    selected.clear();
    parents.clear();
    owner.clear();
    scale.clear();
    prefer = basis;
    tape.enabled = true;
    sparse();
    vector<Tape::Key> outputs;
    map<Graph, int> col;
    for (auto g : basis)
      col[g] = col.size();
    for (int i = 0; i < int(queries.size()); i++) {
      auto r = project(queries[i]);
      sort(r.begin(), r.end());
      if (old[i] != r)
        throw runtime_error("selected IBPs changed the full query");
      for (auto [j, v] : r)
        outputs.push_back({i, col.at(pool.graphs[j]), v.code});
      if (i % 40 == 0)
        cerr << "trace row " << i << " nodes " << tape.nodes.size() << endl;
    }
    tape.write(outputs);
    tape.enabled = false;
  }

  // Sparse elimination with a degree bucket for each live column. Eliminate
  // higher loops first, then lower sectors, then the input labels.
  // The final stage can still remove a redundant preferred direction.
  void sparse() {
    begin_lookup();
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
    vector<vector<int>> groups(180);
    for (int i = n - 1; i >= 0; i--) {
      const auto &g = pool.graphs[i];
      int cost = min(16, complexity(g));
      // Give native basis graphs the last pivots. Within an index shell
      // choose the rarest column, then the shortest equation.
      level[i] = prefer.contains(g)
                     ? 179
                     : ((4 - g.l) * 2 + int(g.finite())) * 17 + 16 - cost;
      if (tape.enabled)
        level[i] = prefer.contains(g) ? 2 : (g.l == inputs.front().l ? 0 : 1);
      groups[level[i]].push_back(i);
    }
    order.clear();
    id.assign(n, -1);
    piv.clear();
    piv.resize(n);
    size_t work = 0;
    auto lookup = [](Row &r, int j) {
      auto it = lower_bound(r.begin(), r.end(), make_pair(j, F(0)));
      return it == r.end() || it->first != j ? F(0) : it->second;
    };
    for (int stage = 0; stage < int(groups.size()); stage++) {
      for (int j : groups[stage])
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
        if (collect) {
          owner[t] = k;
          scale[t] = z;
        }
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
          if (collect)
            parents[i].emplace_back(t, x);
          a[i] = sum_rows(h, r, -x);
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
          cerr << "pivot " << t + 1 << " level " << stage << " work " << work
               << endl;
        if (work > 15000000000ULL)
          throw runtime_error("dense core");
      }
    }
    last_work = work;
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
      if (covered.insert(g).second) {
        size_t a = equations.size();
        e.topology(g);
        seeds.push_back({a, equations.size(), g, false});
      }
    for (auto &g : extra)
      if (local.insert(g).second) {
        size_t a = equations.size();
        e.local(g);
        seeds.push_back({a, equations.size(), g, true});
      }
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
  void export_matrix(const Set &basis) {
    audit();
    map<Graph, int> col;
    for (auto g : basis)
      col[g] = col.size();
    ofstream h("connection.txt");
    int i = 0;
    tape.enabled = tracing;
    vector<Row> queries;
    auto emit = [&](Row r) {
      if (tracing)
        queries.push_back(r);
      tape.enabled = false;
      Row reduced = project(r);
      if (sample(r) != sample(reduced))
        throw runtime_error("query mismatch");
      for (auto [j, y] : reduced) {
        h << i << " " << col.at(pool.graphs[j]) << " ";
        h << y.v << " " << y.u << " " << y.w;

        h << "\n";
      }
      ++i;
      tape.enabled = tracing;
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
    tape.enabled = false;
    if (tracing)
      trace_queries(basis, queries);
  }
  bool run(int steps) {
    tape.enabled = false;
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
    for (auto g : inputs)
      prefer.insert(pool.graphs[pool.reduce(g).first]);
    for (auto &g : c)
      nearby(g, next);
    cerr << "start " << c.size() << " " << next.size() << endl;
    Set request(inputs.begin(), inputs.end());
    request.insert(prefer.begin(), prefer.end());
    ofstream log("rounds.tsv"), decisions("decisions.tsv");
    log << "round\tseeds\tlocal\trows\tcolumns\twork\tqueried\tcandidates\tunsa"
           "fe\tresidual_rank\tmax_cost\tproposed\taccepted\tseconds\n";
    decisions << "round\taction\tgrowth_rank\toutward\tcost\tgraph\n";
    for (int round = 0; round < steps; round++) {
      auto started = chrono::steady_clock::now();
      generate(next, extra);
      for (auto g : request)
        for (int k = 0; k < 2; k++)
          derivative(pool, g, k);
      collect = tracing;
      sparse();
      Set basis, seen;
      Residual residual;
      auto enqueue = [&](Row r) {
        Row missing;
        for (auto [j, w] : project(r)) {
          auto g = pool.graphs[j];
          basis.insert(g);
          if (!request.contains(g))
            missing.emplace_back(j, w);
        }
        residual.include(move(missing));
      };
      for (auto g : inputs)
        enqueue({pool.reduce(g)});
      for (auto g : prefer)
        enqueue({pool.reduce(g)});
      while (true) {
        size_t before = seen.size();
        for (auto g : Set(basis))
          if (request.contains(g) && seen.insert(g).second)
            for (int axis : {0, 1})
              enqueue(derivative(pool, g, axis));
        if (before == seen.size())
          break;
      }

      // Tentatively differentiate the new finite representatives on this
      // very pool. Keep unseen columns as independent residuals for scoring.
      vector<Proposal> choices;
      int bad = 0, max_cost = 0;
      bool complete = true;
      for (auto g : basis) {
        max_cost = max(max_cost, complexity(g));
        if (!g.finite()) {
          ++bad;
          complete = false;
        }
        if (seen.contains(g))
          continue;
        Proposal t{g, 0, 0, !g.finite()};
        if (!t.unsafe) {
          Residual growth;
          for (int axis : {0, 1}) {
            Row known, tail;
            for (auto [j, w] : derivative(pool, g, axis)) {
              if (j < int(id.size()))
                known.emplace_back(j, w);
              else
                tail.emplace_back(j, w);
            }
            for (auto [j, w] : project(known))
              if (!basis.contains(pool.graphs[j]))
                tail.emplace_back(j, w);
            if (!tail.empty())
              complete = false;
            for (auto [j, w] : tail)
              t.outward =
                  max(t.outward, complexity(pool.graphs[j]) - complexity(g));
            growth.include(move(tail));
          }
          t.growth = growth.pivots.size();
        }
        choices.push_back(t);
      }
      bool accept = complete && !basis.empty() && basis.size() <= cover_limit;
      sort(choices.begin(), choices.end(),
           [](auto &a, auto &b) { return a.score() < b.score(); });
      size_t budget = cover_limit;
      for (auto &t : choices) {
        auto g = t.graph;
        const char *action = "verify";
        if (!accept) {
          if (!t.unsafe && !budget)
            action = "defer";
          else {
            if (!t.unsafe) {
              request.insert(g);
              --budget;
            }
            if (!local.contains(g))
              supplement(g, next, extra);
            action = t.unsafe ? "eliminate" : "seed";
          }
        }
        decisions << epoch << '\t' << action << '\t' << t.growth << '\t'
                  << t.outward << '\t' << complexity(g) << '\t' << g << '\n';
      }
      if (!accept)
        for (auto g : seen)
          if (!local.contains(g))
            supplement(g, next, extra);
      for (auto &g : covered)
        next.erase(g);
      cerr << "reach " << basis.size() << " unsafe " << bad << " pending "
           << next.size() << " " << extra.size() << " residual rank "
           << residual.pivots.size() << endl;
      log << epoch << '\t' << covered.size() << '\t' << local.size() << '\t'
          << equations.size() << '\t' << id.size() << '\t' << last_work << '\t'
          << seen.size() << '\t' << basis.size() << '\t' << bad << '\t'
          << residual.pivots.size() << '\t' << max_cost << '\t' << next.size()
          << '\t' << (accept ? basis.size() : 0) << '\t'
          << chrono::duration<double>(chrono::steady_clock::now() - started)
                 .count()
          << endl;
      decisions.flush();
      if (!log || !decisions)
        throw runtime_error("decision log write");
      if (accept) {
        export_matrix(basis);
        ofstream file("basis.txt");
        for (auto g : basis)
          file << g << '\n';
        file.close();
        return bool(file);
      }
      if (next.size() > 40000 || basis.size() > 1700)
        throw runtime_error("frontier resource limit");
      if (next.empty() && extra.empty())
        throw runtime_error("stalled frontier");
    }
    return false;
  }
};
int main(int argc, char **argv) try {
  System s;
  s.tracing = argc > 4 && string(argv[4]) == "trace";
  coord[0] = variable(argc > 2 ? stoi(argv[2]) : 11, 0);
  coord[1] = variable(argc > 3 ? stoi(argv[3]) : 17, 1);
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
