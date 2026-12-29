#include "lower.hpp"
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
  int rank = 0;
  size_t processed = 0;
  bool cache_maps = false, factor_outputs = true;
  bool incremental = true, shared_sources = true;
  size_t prefix = 0;
  int kept = 0;
  double projection_seconds = 0, elimination_seconds = 0;
  using Clock = chrono::steady_clock;
  static double elapsed(Clock::time_point start) {
    return chrono::duration<double>(Clock::now() - start).count();
  }
  vector<int> blocks;

  // Given sum(z_j * column_j), express its pivot coefficients in this prefix.
  void forward(vector<F> &z, int limit) const {
    for (int j = 0; j < limit; ++j)
      if (z[j])
        for (auto [k, a] : piv[j])
          if (k != j && k < limit)
            z[k] = z[k] - z[j] * a;
  }
  vector<int> locate(const vector<Row> &queries) {
    vector<F> z(order.size());
    mt19937_64 gen(178401);
    for (auto &r : queries) {
      F weight = Base(gen() % p);
      for (auto [j, a] : r)
        z[id.at(j)] = z[id.at(j)] + a * weight;
    }
    forward(z, rank);
    vector<int> used;
    // A delta row enters its own block already reduced by the prefix. For
    // provenance, undo those projections in a single weighted sweep per block.
    int end = rank;
    for (auto it = blocks.rbegin(); it != blocks.rend(); ++it) {
      int first = *it;
      vector<F> correction;
      if (first)
        correction.resize(first);
      for (int j = end - 1; j >= first; --j)
        if (z[j]) {
          int i = owner[j];
          used.push_back(i);
          F x = z[j] * scale[j];
          for (auto [k, a] : parents[i])
            z[k] = z[k] - x * a;
          if (first)
            for (auto [c, v] : equations[i]) {
              int k = id[c];
              if (k < first)
                correction[k] = correction[k] + x * v;
            }
        }
      if (first) {
        forward(correction, first);
        for (int j = 0; j < first; j++)
          z[j] = z[j] - correction[j];
      }
      end = first;
    }
    sort(used.begin(), used.end());
    return used;
  }

  // Build T on the pure lower equations before solving any coupled row.
  // Free lower columns are coordinates, including those not yet in a
  // lower equation. Their remaining relations stay in the coupled solve.
  void compress_sources(vector<Row> &queries,
                        const vector<LowerMap::Origin> &origins) {
    auto started = Clock::now();
    int top = inputs.front().l;
    System lower;
    lower.inputs = inputs;
    lower.prefer = prefer;
    vector<Row> mixed;
    vector<int> global;
    unordered_map<int, int> local_id;
    ostringstream signature;
    for (size_t entry = 0; entry < equations.size(); ++entry) {
      auto &r = equations[entry];
      if (any_of(r.begin(), r.end(),
                 [&](auto t) { return pool.graphs[t.first].l >= top; })) {
        mixed.push_back(move(r));
        continue;
      }
      if (cache_maps) {
        auto &[graph, local, slot] = origins.at(entry);
        signature << graph << ' ' << local << ' ' << slot << ' ';
      }
      for (auto &[j, v] : r) {
        auto [it, fresh] = local_id.try_emplace(j, int(global.size()));
        if (fresh) {
          global.push_back(j);
          lower.pool.graphs.push_back(pool.graphs[j]);
        }
        j = it->second;
      }
      sort(r.begin(), r.end());
      lower.equations.push_back(move(r));
    }
    equations = move(mixed);
    LowerMap m;
    vector<string> paths;
    string reused;
    if (cache_maps && !lower.equations.empty()) {
      signature << '|';
      for (auto &g : lower.pool.graphs)
        signature << g << ' ' << prefer.contains(g) << ' ';
      m.signature = signature.str();
      ifstream catalog("lower.paths");
      string path;
      while (getline(catalog, path)) {
        if (m.restore(path, true)) {
          reused = path;
          break;
        }
        paths.push_back(path);
      }
    }
    auto elimination = 0.0;
    if (reused.empty()) {
      auto start = Clock::now();
      lower.sparse();
      elimination = elapsed(start);
      m.rank = lower.rank;
      m.cached.resize(m.rank);
      m.rules.resize(m.rank);
      m.images.resize(m.rank);
      for (int j : lower.order)
        m.labels.push_back(lower.pool.graphs[j]);
      for (int i = 0; i < m.rank; ++i)
        for (auto [j, v] : lower.piv[i])
          if (j != i)
            m.rules[i].emplace_back(j, v);
      for (auto &path : paths) {
        if (m.hits == size_t(m.rank))
          break;
        m.restore(path, false);
      }
    } else {
      // Rebuild the permutation for this pool, then audit the cached
      // triangular basis against ALL freshly generated lower rows.
      if (m.labels.size() != global.size() ||
          size_t(m.rank) != lower.equations.size())
        throw runtime_error("inconsistent lower cache rank");
      lower.id.assign(global.size(), -1);
      lower.piv.resize(global.size());
      for (int i = 0; i < int(global.size()); ++i) {
        int j = local_id.at(pool.ids.at(m.labels[i]));
        if (lower.id[j] != -1)
          throw runtime_error("duplicate lower label");
        lower.id[j] = i;
        lower.order.push_back(j);
        if (i < m.rank) {
          lower.piv[i] = m.rules[i];
          lower.piv[i].emplace_back(i, F(1));
        }
      }
    }
    m.solve();
    if (!reused.empty())
      filesystem::copy_file(reused, "lower.cache");
    else if (cache_maps && m.rank && size_t(m.rank) == lower.equations.size())
      m.save("lower.cache");
    auto prepared = elapsed(started);
    tape.enabled = false;
    lower.audit(true);
    for (int i = 0; i < m.rank; ++i) {
      Row h;
      for (auto [k, w] : m.images[i])
        h.emplace_back(lower.order[k], w);
      if (lower.sample(h) != lower.values[lower.order[i]])
        throw runtime_error("lower map replay");
    }
    tape.enabled = true;
    auto verified = elapsed(started);
    set<int> used, retained;
    size_t before = 0, after = 0;
    auto apply = [&](Row &r) {
      Row h;
      bool changed = false;
      for (auto [j, v] : r) {
        if (pool.graphs[j].l >= top) {
          h.emplace_back(j, v);
          continue;
        }
        ++before;
        auto it = local_id.find(j);
        if (it == local_id.end() || lower.id[it->second] >= m.rank ||
            m.keep[lower.id[it->second]]) {
          h.emplace_back(j, v);
          continue;
        }
        int key = lower.id[it->second];
        ++m.uses;
        used.insert(key);
        changed = true;
        for (auto [c, w] : m.images[key])
          h.emplace_back(global[lower.order[c]], v * w);
      }
      if (changed) {
        clean(h);
        r.swap(h);
      }
      for (auto [j, v] : r)
        if (pool.graphs[j].l < top) {
          retained.insert(j);
          ++after;
        }
    };
    for (auto &r : equations)
      apply(r);
    for (auto &r : queries)
      apply(r);
    // A wide map stays as one common intermediate instead of
    // multiplying its terms by the number of appearances.
    for (int i = 0; i < m.rank; ++i)
      if (m.keep[i]) {
        Row r{{global[lower.order[i]], F(1)}};
        for (auto [k, w] : m.images[i])
          r.emplace_back(global[lower.order[k]], -w);
        clean(r);
        equations.push_back(move(r));
      }
    double total = elapsed(started);
    ofstream stats("lower.tsv");
    stats << "rows\tpivots\tcache_hits\tblock_hit\tmap_uses\tunique_maps_"
             "used\tretained_"
             "sources\tterms_in\tterms_out\telimination_seconds\tmap_"
             "seconds\tcheck_seconds\tapply_seconds\ttotal_seconds\n"
          << lower.equations.size() << '\t' << m.rank << '\t' << m.hits << '\t'
          << !reused.empty() << '\t' << m.uses << '\t' << used.size() << '\t'
          << retained.size() << '\t' << before << '\t' << after << '\t'
          << elimination << '\t' << prepared - elimination << '\t'
          << verified - prepared << '\t' << total - verified << '\t' << total
          << endl;
    if (!stats)
      throw runtime_error("lower statistics write");
    cerr << "lower maps " << m.rank << " hits " << m.hits << " uses " << m.uses
         << " terms " << before << " -> " << after << " seconds " << total
         << endl;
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
    vector<LowerMap::Origin> origins;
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
        if (cache_maps)
          origins.emplace_back(seed.top, seed.local, k - first);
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
    if (shared_sources)
      compress_sources(queries, origins);
    auto solving = Clock::now();
    sparse();
    export_factors(basis, queries, old);
    cerr << "coupled replay seconds " << elapsed(solving) << endl;
    tape.enabled = false;
  }

  // Keep a shared lower transfer L outside the top solve. Output
  // coordinates encode [B W; L 0]. The required connection and the
  // input probes are B + W L. Only use solved, purely lower leaves.
  // Residual mixed equations and all wide images stay in the elimination.
  void export_factors(const Set &basis, const vector<Row> &queries,
                      const vector<Row> &old) {
    map<Graph, int> col;
    for (auto g : basis)
      col[g] = col.size();
    int n = basis.size(), m = queries.size(), top = inputs.front().l;
    vector<int> deferred(order.size(), -1);
    vector<Row> images;
    if (factor_outputs && shared_sources) {
      for (int i = 0; i < rank; ++i) {
        auto &r = piv[i];
        if (pool.graphs[order[i]].l >= top || r.size() < 2 || r.size() > 9)
          continue;
        Row h;
        for (auto [k, v] : r)
          if (i != k) {
            const Graph &g = pool.graphs[order[k]];
            if (k < rank || g.l >= top || !col.contains(g)) {
              h.clear();
              break;
            }
            h.emplace_back(order[k], -v);
          }
        if (h.empty() || (h.size() == 1 && h[0].second.code <= 2))
          continue;
        deferred[i] = images.size();
        images.push_back(move(h));
      }
    }
    vector<Row> partial;
    vector<int> uses(images.size()), channel(images.size(), -1);
    for (const Row &query : queries) {
      partial.push_back(project(query, &deferred));
      for (auto [j, v] : partial.back()) {
        int z = deferred[id[j]];
        if (z >= 0)
          ++uses[z];
      }
    }
    vector<Tape::Key> outputs;
    ofstream sources("sources.txt");
    int active = 0;
    for (int i = 0; i < rank; ++i) {
      int z = deferred[i];
      if (z < 0 || uses[z] < 2)
        continue;
      sources << pool.graphs[order[i]] << "\n";
      channel[z] = active++;
      for (auto [j, w] : images[z])
        outputs.push_back({m + channel[z], col.at(pool.graphs[j]), w.code});
    }
    sources.close();
    if (!sources)
      throw runtime_error("write lower labels");
    for (int i = 0; i < m; ++i) {
      Row base, check;
      for (auto [j, v] : partial[i]) {
        int z = deferred[id[j]];
        if (z < 0)
          base.emplace_back(j, v);
        else if (channel[z] < 0) {
          for (auto [k, w] : images[z])
            base.emplace_back(k, v * w);
        } else {
          outputs.push_back({i, n + channel[z], v.code});
          tape.enabled = false;
          for (auto [k, w] : images[z])
            check.emplace_back(k, v * w);
          tape.enabled = true;
        }
      }
      clean(base);
      for (auto [j, v] : base)
        outputs.push_back({i, col.at(pool.graphs[j]), v.code});
      tape.enabled = false;
      check.insert(check.end(), base.begin(), base.end());
      clean(check);
      if (check != old[i])
        throw runtime_error("selected IBPs changed the full query");
      tape.enabled = true;
    }
    cerr << "deferred transfers " << active << " outputs " << outputs.size()
         << " nodes " << tape.nodes.size() << endl;
    tape.write(outputs);
  }

  // Sparse elimination with a degree bucket for each live column. Eliminate
  // higher loops first, then lower sectors, then the input labels.
  // The final stage can still remove a redundant preferred direction.
  void sparse() {
    const int n = pool.graphs.size();
    auto start_time = Clock::now();
    // Amortize the ordering on small extensions. A larger batch
    // reopens every pivot (including the protected columns).
    const bool reuse = incremental && !tape.enabled && processed && rank &&
                       processed <= equations.size() &&
                       (equations.size() - processed) * 8 <= processed;
    const size_t start = reuse ? processed : 0;
    int frozen = reuse ? rank : 0;
    prefix = start;
    kept = frozen;
    if (!reuse) {
      blocks.clear();
      parents.clear();
      owner.clear();
      scale.clear();
      order.clear();
      id.clear();
      piv.clear();
    }
    if (collect) {
      blocks.push_back(frozen);
      parents.resize(equations.size());
      owner.resize(n, -1);
      scale.resize(n);
    }
    vector<Row> a;
    a.reserve(equations.size() - start);
    if (reuse) {
      for (int i = id.size(); i < n; i++) {
        id.push_back(i);
        order.push_back(i);
      }
      piv.resize(n);
      for (size_t i = start; i < equations.size(); ++i) {
        auto h = project(equations[i]);
        sort(h.begin(), h.end());
        a.push_back(move(h));
      }
      // Only the old free tail needs new labels. Pivot positions never move.
      for (int i = 0; i < frozen; ++i)
        for (auto &[j, x] : piv[i])
          j = order[j];
      order.resize(frozen);
    } else
      a = equations;
    processed = equations.size();
    projection_seconds = reuse ? elapsed(start_time) : 0;
    cerr << "incremental prefix " << start << " rows " << a.size() << " frozen "
         << frozen << endl;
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
    id.assign(n, -1);
    for (int i = 0; i < frozen; i++)
      id[order[i]] = i;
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
          owner[t] = start + k;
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
            parents[start + i].emplace_back(t, x);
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
        if (work > 60000000000ULL)
          throw runtime_error("dense core");
      }
    }
    rank = order.size();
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
    elimination_seconds = elapsed(start_time);
  }
  vector<F> sum;
  vector<uint64_t> bits;
  Row project(Row r, const vector<int> *deferred = nullptr) {
    Row result;
    sum.resize(id.size());
    bits.resize((id.size() + 63) / 64);
    size_t first = bits.size(), last = 0;
    for (auto [j, v] : r) {
      int k = id.at(j);
      sum[k] = mod(sum[k] + v);
      bits[k / 64] |= uint64_t(1) << (k % 64);
      first = min(first, size_t(k / 64));
      last = max(last, size_t(k / 64 + 1));
    }
    for (size_t w = first; w < last; w++)
      while (bits[w]) {
        int j = int(64 * w + countr_zero(bits[w]));
        bits[w] &= bits[w] - 1;
        F v = sum[j];
        sum[j] = 0;
        if (!v)
          continue;
        if (piv[j].empty() ||
            (deferred && deferred->at(j) >= 0 && tape.inexpensive(v.code))) {
          result.emplace_back(order[j], v);
          continue;
        }
        for (auto [k, x] : piv[j])
          if (k != j) {
            sum[k] = mod(sum[k] - v * x);
            bits[k / 64] |= uint64_t(1) << (k % 64);
            last = max(last, size_t(k / 64 + 1));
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
  void audit(bool lower = false) {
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
    cerr << (lower ? "lower checked " : "checked ") << equations.size()
         << " equations on 2 assignments" << endl;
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
           "fe\tresidual_rank\tmax_cost\tproposed\taccepted\tseconds\tprefix_"
           "rows\tkept_pivots\tnew_pivots\tprojection_seconds\telimination_"
           "seconds\n";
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
          << '\t' << prefix << '\t' << kept << '\t' << (rank - kept) << '\t'
          << projection_seconds << '\t' << elimination_seconds << endl;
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
#ifndef DCI_ENGINE_LIBRARY
int main(int argc, char **argv) try {
  System s;
  for (int k = 5; k < argc; ++k) {
    string mode = argv[k];
    if (mode == "--whole-pool")
      s.incremental = false;
    else if (mode == "--inline-sources")
      s.factor_outputs = false;
    else if (mode == "--cache-maps")
      s.cache_maps = true;
    else if (mode == "--joint-sources")
      s.shared_sources = false;
    else
      throw runtime_error("unknown engine mode");
  }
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

#endif
