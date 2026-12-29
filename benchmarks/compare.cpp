// Cross-check two already solved systems. Input to neither solver comes
// from this program. Only the selected native rows are generated again.
#include <gmp.h>
#define DCI_ENGINE_LIBRARY
#include "../src/search.cpp"
#include <flint/fmpz_mpoly.h>
#include <flint/nmod.h>

static fmpz_mpoly_ctx_t ctx;
static const char *names[] = {"x", "y"};
static nmod_t field;
static mp_limb_t pt[2];
F polynomial(const string &s) {
  fmpz_mpoly_t a, b;
  fmpz_mpoly_init(a, ctx);
  fmpz_mpoly_init(b, ctx);
  if (fmpz_mpoly_set_str_pretty(a, s.c_str(), names, ctx))
    throw runtime_error("cannot parse polynomial");
  F v = fmpz_mpoly_evaluate_all_nmod(a, pt, ctx, field);
  fmpz_mpoly_derivative(b, a, 0, ctx);
  v.u = fmpz_mpoly_evaluate_all_nmod(b, pt, ctx, field);
  fmpz_mpoly_derivative(b, a, 1, ctx);
  v.w = fmpz_mpoly_evaluate_all_nmod(b, pt, ctx, field);
  fmpz_mpoly_clear(a, ctx);
  fmpz_mpoly_clear(b, ctx);
  return v;
}
vector<Graph> labels(string path) {
  ifstream src(path);
  vector<Graph> out;
  Graph g;
  while (src >> g)
    out.push_back(g);
  if (out.empty() || !src.eof())
    throw runtime_error(path);
  return out;
}

int main(int argc, char **argv) try {
  if (argc != 8)
    throw runtime_error(
        "expected x y target_count numeric1 analytic1 numeric2 analytic2");
  System s;
  int x = stoi(argv[1]), y = stoi(argv[2]), count = stoi(argv[3]);
  pt[0] = x;
  pt[1] = y;
  fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
  nmod_init(&field, dci::p);
  coord[0] = variable(x, 0);
  coord[1] = variable(y, 1);
  map<pair<bool, Graph>, set<int>> wanted;
  Set target;
  vector<pair<Graph, array<Row, 2>>> tests;
  vector<Row> probes;
  for (int k = 4; k < argc; k += 2) {
    string query = argv[k], result = argv[k + 1];
    auto basis = labels(result + "/analytic-basis.txt"),
         raw = labels(result + "/basis.txt");
    auto inputs = labels(result + "/probes.txt");
    if (count <= 0 || count > int(inputs.size()))
      throw runtime_error("missing target");
    vector<Graph> initial(inputs.begin(), inputs.begin() + count);
    if (!s.inputs.empty() && s.inputs != initial)
      throw runtime_error("target mismatch");
    s.inputs = initial;
    target.insert(basis.begin(), basis.end());
    for (auto g : basis)
      s.pool.reduce(g);
    ifstream rows(query + "/selection.txt");
    int ordinal, local, slot;
    Graph a;
    while (rows >> ordinal >> local >> slot >> a)
      wanted[{local, a}].insert(slot);
    if (!rows.eof() || wanted.empty())
      throw runtime_error("bad selection");
    auto read = [&](string file, int n) {
      ifstream f(result + "/" + file);
      string line, c, d;
      int i, j;
      if (!getline(f, line))
        throw runtime_error("missing " + file);
      vector<Row> r(n);
      while (f >> i >> j >> c >> d) {
        auto [m, v] = s.pool.reduce(basis.at(j));
        r.at(i).emplace_back(m, v * polynomial(c) * inv(polynomial(d)));
      }
      if (!f.eof())
        throw runtime_error("incomplete matrix");
      return r;
    };
    auto change = read("basis-map.tsv", raw.size());
    for (int i = 0; i < int(raw.size()); i++) {
      auto [j, f] = s.pool.reduce(raw[i]);
      change[i].emplace_back(j, -f);
      clean(change[i]);
      if (!change[i].empty())
        s.equations.push_back(move(change[i]));
    }
    int n = basis.size();
    auto conn = read("connection.tsv", 2 * n + 3 * inputs.size());
    for (int i = 0; i < n; i++)
      tests.push_back({basis[i], {move(conn[i]), move(conn[i + n])}});
    for (int i = 0; i < count; ++i) {
      for (int d = -1; d < 2; d++) {
        Row r = move(conn[2 * n + 3 * i + 1 + d]);
        Row native = d < 0 ? Row{s.pool.reduce(inputs[i])}
                           : derivative(s.pool, inputs[i], d);
        for (auto [j, v] : native)
          r.emplace_back(j, -v);
        clean(r);
        probes.push_back(move(r));
      }
    }
  }
  for (auto &[key, slots] : wanted) {
    vector<Row> rows;
    Emitter e{s.pool, rows};
    if (key.first)
      e.local(key.second);
    else
      e.topology(key.second);
    for (int v : slots)
      s.equations.push_back(move(rows.at(v)));
  }
  for (auto g : target)
    for (int d : {0, 1})
      derivative(s.pool, g, d);
  s.prefer = target;
  s.sparse();
  s.audit();
  for (auto &r : probes)
    if (!s.project(r).empty())
      throw runtime_error("input or derivative mismatch");
  Residual independent;
  for (auto g : s.inputs)
    independent.include(s.project({s.pool.reduce(g)}));
  if (int(independent.pivots.size()) != count)
    throw runtime_error("dependent targets in union");
  int compared = 0;
  for (auto &[g, A] : tests) {
    auto t = s.project({s.pool.reduce(g)});
    for (int d : {0, 1}) {
      Row r = A[d];
      clean(r);
      // The change of representatives depends on x and y. Include its
      // derivative when comparing the two projected connections.
      for (auto [j, f] : t) {
        add(r, derivative(s.pool, s.pool.graphs[j], d), -f);
        add(r, Row{{j, 1}}, -F(d ? f.w : f.u));
      }
      for (auto [j, f] : s.project(r))
        if (f.v)
          throw runtime_error("differential mismatch");
      ++compared;
    }
  }
  fmpz_mpoly_ctx_clear(ctx);
  cout << "PASS " << compared << " differential rows and " << probes.size()
       << " target rows at " << x << "," << y << endl;
} catch (const exception &e) {
  cerr << e.what() << endl;
  return 1;
}
