// Exact arithmetic and independent differential checks over Q(x,y), FLINT 3.
#include <bits/stdc++.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_q.h>
#include <flint/nmod.h>
using namespace std;
static fmpz_mpoly_ctx_t ctx;
static const char *names[] = {"x", "y"};
static void require(bool ok, string why) {
  if (!ok)
    throw runtime_error(why);
}
struct Q {
  fmpz_mpoly_q_t z;
  Q(long n = 0) {
    fmpz_mpoly_q_init(z, ctx);
    fmpz_mpoly_q_set_si(z, n, ctx);
  }
  Q(const Q &b) : Q() { fmpz_mpoly_q_set(z, b.z, ctx); }
  Q(Q &&b) noexcept : Q() { fmpz_mpoly_q_swap(z, b.z, ctx); }
  Q &operator=(Q b) {
    fmpz_mpoly_q_swap(z, b.z, ctx);
    return *this;
  }
  ~Q() { fmpz_mpoly_q_clear(z, ctx); }
  bool zero() const { return fmpz_mpoly_q_is_zero(z, ctx); }
  Q inverse() const {
    require(!zero(), "inverse of zero");
    Q r;
    fmpz_mpoly_q_inv(r.z, z, ctx);
    return r;
  }
  Q derivative(int axis) const {
    Q n, d, den;
    fmpz_mpoly_derivative(&n.z->num, &z->num, axis, ctx);
    fmpz_mpoly_derivative(&d.z->num, &z->den, axis, ctx);
    fmpz_mpoly_set(&den.z->num, &z->den, ctx);
    return (n - (*this) * d) * den.inverse();
  }
  friend Q operator+(const Q &a, const Q &b) {
    Q r;
    fmpz_mpoly_q_add(r.z, a.z, b.z, ctx);
    return r;
  }
  friend Q operator-(const Q &a, const Q &b) {
    Q r;
    fmpz_mpoly_q_sub(r.z, a.z, b.z, ctx);
    return r;
  }
  friend Q operator*(const Q &a, const Q &b) {
    Q r;
    fmpz_mpoly_q_mul(r.z, a.z, b.z, ctx);
    return r;
  }
  string str() const {
    auto show = [](auto p) {
      char *t = fmpz_mpoly_get_str_pretty(p, names, ctx);
      require(t, "FLINT conversion failed");
      string s = t;
      flint_free(t);
      s.erase(remove(s.begin(), s.end(), ' '), s.end());
      return s;
    };
    return show(&z->num) + "\t" + show(&z->den);
  }
  size_t length() const { return z->num.length + z->den.length; }
};
using Row = map<int, Q>;
using Matrix = vector<Row>;
void put(Row &r, int j, Q v) {
  if (v.zero())
    return;
  auto it = r.find(j);
  if (it == r.end())
    r.emplace(j, move(v));
  else {
    it->second = it->second + v;
    if (it->second.zero())
      r.erase(it);
  }
}
void add(Row &r, const Row &b, const Q &factor) {
  if (factor.zero())
    return;
  for (auto &[j, x] : b)
    put(r, j, x * factor);
}
void save(const string &path, const Matrix &A) {
  ofstream f(path);
  f << "row\tcolumn\tnumerator\tdenominator\n";
  for (size_t i = 0; i < A.size(); i++)
    for (auto &[j, x] : A[i])
      if (!x.zero())
        f << i << '\t' << j << '\t' << x.str() << '\n';
  f.close();
  require(bool(f), "matrix output failed");
}
struct Node {
  char op;
  int a, b;
};
Matrix direct(int rows, size_t limit, const string &file = "circuit.txt") {
  ifstream f(file);
  size_t n, m;
  require(bool(f >> n >> m), "missing circuit");
  vector<Node> nodes(n);
  vector<int> use(n);
  vector<Q> q(n);
  for (auto &[op, a, b] : nodes) {
    require(bool(f >> op >> a >> b), "missing instruction");
    if (op == 'c' || op == 'x' || op == 'y')
      continue;
    ++use.at(a);
    if (op != '/')
      ++use.at(b);
  }
  vector<array<int, 3>> results(m);
  for (auto &[r, c, i] : results) {
    require(bool(f >> r >> c >> i), "missing output");
    ++use.at(i);
  }
  size_t peak = 0;
  for (size_t k = 0; k < n; k++) {
    auto [op, a, b] = nodes[k];
    switch (op) {
    case 'x':
    case 'y':
      fmpz_mpoly_q_gen(q[k].z, op == 'y', ctx);
      continue;
    case 'c':
      q[k] = Q(a);
      continue;
    case '+':
      q[k] = q.at(a) + q.at(b);
      break;
    case '-':
      q[k] = q.at(a) - q.at(b);
      break;
    case '*':
      q[k] = q.at(a) * q.at(b);
      break;
    case '/':
      q[k] = q.at(a).inverse();
      break;
    default:
      throw runtime_error("unknown opcode");
    }
    if (!--use[a])
      q[a] = Q();
    if (op != '/' && !--use[b])
      q[b] = Q();
    peak = max(peak, q[k].length());
    if (limit && peak > limit)
      throw runtime_error("intermediate polynomial limit");
  }
  Matrix out(rows);
  for (auto [r, c, i] : results)
    require(out.at(r).emplace(c, q.at(i)).second,
            "duplicate direct coefficient");
  cerr << "direct nodes " << n << " peak terms " << peak << endl;
  return out;
}
Matrix firefly(int rows, int expected) {
  ifstream f("firefly.txt");
  require(bool(f), "missing FireFly output");
  string record;
  Matrix out(rows);
  int i, j, n = 0;
  while (getline(f, record, ';')) {
    if (record.find_first_not_of(" \r\n\t") == string::npos)
      continue;
    record.erase(remove_if(record.begin(), record.end(),
                           [](char c) { return isspace(c); }),
                 record.end());
    size_t k = record.find('=');
    require(k != string::npos &&
                sscanf(record.c_str(), " A_%d_%d", &i, &j) == 2,
            "bad FireFly name");
    Q q;
    require(fmpz_mpoly_q_set_str_pretty(q.z, record.c_str() + k + 1, names,
                                        ctx) == 0,
            "bad FireFly fraction at " + to_string(i) + "," + to_string(j));
    require(out.at(i).emplace(j, move(q)).second, "duplicate output");
    n++;
  }
  require(expected == n, "incomplete FireFly output");
  return out;
}
int countlines(const string &name) {
  ifstream h(name);
  string s;
  int n = 0;
  while (getline(h, s))
    if (!s.empty())
      ++n;
  require(n > 0, "empty " + name);
  return n;
}
static constexpr long prime = 2147483647;
void anchor(const Matrix &A, const string &path, long x, long y) {
  nmod_t mod;
  nmod_init(&mod, prime);
  mp_limb_t pt[2] = {(mp_limb_t)x, (mp_limb_t)y};
  // Evaluate numerator and denominator jets, avoiding polynomial GCDs
  // on rational derivatives that are needed only at the control point.
  auto eval = [&](const Q &v) {
    auto at = [&](const auto *poly) {
      return fmpz_mpoly_evaluate_all_nmod(poly, pt, ctx, mod);
    };
    auto den = at(&v.z->den);
    require(den != 0, "pole at validation point");
    auto value = nmod_div(at(&v.z->num), den, mod);
    array<long, 3> result{long(value), 0, 0};
    Q scratch;
    for (int axis = 0; axis < 2; ++axis) {
      fmpz_mpoly_derivative(&scratch.z->num, &v.z->num, axis, ctx);
      auto num = at(&scratch.z->num);
      fmpz_mpoly_derivative(&scratch.z->num, &v.z->den, axis, ctx);
      auto sub = nmod_mul(value, at(&scratch.z->num), mod);
      result[axis + 1] = nmod_div(nmod_sub(num, sub, mod), den, mod);
    }
    return result;
  };
  map<pair<int, int>, array<long, 3>> reference;
  ifstream f(path);
  int i, j;
  long v, u, w;
  while (f >> i >> j >> v >> u >> w)
    reference[{i, j}] = {v, u, w};
  require(f.eof() && !reference.empty(), "missing modular control");
  for (int k = 0; k < int(A.size()); k++)
    for (const auto &[l, b] : A[k]) {
      auto key = make_pair(k, l);
      auto z = eval(b);
      require(reference.count(key) && reference.at(key) == z,
              "jet mismatch at " + to_string(k) + "," + to_string(l));
      reference.erase(key);
    }
  require(reference.empty(), "missing nonzero coefficients");
  cerr << "checked numerical values and first derivatives " << x << " " << y
       << endl;
}
Row derivative(const Row &r, int d) {
  Row u;
  for (const auto &[j, v] : r)
    put(u, j, v.derivative(d));
  return u;
}
Row covariant(const Row &r, const Matrix &A, int n, int d) {
  Row u = derivative(r, d);
  for (const auto &[j, v] : r)
    add(u, A.at(j + d * n), v);
  return u;
}
void probes(const Matrix &A, int n, int m) {
  map<int, Row> independent;
  for (int t = 0; t < m; t++) {
    int i = 2 * n + 3 * t;
    require(!A.at(i).empty(), "zero input");
    Row image = A.at(i);
    while (!image.empty()) {
      auto [j, v] = *image.begin();
      auto found = independent.find(j);
      if (found == independent.end()) {
        Q f = v.inverse();
        for (auto &[k, c] : image)
          c = c * f;
        independent.emplace(j, move(image));
        break;
      }
      add(image, found->second, Q() - v);
    }
    require(int(independent.size()) == t + 1, "dependent input images");
    for (int d = 0; d < 2; d++) {
      Row r = covariant(A.at(i), A, n, d);
      add(r, A.at(i + 1 + d), -1);
      require(r.empty(), "probe derivative mismatch");
    }
  }
}
// A worker owns its row. Keep the order of exact relation discovery
// deterministic by feeding completed rows to the serial eliminator in order.
int workers = 1;
template <class Task> void each_row(int n, Task task) {
  if (workers == 1) {
    for (int i = 0; i < n; ++i)
      task(i);
    return;
  }
  atomic<int> next = 0;
  vector<exception_ptr> errors(n);
  auto consume = [&] {
    for (int i = next++; i < n; i = next++) {
      try {
        task(i);
      } catch (...) {
        errors[i] = current_exception();
      }
    }
  };
  vector<jthread> threads;
  for (int t = 1; t < min(workers, n); t++)
    threads.emplace_back(consume);
  consume();
  threads.clear();
  for (auto &e : errors)
    if (e)
      rethrow_exception(e);
}
template <class Accept> void curvature(const Matrix &A, int n, Accept accept) {
  Matrix rows(n);
  each_row(n, [&](int i) {
    Row r = covariant(A.at(i + n), A, n, 0);
    Row q = covariant(A.at(i), A, n, 1);
    add(r, q, -1);
    rows[i] = move(r);
  });
  for (int i = 0; i < n; i++)
    if (!rows[i].empty())
      accept(i, move(rows[i]));
}
struct Relations {
  // Rows are consequences of mixed-partial commutation. Keep exact
  // coefficients and close their span under BOTH covariant derivatives.
  vector<int> piv, penalty;
  vector<Row> eq;
  ofstream proof{"constraints.tsv"};
  int n;
  Relations(const Matrix &A, int count, int m) : penalty(count), n(count) {
    ifstream g("basis.txt");
    for (int k = 0; k < n; k++) {
      int l;
      g >> l;
      penalty[k] = l * 10000;
      for (int h = 0; h < 4 * l + l * (l - 1) / 2; h++) {
        int a;
        g >> a;
        penalty[k] += a * a;
      }
    }
    for (int i = 0; i < m; i++)
      for (auto &[j, c] : A.at(2 * n + 3 * i))
        penalty.at(j) -= 100000;
  }
  void reduce(Row &r) const {
    for (size_t t = 0; t < eq.size() && !r.empty(); t++) {
      auto it = r.find(piv[t]);
      if (it == r.end())
        continue;
      Q f = Q() - it->second;
      add(r, eq[t], f);
    }
  }
  void insert(Row r, int origin, int axis) {
    reduce(r);
    if (r.empty())
      return;
    int j = r.begin()->first;
    for (auto &[k, c] : r)
      if (penalty[k] > penalty[j])
        j = k;
    Q a = r.at(j).inverse();
    for (auto &[k, c] : r)
      c = c * a;
    require(int(piv.size()) < n - 1, "empty quotient");
    for (auto &[k, c] : r)
      proof << piv.size() << "\t" << origin << "\t" << axis << "\t" << j << "\t"
            << k << "\t" << c.str() << "\n";
    piv.push_back(j);
    eq.push_back(move(r));
    cerr << "exact constraint " << piv.size() << " pivot " << j << endl;
  }
};
void certify(const Matrix &raw, int n, int m) {
  Relations r(raw, n, m);
  // Short consequences often eliminate local product identities first.
  vector<pair<int, Row>> defects;
  curvature(raw, n, [&](int i, Row q) { defects.emplace_back(i, move(q)); });
  stable_sort(defects.begin(), defects.end(), [](auto &a, auto &b) {
    return a.second.size() < b.second.size();
  });
  for (auto &[i, q] : defects)
    r.insert(move(q), i, -1);
  for (size_t i = 0; i < r.eq.size(); i++)
    for (int d = 0; d < 2; d++)
      r.insert(covariant(r.eq[i], raw, n, d), int(i), d);
  r.proof.close();
  require(bool(r.proof), "constraint write");
  vector<int> cols(n, -1), keep;
  ifstream b("basis.txt");
  ofstream h("analytic-basis.txt");
  for (int i = 0; i < n; i++) {
    string line;
    getline(b, line);
    if (find(r.piv.begin(), r.piv.end(), i) != r.piv.end())
      continue;
    cols[i] = keep.size();
    keep.push_back(i);
    h << line << "\n";
  }
  h.close();
  require(bool(h), "basis write");
  int k = keep.size();
  auto project = [&](Row row) {
    r.reduce(row);
    Row out;
    for (auto &[j, x] : row) {
      require(cols.at(j) >= 0, "unreduced pivot");
      out.emplace(cols[j], move(x));
    }
    return out;
  };
  Matrix change(n), A;
  for (int j = 0; j < n; j++)
    change[j] = project({{j, Q(1)}});
  // The retained rows form an identity minor of T. Every raw
  // curvature row was either reduced to zero or inserted into r.eq.
  // Check the entire generating set annihilates T over Q(x,y).
  for (int i = 0; i < k; ++i) {
    auto &row = change.at(keep[i]);
    require(row.size() == 1 && (row.at(i) - Q(1)).zero(),
            "rank deficient change");
  }
  for (const auto &relation : r.eq) {
    Row residual;
    for (auto &[j, c] : relation)
      add(residual, change.at(j), c);
    require(residual.empty(), "relation did not descend");
  }
  A.resize(2 * k);
  each_row(2 * k,
           [&](int i) { A[i] = project(raw.at(keep[i % k] + (i / k) * n)); });
  for (int j = 0; j < m * 3; j++)
    A.push_back(project(raw.at(2 * n + j)));
  // All old differential equations must be identities in the new coordinates.
  each_row(n, [&](int j) {
    for (int d = 0; d < 2; d++) {
      Row z = covariant(change[j], A, k, d);
      // Multiply the original row by T independently. Do not reuse
      // project() or the already assembled right-hand side here.
      for (const auto &[source, c] : raw.at(j + d * n)) {
        if (cols.at(source) >= 0)
          put(z, cols[source], Q() - c);
        else
          add(z, change.at(source), Q() - c);
      }
      require(z.empty(), "original system does not descend");
    }
  });
  probes(A, k, m);
  // The descent identities imply F_raw T = T F_new. All generators
  // annihilate T and T has an identity minor, so F_new vanishes exactly.
  // An optional second expansion independently tests the same identity.
  bool expand = getenv("DCI_EXPAND_CURVATURE") != nullptr;
  if (!r.piv.empty() && expand)
    curvature(A, k, [](int, Row) { throw runtime_error("nonflat quotient"); });
  cerr << "curvature proof "
       << (r.piv.empty() || expand ? "expanded" : "descent") << " raw defects "
       << defects.size() << " constraints " << r.eq.size() << endl;
  require(k <= 600, "finite cover exceeds 600");
  save("basis-map.tsv", change);
  save("connection.tsv", A);
  cerr << "exact curvature " << k * k << " zeros, dimension " << k
       << ", removed " << r.piv.size() << endl;
}
// The trace describes a rectangular block matrix [ B W ; L 0 ].
// Require a one-to-one assignment of every output to a backend before
// performing any products. This catches omissions even for cancelling terms.
Matrix evaluate(const string &mode, int rows, int n, size_t limit) {
  ifstream source("sources.txt");
  require(bool(source), "missing transfer labels");
  string line;
  int count = 0;
  while (getline(source, line))
    if (!line.empty())
      ++count;
  int total = rows + count;
  ifstream trace("circuit.txt");
  int ops, expected;
  require(bool(trace >> ops >> expected) && expected > 0, "missing readouts");
  bool split = mode == "blocks" || mode == "spill";
  Matrix small(total), large(total);
  map<pair<int, int>, string> plan;
  int nf = mode == "firefly" ? expected : 0;
  if (split) {
    ifstream block("blocks.tsv");
    require(bool(getline(block, line)), "missing block manifest");
    int r, c, tile, loops, work, degree, native;
    string kind, route;
    while (block >> r >> c >> tile >> kind >> loops >> work >> degree >>
           native >> route) {
      require(route == "direct" || route == "firefly", "invalid backend");
      if (mode == "spill")
        route = "firefly";
      require(plan.emplace(make_pair(r, c), route).second,
              "duplicate planned output");
      nf += route == "firefly";
    }
    require(block.eof() && int(plan.size()) == expected, "incomplete plan");
  }
  if (nf < expected)
    small = direct(total, limit, split ? "direct.txt" : "circuit.txt");
  if (nf)
    large = firefly(total, nf);
  int received = 0;
  for (int r = 0; r < total; ++r) {
    for (const auto *part : {&small, &large})
      for (auto &[c, q] : (*part)[r]) {
        require(c >= 0 && c < (r < rows ? n + count : n),
                "invalid coefficient column");
        if (split)
          require(plan.at({r, c}) == (part == &small ? "direct" : "firefly"),
                  "misrouted output");
        ++received;
      }
    small[r].merge(large[r]);
    require(large[r].empty(), "duplicate backend output");
  }
  require(received == expected, "coefficient count");
  auto start = chrono::steady_clock::now();
  Matrix result(rows);
  // Store only W and L, without duplicating the large B matrix.
  Matrix weights(rows), transfer(count);
  for (int i = 0; i < count; ++i)
    transfer[i] = move(small[rows + i]);
  vector<int> consumers(count);
  for (int r = 0; r < rows; ++r)
    for (auto it = small[r].lower_bound(n); it != small[r].end(); ++it)
      ++consumers.at(it->first - n);
  for (int i = 0; i < count; i++)
    require(consumers[i] >= 2 && !transfer[i].empty(),
            "unused or empty transfer");
  each_row(rows, [&](int r) {
    Row out;
    for (auto &[c, q] : small[r]) {
      if (c < n)
        put(out, c, move(q));
      else {
        add(out, transfer.at(c - n), q);
        weights[r].emplace(c - n, move(q));
      }
    }
    result[r] = move(out);
  });
  cerr << "maps " << count << " uses "
       << accumulate(consumers.begin(), consumers.end(), 0)
       << " composition seconds "
       << chrono::duration<double>(chrono::steady_clock::now() - start).count()
       << endl;
  save("transfer-map.tsv", transfer);
  save("weights.tsv", weights);
  return result;
}
void solve(string mode, size_t bound, int argc, char **argv) {
  int n = countlines("basis.txt"), m = countlines("probes.txt"),
      rows = 2 * n + 3 * m;
  auto start = chrono::steady_clock::now();
  auto stage = [&](const char *name) {
    auto now = chrono::steady_clock::now();
    cerr << name << " seconds " << chrono::duration<double>(now - start).count()
         << endl;
    start = now;
  };
  Matrix A = evaluate(mode, rows, n, bound);
  stage("evaluation");
  save("unreduced.tsv", A);
  for (int i = 3; i < argc; i += 3) {
    require(i + 2 < argc, "incomplete control");
    anchor(A, argv[i], stol(argv[i + 1]), stol(argv[i + 2]));
  }
  stage("controls");
  certify(A, n, m);
  stage("certification");
}
int main(int argc, char **argv) try {
  if (argc < 6)
    return 2;
  if (const char *count = getenv("DCI_EXACT_WORKERS"))
    workers = stoi(count);
  require(workers >= 1 && workers <= 24, "invalid worker count");
  fmpz_mpoly_ctx_init(ctx, 2, ORD_LEX);
  solve(argv[1], argc > 2 ? stoull(argv[2]) : 0, argc, argv);
  fmpz_mpoly_ctx_clear(ctx);
  flint_cleanup();
  return 0;
} catch (exception &e) {
  cerr << e.what() << endl;
  return 1;
}
