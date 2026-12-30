// Reproduce an ordered cycle partition on a labelled four-regular graph.
// Target genice-core 1.6.1, CPython 3.12 and NetworkX 3.7.
// See NOTICE.md for provenance and replay limits.
#include "randomstate.hpp"
#include "refine.hpp"
#include <algorithm>
#include <array>
#include <pybind11/numpy.h>
#include <vector>

namespace py = pybind11;
namespace {
using ice::python::Draw;
using Array = py::array_t<int, py::array::c_style>;
using Row = std::array<int, 4>;
using Table = std::vector<Row>;

void require(bool ok, const char* message) {
    if (!ok) {
        throw std::invalid_argument(message);
    }
}

// Use the interpreter for both iteration-order decisions. The order
// cannot in general be reproduced by sorting an unordered pair or cycle.
int pick(const py::set& x) {
    auto iter = x.begin();
    if (iter == x.end()) {
        throw std::logic_error("missing component");
    }
    return py::cast<int>(*iter);
}
struct Paths {
    int n;
    Table neigh, slots;
    std::vector<int> scan;
    std::vector<py::object> keys;

    Paths(const Array& adj, const Array& ord) {
        require(adj.ndim() == 2 && adj.shape(1) == 4 && adj.shape(0) >= 5 &&
                    adj.shape(0) <= 2000000,
                "expected an n by four adjacency");
        n = static_cast<int>(adj.shape(0));
        require(ord.ndim() == 1 && ord.shape(0) == n, "expected node order");
        when.resize(n);
        scan.resize(2 * n);
        neigh.resize(n);
        slots.resize(n);
        keys.reserve(2 * n);
        std::vector<bool> used(n);
        for (int i = 0; i < n; i++) {
            int u = ord.data()[i];
            require(u >= 0 && u < n && !used[u], "invalid permutation");
            used[u] = true;
            when[u] = i;
            scan[i] = u;
            scan[n + i] = n + u;
            std::copy_n(adj.data() + 4 * i, 4, neigh[i].begin());
            for (int v : neigh[i]) {
                require(v >= 0 && v < n && v != i &&
                            std::count(neigh[i].begin(), neigh[i].end(), v) == 1,
                        "invalid endpoint");
            }
        }
        int label = 0;
        for (int i = 0; i < n; i++) {
            Row row = neigh[i];
            std::sort(row.begin(), row.end());
            for (int u : row) {
                auto a = std::find(neigh[u].begin(), neigh[u].end(), i);
                require(a != neigh[u].end(), "asymmetric adjacency");
                if (u < i) {
                    continue;
                }
                slots[u][a - neigh[u].begin()] = -(++label);
                auto b = std::find(neigh[i].begin(), neigh[i].end(), u);
                slots[i][b - neigh[i].begin()] = label;
            }
        }
        require(label == 2 * n, "missing edges");
        for (int i = 0; i < 2 * n; i++) {
            keys.emplace_back(py::int_(i));
        }
    }

    int slot(int u, int v) const {
        auto it = std::find(neigh[u].begin(), neigh[u].end(), v);
        if (it == neigh[u].end()) {
            throw std::logic_error("path outside the input");
        }
        return slots[u][it - neigh[u].begin()];
    }

    Table split(Draw rng) const {
        Table a = neigh;
        a.resize(2 * n);
        for (int k = 0; k < n; k++) {
            int u = scan[k];
            Row r = a[u];
            // Legacy choice without replacement on four distinct neighbors.
            for (unsigned j = 4; j > 1; --j) {
                std::swap(r[j - 1], r[rng(j)]);
            }
            a[n + u] = {r[0], r[1], 1, 0};
            int kept = 0;
            for (int v : a[u]) {
                if (v != r[0] && v != r[1]) {
                    a[u][kept++] = v;
                }
            }
            for (int v : {r[0], r[1]}) {
                int d = v >= n || used_before(v, k) ? 2 : 4;
                auto last = a[v].begin() + d;
                auto pos = std::find(a[v].begin(), last, u);
                if (pos == last) {
                    throw std::logic_error("broken incidence");
                }
                std::move(pos + 1, last, pos);
                a[v][d - 1] = u + n;
                if (v >= n) {
                    a[v][2] = 0;
                }
            }
        }
        return a;
    }
    // A split vertex starts with two neighbors in Python set order.
    // Once either is replaced the replacement is last, irrespective
    // of that order. A two-regular component can branch only at its
    // BFS root and at the first step of its cyclic traversal. Defer
    // both order decisions to these two points.
    void orient(Table& a, int u) const {
        if (u < n || !a[u][2]) {
            return;
        }
        auto& row = a[u];
        py::set pair, dummy;
        pair.add(keys[row[0]]);
        pair.add(keys[row[1]]);
        dummy.add(py::none());
        py::set part = py::reinterpret_steal<py::set>(PyNumber_Subtract(pair.ptr(), dummy.ptr()));
        if (!part) {
            throw py::error_already_set();
        }
        if (pick(part) != row[0]) {
            std::swap(row[0], row[1]);
        }
        row[2] = 0;
    }

    // Assign a 4*i+j donor code to each site in a single pass. Each
    // vertex of a simple cycle donates once. Cycle order determines
    // which donor appears first.
    py::array_t<unsigned char>
    ports(const Array& vertices, const Array& offsets,
          const py::array_t<unsigned char, py::array::c_style>& signs) const {
        require(vertices.ndim() == 1 && vertices.size() == 2 * n && offsets.ndim() == 1 &&
                    signs.ndim() == 1 && offsets.size() == signs.size() + 1 && signs.size() > 0 &&
                    signs.size() <= 2 * n,
                "invalid cycle arrays");
        const int* v = vertices.data();
        const int* z = offsets.data();
        require(z[0] == 0 && z[signs.size()] == 2 * n, "invalid boundaries");
        py::array_t<unsigned char> out(n);
        auto* codes = out.mutable_data();
        std::fill_n(codes, n, 255);
        for (py::ssize_t i = 0; i < signs.size(); ++i) {
            int lo = z[i], hi = z[i + 1];
            require(lo >= 0 && hi <= 2 * n && hi > lo, "invalid interval");
            bool plus = signs.data()[i] != 0;
            for (int k = lo; k < hi; ++k) {
                int a = v[k], b = v[k + 1 == hi ? lo : k + 1];
                if (!plus) {
                    std::swap(a, b);
                }
                require(a >= 0 && a < n && b >= 0 && b < n, "bad endpoint");
                const auto& r = neigh[a];
                int t = (b > r[0]) + (b > r[1]) + (b > r[2]) + (b > r[3]);
                require(r[0] == b || r[1] == b || r[2] == b || r[3] == b, "non-neighbor");
                auto& code = codes[a];
                if (code == 255) {
                    code = static_cast<unsigned char>(16 + t);
                } else {
                    require(code >= 16 && code - 16 != t, "invalid donor path");
                    code = static_cast<unsigned char>(4 * (code - 16) + t);
                }
            }
        }
        return out;
    }
    std::vector<int> when;
    bool used_before(int v, int k) const { return when[v] < k; }

    // Project a degree-two cycle back onto the n-site cell. A repeated
    // vertex closes the current stack suffix. Output each slot exactly once.
    py::tuple cycles(const py::capsule& rng) const {
        auto a = split(Draw(rng));
        Array visited(2 * n), labels(2 * n);
        auto nodes = visited.mutable_data(), ids = labels.mutable_data();
        std::vector<int> pos(n, -1), stack, component, offsets{0};
        std::vector<unsigned char> seen(2 * n);
        int total = 0;
        for (int root : scan) {
            if (seen[root]) {
                continue;
            }
            orient(a, root);
            component.clear();
            component.push_back(root);
            seen[root] = 1;
            for (std::size_t j = 0; j < component.size(); ++j) {
                int u = component[j];
                for (int k : {0, 1}) {
                    int v = a[u][k];
                    if (!seen[v]) {
                        seen[v] = 1;
                        component.push_back(v);
                    }
                }
            }
            int start = root;
            if (int(component.size()) < n) {
                py::set members, view;
                for (int v : component) {
                    members.add(keys[v]);
                }
                for (auto key : members) {
                    view.add(key);
                }
                start = pick(view);
            }
            orient(a, start);
            int last = -1, cur = start;
            stack.clear();
            for (std::size_t j = 0; j <= component.size(); j++) {
                int v = cur % n;
                if (pos[v] != -1) {
                    int cut = pos[v];
                    int l = static_cast<int>(stack.size());
                    for (int i = cut; i < l; i++) {
                        if (total >= 2 * n) {
                            throw std::logic_error("duplicate step");
                        }
                        nodes[total] = stack[i];
                        ids[total] = slot(stack[i], i + 1 == l ? v : stack[i + 1]);
                        ++total;
                        pos[stack[i]] = -1;
                    }
                    stack.resize(cut);
                    offsets.push_back(total);
                }
                pos[v] = static_cast<int>(stack.size());
                stack.push_back(v);
                int next = a[cur][a[cur][0] == last ? 1 : 0];
                last = cur;
                cur = next;
            }
            if (stack.size() != 1 || last != start) {
                throw std::logic_error("open circuit");
            }
            pos[start % n] = -1;
        }
        if (total != 2 * n) {
            throw std::logic_error("incomplete cycle decomposition");
        }
        Array bounds(offsets.size());
        std::copy(offsets.begin(), offsets.end(), bounds.mutable_data());
        return py::make_tuple(visited, labels, bounds);
    }
};
} // namespace
namespace {
using Geom = ice::repair::Geometry;
using Vec = ice::repair::Vec;
using Real = py::array_t<double, py::array::c_style>;
using Bytes = py::array_t<unsigned char, py::array::c_style>;

Geom geometry(const Real& points, int side, const Array& zones, const Array& residents,
              const Array& offsets) {
    require(points.ndim() == 2 && points.shape(1) == 3 && points.shape(0) >= 5 &&
                points.shape(0) <= 2000000 && side > 0 && side <= 128,
            "invalid spatial grid");
    auto n = points.shape(0);
    require(zones.ndim() == 1 && zones.size() == n && residents.ndim() == 1 &&
                residents.size() == n && offsets.ndim() == 1 &&
                offsets.size() == side * side * side + 1,
            "invalid spatial index");
    return Geom(static_cast<int>(n), side, points.data(), zones.data(), residents.data(),
                offsets.data());
}

double norm_sq(const Vec& v) {
    return v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
}
// Equal integer norms can differ by a last bit in the reference.
// Ask NumPy to resolve near ties with its own length-three dot.
double numpy_squared(const Vec& v) {
    Real a(3);
    std::copy_n(v.begin(), 3, a.mutable_data());
    auto q = py::reinterpret_steal<py::object>(PyNumber_MatrixMultiply(a.ptr(), a.ptr()));
    if (!q) {
        throw py::error_already_set();
    }
    return py::cast<double>(q);
}
bool accept(const Vec& a, const Vec& b) {
    double u = norm_sq(a), v = norm_sq(b);
    if (std::abs(u - v) <= 1e-12 * (1 + u + v)) {
        return numpy_squared(a) <= numpy_squared(b);
    }
    return u < v;
}
py::tuple refine(const Geom& g, const Paths& p, const Array& vertices, const Array& offsets,
                 const Bytes& signs, int limit, const py::capsule& cap) {
    require(p.n == g.n && vertices.ndim() == 1 && vertices.size() == 2 * g.n &&
                offsets.ndim() == 1 && signs.ndim() == 1 && signs.size() > 0 &&
                signs.size() <= 2 * g.n && offsets.size() == signs.size() + 1 && limit > 0 &&
                limit <= 1000000,
            "invalid refinement dimensions");
    Draw rng(cap);
    ice::repair::Directed current(g, vertices.data(), offsets.data(), signs.data(),
                                  static_cast<int>(signs.size()));
    int tries = current.improve(limit, rng, accept);
    Bytes bits(2 * g.n);
    Array arcs({2 * g.n, 2});
    auto data = bits.mutable_data();
    std::fill_n(data, 2 * g.n, 2);
    auto edges = arcs.mutable_data();
    current.output([&](int u, int v) {
        int e = p.slot(u, v);
        require(data[std::abs(e) - 1] == 2, "repeated bond");
        data[std::abs(e) - 1] = e > 0;
        *edges++ = u;
        *edges++ = v;
    });
    return py::make_tuple(bits, arcs, tries);
}
} // namespace
namespace {
py::tuple moments(const Real& positions, const Array& vertices, const Array& offsets) {
    require(positions.ndim() == 2 && positions.shape(0) >= 5 && positions.shape(0) <= 2000000 &&
                positions.shape(1) == 3 && vertices.ndim() == 1 &&
                vertices.size() == 2 * positions.shape(0) && offsets.ndim() == 1 &&
                offsets.size() >= 2 && offsets.size() <= vertices.size() + 1,
            "invalid path array");
    int n = static_cast<int>(positions.shape(0)), count = static_cast<int>(offsets.size()) - 1;
    const auto* p = positions.data();
    const auto* v = vertices.data();
    const auto* z = offsets.data();
    require(z[0] == 0 && z[count] == 2 * n, "invalid boundaries");
    std::vector<int> active;
    std::vector<Vec> vectors;
    for (int j = 0; j < count; j++) {
        int lo = z[j], hi = z[j + 1];
        require(lo >= 0 && hi > lo && hi <= 2 * n, "invalid cycle");
        Vec sum{};
        int u = v[lo];
        require(u >= 0 && u < n, "invalid vertex");
        for (int k = lo + 1; k <= hi; k++) {
            int w = v[k == hi ? lo : k];
            require(w >= 0 && w < n, "invalid vertex");
            for (int t = 0; t < 3; t++) {
                double d = p[3 * w + t] - p[3 * u + t];
                sum[t] += d - std::floor(d + 0.5);
            }
            u = w;
        }
        if (norm_sq(sum) > 1e-6) {
            active.push_back(j);
            vectors.push_back(sum);
        }
    }
    Array ids(active.size());
    Real vec({static_cast<int>(vectors.size()), 3});
    std::copy(active.begin(), active.end(), ids.mutable_data());
    for (std::size_t j = 0; j < vectors.size(); j++) {
        std::copy_n(vectors[j].begin(), 3, vec.mutable_data() + 3 * j);
    }
    return py::make_tuple(ids, vec);
}
} // namespace
void bind_split(py::module_& m) {
    m.def("moments", &moments);
    py::class_<Geom>(m, "Repair").def(py::init(&geometry)).def("run", &refine);
    py::class_<Paths>(m, "Paths")
        .def(py::init<const Array&, const Array&>())
        .def("ports", &Paths::ports)
        .def("cycles", &Paths::cycles);
}
