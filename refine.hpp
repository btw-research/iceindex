#pragma once
// Directed, ordered adjacency for the optional second polarization pass.
// This file is independent of Python. The caller supplies random indices
// and a tie-aware squared-norm comparison.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace ice::repair {
using Vec = std::array<double, 3>;
using Arc = std::array<int, 2>;

inline void check(bool b) {
    if (!b) {
        throw std::invalid_argument("invalid polarization input");
    }
}

class Two {
    int nbr[2] = {-1, -1};
    int size = 0;

  public:
    void push(int v) {
        check(size < 2);
        nbr[size++] = v;
    }
    void pop(int v) {
        check(size > 0);
        if (nbr[0] == v) {
            if (size > 1) {
                nbr[0] = nbr[1];
            }
        } else {
            check(size == 2 && nbr[1] == v);
        }
        --size;
    }
    int operator[](int k) const {
        check(k >= 0 && k < size);
        return nbr[k];
    }
    bool full() const { return size == 2 && nbr[0] != nbr[1]; }
};

struct Geometry {
    int n, side;
    std::vector<Vec> points;
    std::vector<int> region;
    std::vector<std::vector<int>> bucket;
    Geometry(int length, int width, const double* xyz, const int* zones, const int* sorted,
             const int* boundaries)
        : n(length), side(width), points(n), region(n), bucket(side * side * side) {
        int cells = static_cast<int>(bucket.size());
        std::vector<bool> seen(n);
        check(boundaries[0] == 0 && boundaries[cells] == n);
        for (int v = 0; v < n; v++) {
            for (int k = 0; k < 3; k++) {
                double z = xyz[3 * v + k];
                check(std::isfinite(z) && std::abs(z) < 8.0);
                points[v][k] = z;
            }
            check(zones[v] >= 0 && zones[v] < cells);
            region[v] = zones[v];
        }
        for (int i = 0; i < cells; i++) {
            int a = boundaries[i], b = boundaries[i + 1];
            check(0 <= a && a < b && b <= n);
            for (int j = a; j < b; j++) {
                int v = sorted[j];
                check(v >= 0 && v < n && region[v] == i && !seen[v]);
                seen[v] = true;
                bucket[i].push_back(v);
            }
        }
    }
    const std::vector<int>& targets(int u, const Vec& pol) const {
        int index = region[u], key = 0;
        for (int k = 2, p = 1; k >= 0; --k, p *= side) {
            int off = std::abs(pol[k]) < 0.01 ? 0 : side / 2;
            key += ((index % side + off) % side) * p;
            index /= side;
        }
        return bucket[key];
    }
    void add(Vec& v, int u, int w) const {
        for (int k = 0; k < 3; k++) {
            double d = points[w][k] - points[u][k];
            v[k] += d - std::floor(d + 0.5);
        }
    }
};

class Directed {
    const Geometry& g;
    std::vector<int> order;
    std::vector<Two> succ, pred;
    std::vector<int> left, right, next, prev, after, walk, marked;
    Vec pol{};

    // A BFS from both ends, in insertion order. On an equal frontier
    // expand from the start. This choice matters when shortest paths tie.
    void connect(int u, int v) {
        std::fill(prev.begin(), prev.end(), -1);
        std::fill(after.begin(), after.end(), -1);
        left.assign(1, u);
        right.assign(1, v);
        prev[u] = u;
        after[v] = v;
        int meet = u == v ? u : -1;
        while (meet == -1) {
            bool fwd = left.size() <= right.size();
            auto& active = fwd ? left : right;
            auto& arcs = fwd ? succ : pred;
            auto& own = fwd ? prev : after;
            auto& other = fwd ? after : prev;
            if (active.empty()) {
                throw std::invalid_argument("no directed path in graph");
            }
            next.clear();
            for (int site : active) {
                for (int k : {0, 1}) {
                    int x = arcs[site][k];
                    if (own[x] < 0) {
                        own[x] = site;
                        next.push_back(x);
                    }
                    if (other[x] >= 0) {
                        meet = x;
                        break;
                    }
                }
                if (meet >= 0) {
                    break;
                }
            }
            active.swap(next);
        }
        auto p = walk.size();
        for (int i = meet; i != u; i = prev[i]) {
            walk.push_back(i);
        }
        std::reverse(walk.begin() + p, walk.end());
        for (int i = meet; i != v; i = after[i]) {
            walk.push_back(after[i]);
        }
    }

    template <class NoLarger> bool attempt(int u, int v, NoLarger& accept) {
        if (u == v) {
            return false;
        }
        walk.assign(1, u);
        connect(u, v);
        auto mid = walk.size();
        connect(v, u);
        Vec a{}, b{};
        for (std::size_t j = 1; j < mid; j++) {
            marked[walk[j - 1]] = walk[j];
            g.add(a, walk[j - 1], walk[j]);
        }
        bool common = false;
        for (std::size_t j = mid; j < walk.size(); j++) {
            if (marked[walk[j - 1]] == walk[j]) {
                common = true;
            }
            g.add(b, walk[j - 1], walk[j]);
        }
        for (std::size_t j = 1; j < mid; j++) {
            marked[walk[j - 1]] = -1;
        }
        if (common) {
            return false;
        }
        Vec candidate{};
        bool zero = true;
        for (int k = 0; k < 3; k++) {
            double d = a[k] + b[k];
            zero = zero && std::abs(d) <= 1e-3;
            candidate[k] = pol[k] - 2 * d;
        }
        if (zero || !accept(candidate, pol)) {
            return false;
        }
        for (std::size_t j = 1; j < walk.size(); j++) {
            int x = walk[j - 1], y = walk[j];
            succ[x].pop(y);
            pred[y].pop(x);
        }
        for (std::size_t j = 1; j < walk.size(); j++) {
            int x = walk[j - 1], y = walk[j];
            succ[y].push(x);
            pred[x].push(y);
        }
        pol = candidate;
        return true;
    }

  public:
    Directed(const Geometry& geom, const int* labels, const int* offsets,
             const unsigned char* signs, int count)
        : g(geom), succ(g.n), pred(g.n), prev(g.n), after(g.n), marked(g.n, -1) {
        std::vector<bool> seen(g.n);
        check(offsets[0] == 0 && offsets[count] == 2 * g.n);
        for (int j = 0; j < count; j++) {
            int a = offsets[j], b = offsets[j + 1];
            check(a >= 0 && b >= a && b <= 2 * g.n && b - a >= 3);
            const int stride = signs[j] ? 1 : -1;
            int u = labels[a];
            check(u >= 0 && u < g.n);
            for (int k = 1; k <= b - a; k++) {
                int v = labels[a + (b - a + stride * k) % (b - a)];
                check(v >= 0 && v < g.n && u != v);
                if (!seen[u]) {
                    seen[u] = true;
                    order.push_back(u);
                }
                succ[u].push(v);
                u = v;
            }
        }
        check(static_cast<int>(order.size()) == g.n);
        for (int x : order) {
            check(succ[x].full());
            for (int k : {0, 1}) {
                int y = succ[x][k];
                pred[y].push(x);
                g.add(pol, x, y);
            }
        }
        for (int x : order) {
            check(pred[x].full());
        }
    }

    template <class Draw, class NoLarger> int improve(int steps, Draw& rng, NoLarger accept) {
        int iterations = 0;
        while (iterations < steps) {
            int u = order[rng(g.n)];
            const auto& candidates = g.targets(u, pol);
            int v =
                candidates[candidates.size() == 1 ? 0
                                                  : rng(static_cast<unsigned>(candidates.size()))];
            ++iterations;
            attempt(u, v, accept);
            if (std::max({std::abs(pol[0]), std::abs(pol[1]), std::abs(pol[2])}) <= 1e-3) {
                break;
            }
        }
        return iterations;
    }
    template <class Emit> void output(Emit fn) const {
        for (int u : order) {
            for (int k : {0, 1}) {
                fn(u, succ[u][k]);
            }
        }
    }
};
} // namespace ice::repair
