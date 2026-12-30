#pragma once
// Periodic hexagonal ice. See tests/geometry.py and README.md for conventions.
// A slab contains M*Z vertices on each side of a honeycomb layer. The small
// exact examples use M=2,4 and Z=2,3,4. A boundary word uses one bit per vertical edge.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ice {
inline int weight(unsigned bits) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount(bits);
#else
    int v = 0;
    while (bits) {
        bits &= bits - 1;
        ++v;
    }
    return v;
#endif
}

struct Moment {
    std::int64_t count = 0, x = 0, z = 0, xx = 0, zz = 0;
    void add(int dx, int dz) noexcept {
        ++count;
        x += dx;
        z += dz;
        xx += dx * dx;
        zz += dz * dz;
    }
    bool operator==(const Moment& m) const noexcept {
        return count == m.count && x == m.x && z == m.z && xx == m.xx && zz == m.zz;
    }
};

template <int M, int Z = M> struct Layer {
    static_assert((M == 2 || M == 4) && Z >= 2 && Z <= 4, "supported transverse dimensions");
    static constexpr int sites = M * Z, width = 1 << Z, rows = 1 << sites;
    static constexpr int strip = width - 1;
    struct Tile {
        // 'send' exits to the next row. 'out' goes to the next layer.
        int send, out, dx, dz, p, q;
    };
    using Tiles = std::vector<Tile>;
    std::array<std::array<std::array<Tiles, width>, width>, 2> table{};

    static int slice(int word, int row) { return (word >> (Z * row)) & strip; }
    static int rotate(int bits, int shift) {
        shift = (Z + shift % Z) % Z;
        return ((bits << shift) | (bits >> (Z - shift))) & strip;
    }
    Layer() {
        for (int odd = 0; odd < 2; ++odd) {
            for (int p = 0; p < width; ++p) {
                for (int q = 0; q < width; ++q) {
                    const int side = rotate(q, odd ? 1 : -1);
                    for (int send = 0; send < width; ++send) {
                        // The ice rule at A selects one or two horizontal edges.
                        if ((p | q | send) != strip || (p & q & send)) {
                            continue;
                        }
                        int in = (p & q) | (p & send) | (q & send);
                        for (int recv = 0; recv < width; ++recv) {
                            if ((p | side | recv) != strip || (p & side & recv)) {
                                continue;
                            }
                            int out = (p & side) | (p & recv) | (side & recv);
                            int dx = 2 * weight(send) - weight(p) - weight(q);
                            int dz = (odd ? -1 : 1) * (weight(p) - weight(q));
                            table[odd][in][recv].push_back({send, out, dx, dz, p, q});
                        }
                    }
                }
            }
        }
        for (const auto& a : table) {
            for (const auto& b : a) {
                for (const auto& t : b) {
                    if (t.size() > 81) {
                        throw std::logic_error("tile bound");
                    }
                }
            }
        }
    }
    // Keep only the last-row choices that close the periodic strip.
    using Ends = std::array<std::array<Tiles, width>, width>;
    Ends closing(int row) const {
        Ends dest;
        for (int prev = 0; prev < width; ++prev) {
            for (auto t : table[1][row][prev]) {
                dest[prev][t.send].push_back(t);
            }
        }
        return dest;
    }
    template <class F> void visit(int in, F&& record) const {
        if (in < 0 || in >= rows) {
            throw std::out_of_range("invalid word");
        }
        const auto last = closing(slice(in, M - 1));
        const auto& first = table[0][slice(in, 0)];
        for (int h = 0; h < width; ++h) {
            for (auto a : first[h]) {
                if constexpr (M == 2) {
                    for (auto b : last[a.send][h]) {
                        record(a.out | (b.out << Z), a.dx + b.dx, a.dz + b.dz);
                    }
                } else {
                    for (auto b : table[1][slice(in, 1)][a.send]) {
                        for (auto c : table[0][slice(in, 2)][b.send]) {
                            const int v = a.out | (b.out << Z) | (c.out << (2 * Z));
                            const int x = a.dx + b.dx + c.dx, z = a.dz + b.dz + c.dz;
                            for (auto d : last[c.send][h]) {
                                record(v | (d.out << (3 * Z)), x + d.dx, z + d.dz);
                            }
                        }
                    }
                }
            }
        }
    }
    void tally(int in, std::vector<Moment>& output) const {
        output.assign(rows, Moment{});
        visit(in, [&](int j, int x, int z) { output[j].add(x, z); });
    }
};

struct Image {
    int word;
    int sym;
    bool complement;
};
struct Orbit {
    int rep;
    std::vector<Image> members;
};

// The two sublattices have opposite half-row offsets. Translate both
// sides, optionally reflecting z. The moment in z changes sign on reflection.
template <int M, int Z = M> struct Symmetries {
    using L = Layer<M, Z>;
    static constexpr int order = 2 * M * Z;
    std::array<std::array<std::vector<int>, order>, 2> perm;
    static int move(int cell, int side, int sym) {
        int x = cell / Z, z = cell % Z, q = (sym / 2) / Z, r = (sym / 2) % Z;
        int twice = 2 * z + ((x & 1) ^ side);
        int u = (x + q) % M;
        int v = (2 * Z + (sym & 1 ? -twice : twice) + 2 * r + (q & 1)) % (2 * Z);
        if ((v & 1) != ((u & 1) ^ side)) {
            throw std::logic_error("stagger");
        }
        return u * Z + (v >> 1);
    }
    Symmetries() {
        for (int side = 0; side < 2; ++side) {
            for (int g = 0; g < order; ++g) {
                auto& p = perm[side][g];
                p.resize(L::rows);
                for (int w = 1; w < L::rows; ++w) {
                    int last = w & -w;
                    p[w] = p[w ^ last] | (1 << move(weight(last - 1), side, g));
                }
            }
        }
    }
    std::vector<Orbit> orbits(int k) const {
        std::vector<bool> seen(L::rows);
        std::vector<Orbit> groups;
        for (int i = 0; i < L::rows; ++i) {
            if (weight(i) == k && !seen[i]) {
                Orbit orb{i, {}};
                for (int flip = 0; flip <= (2 * k == L::sites); ++flip) {
                    for (int g = 0; g < order; ++g) {
                        int j = perm[0][g][i] ^ (flip ? L::rows - 1 : 0);
                        if (!seen[j]) {
                            orb.members.push_back({j, g, flip != 0});
                            seen[j] = true;
                        }
                    }
                }
                groups.push_back(std::move(orb));
            }
        }
        return groups;
    }
};

template <int M, int Z = M> struct Sector {
    using L = Layer<M, Z>;
    const int k;
    std::vector<int> words, idx;
    std::vector<Orbit> orbits;
    int n, stride;
    Sector(int count, const Symmetries<M, Z>& sym)
        : k(count), idx(L::rows, -1), orbits(sym.orbits(k)) {
        if (k < 0 || k > L::sites) {
            throw std::out_of_range("sector");
        }
        for (int i = 0; i < L::rows; ++i) {
            if (weight(i) == k) {
                idx[i] = static_cast<int>(words.size());
                words.push_back(i);
            }
        }
        n = static_cast<int>(words.size());
        stride = ((n + 31) / 32) * 32;
        int found = 0;
        for (auto& g : orbits) {
            found += static_cast<int>(g.members.size());
        }
        if (n != found) {
            throw std::logic_error("incomplete symmetry partition");
        }
    }
};

// Columns are stored channel first. Allocation is for only one vertical
// winding sector at a time. The check before packing is part of the proof
// of the integer limits in the inner products.
struct Table {
    using Scalar = std::int16_t;
    std::size_t n, stride, plane;
    std::vector<Scalar> data;
    explicit Table(int size, int pitch)
        : n(size), stride(pitch), plane(n * stride), data(5 * plane) {}
    const Scalar* row(int channel, int i) const {
        return data.data() + channel * plane + i * stride;
    }
    void store(int i, int j, const Moment& m, int sx, int sz) {
        std::size_t pos = i * stride + j;
        data[pos] = static_cast<Scalar>(m.count);
        data[pos + plane] = static_cast<Scalar>(m.x * sx);
        data[pos + 2 * plane] = static_cast<Scalar>(m.z * sz);
        data[pos + 3 * plane] = static_cast<Scalar>(m.xx);
        data[pos + 4 * plane] = static_cast<Scalar>(m.zz);
    }
    static bool fits(const Moment& p) {
        constexpr int lim = std::numeric_limits<Scalar>::max();
        return p.count <= lim && p.xx <= lim && p.zz <= lim && -lim <= p.x && p.x <= lim &&
               -lim <= p.z && p.z <= lim;
    }
    Moment read(int i, int j) const {
        return {row(0, i)[j], row(1, i)[j], row(2, i)[j], row(3, i)[j], row(4, i)[j]};
    }
};

template <int M, int Z = M>
Table build(const Layer<M, Z>& tiles, const Sector<M, Z>& sector, const Symmetries<M, Z>& sym) {
    Table table(sector.n, sector.stride);
    const int size = static_cast<int>(sector.orbits.size());
    int errors = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(+ : errors)
#endif
    {
        std::vector<Moment> work;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int i = 0; i < size; ++i) {
            const auto& orb = sector.orbits[i];
            tiles.tally(orb.rep, work);
            for (int j = 0; j < Layer<M, Z>::rows; ++j) {
                if ((work[j].count && sector.idx[j] < 0) || !Table::fits(work[j])) {
                    ++errors;
                }
            }
            for (const auto& move : orb.members) {
                int dest = sector.idx[move.word];
                int sx = move.complement ? -1 : 1;
                int sz = (move.sym & 1) ? -sx : sx;
                int flip = move.complement ? Layer<M, Z>::rows - 1 : 0;
                const auto& inverse = sym.perm[1][move.sym];
                for (int j = 0; j < sector.n; ++j) {
                    int out = sector.words[j], v = inverse[out] ^ flip;
                    table.store(dest, sector.idx[v], work[out], sx, sz);
                }
            }
        }
    }
    if (errors) {
        throw std::overflow_error("moment range or layer conservation failure");
    }
    return table;
}
} // namespace ice
