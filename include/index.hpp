#pragma once

#include "layer.hpp"

#if !defined(__SIZEOF_INT128__) || defined(ICE_USE_BOOST)
#include <boost/multiprecision/cpp_int.hpp>
#endif
#include <random>
#include <string>
#include <string_view>
#include <type_traits>

namespace ice {
#if defined(__SIZEOF_INT128__) && !defined(ICE_USE_BOOST)
using Rank = __uint128_t;
#else
using Rank = boost::multiprecision::uint128_t;
#endif

inline std::string decimal(Rank x) {
    std::string s;
    do {
        s.push_back(static_cast<char>('0' + static_cast<unsigned>(x % 10)));
        x /= 10;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}

inline Rank number(const std::string& s, Rank limit = (std::numeric_limits<Rank>::max)()) {
    Rank out = 0;
    if (s.empty()) {
        throw std::invalid_argument("expected a nonnegative integer");
    }
    for (char c : s) {
        if (c < '0' || c > '9') {
            throw std::invalid_argument("expected decimal digits");
        }
        unsigned v = c - '0';
        if (v > limit || out > (limit - v) / 10) {
            throw std::out_of_range("integer out of range");
        }
        out = 10 * out + v;
    }
    return out;
}

template <int M, int Z = M, int Y = M> struct State {
    // Row-major bit x*Z+z. For each layer the four masks specify the
    // direction of the three A->B edges and the upward vertical edge.
    std::array<std::array<int, 4>, Y> masks{};
    bool operator==(const State& b) const { return masks == b.masks; }
    std::array<int, 3> winding() const {
        int x = 0, z = 0;
        for (const auto& v : masks) {
            x += 2 * weight(v[2]) - weight(v[0]) - weight(v[1]);
            for (int i = 0; i < M; ++i) {
                z += (1 - 2 * (i & 1)) *
                     (weight(Layer<M, Z>::slice(v[0], i)) - weight(Layer<M, Z>::slice(v[1], i)));
            }
        }
        if ((2 * x) % (3 * M) || z % Z) {
            throw std::invalid_argument("nonintegral winding");
        }
        return {{2 * x / (3 * M), 2 * weight(masks[Y - 1][3]) - M * Z, z / Z}};
    }
};

template <class Generator> Rank below(Rank stop, Generator& g) {
    if (!stop) {
        throw std::invalid_argument("empty interval");
    }
    if (stop == 1) {
        return 0;
    }
    unsigned bits = 0;
    for (Rank top = stop - 1; top; top >>= 1) {
        ++bits;
    }
    std::uniform_int_distribution<std::uint64_t> draw;
    Rank mask = bits == 128 ? (std::numeric_limits<Rank>::max)() : (Rank(1) << bits) - 1;
    for (;;) {
        Rank r = draw(g);
        if (bits > 64) {
            r |= Rank(draw(g)) << 64;
        }
        r &= mask;
        if (r < stop) {
            return r;
        }
    }
}

// Routes hold at most 2*16^3 local lists. This is sufficient for decoding a
// specified entry T[i,j] and its inverse without storing complete ice states.
template <int M, int Z = M, int Y = M> class Routes {
    using L = Layer<M, Z>;
    using Tile = typename L::Tile;
    using Group = std::array<typename L::Tiles, L::width>;
    std::vector<Group> lists_{2 * L::width * L::width};
    static int key(int odd, int i, int j) { return (odd * L::width + i) * L::width + j; }
    const Group& get(int row, int i, int j) const {
        return lists_[key(row % 2, L::slice(i, row), L::slice(j, row))];
    }
    // Two rows form one open strip. Retain the old (h,a,b) order,
    // and a stable permutation by the two boundary ports for fast closure.
    struct Strip {
        std::uint8_t p, q, send, port;
    };
    static constexpr int pair_width = L::width * L::width;
    struct Closure {
        std::uint32_t start = 0;
        std::array<std::uint8_t, pair_width + 1> prefix{};
    };
    std::vector<Strip> strips_;
    std::vector<Closure> close_;
    std::vector<std::uint8_t> positions_;

    void prepare_strips() {
        static_assert(M == 4, "only for four-row cells");
        close_.resize(pair_width * pair_width);
        strips_.reserve(pair_width * pair_width * 42);
        positions_.reserve(pair_width * pair_width * 42);
        for (int i = 0; i < pair_width; ++i) {
            for (int j = 0; j < pair_width; ++j) {
                Closure& c = close_[i * pair_width + j];
                c.start = static_cast<std::uint32_t>(strips_.size());
                for (int h = 0; h < L::width; ++h) {
                    for (const auto& a : get(0, i, j)[h]) {
                        for (const auto& b : get(1, i, j)[a.send]) {
                            if (strips_.size() - c.start >= 255) {
                                throw std::overflow_error("open strip count");
                            }
                            auto port = static_cast<std::uint8_t>(b.send * L::width + h);
                            strips_.push_back({static_cast<std::uint8_t>(a.p | (b.p << Z)),
                                               static_cast<std::uint8_t>(a.q | (b.q << Z)),
                                               static_cast<std::uint8_t>(a.send | (b.send << Z)),
                                               port});
                            ++c.prefix[h * L::width + b.send + 1];
                        }
                    }
                }
                for (int q = 1; q <= pair_width; ++q) {
                    c.prefix[q] += c.prefix[q - 1];
                }
                auto cursors = c.prefix;
                positions_.resize(strips_.size());
                for (std::size_t t = c.start; t < strips_.size(); ++t) {
                    const auto z = strips_[t].port;
                    const int rev = (z % L::width) * L::width + (z / L::width);
                    positions_[c.start + cursors[rev]++] = static_cast<std::uint8_t>(t - c.start);
                }
            }
        }
    }
    void decode_strips(int in, int out, int layer, int which, std::array<int, 4>& masks) const {
        const Closure& left = close_[(in % pair_width) * pair_width + out % pair_width];
        const Closure& right = close_[(in / pair_width) * pair_width + out / pair_width];
        const int flip = layer % 2 ? L::rows - 1 : 0;
        for (int i = 0; i < left.prefix.back(); ++i) {
            const auto& l = strips_[left.start + i];
            const int n = right.prefix[l.port + 1] - right.prefix[l.port];
            if (which >= n) {
                which -= n;
                continue;
            }
            if (which < 0) {
                break;
            }
            const int pos = positions_[right.start + right.prefix[l.port] + which];
            const auto& r = strips_[right.start + pos];
            masks = {flip ^ (l.p | (r.p << (2 * Z))), flip ^ (l.q | (r.q << (2 * Z))),
                     flip ^ (l.send | (r.send << (2 * Z))), layer % 2 ? in : out};
            return;
        }
        throw std::invalid_argument("inconsistent layer boundary or rank");
    }

    template <bool Decode>
    int route(int in, int out, int layer, int which, std::array<int, 4>& masks) const {
        std::array<Tile, M> chosen{};
        int match = 0;
        const int flip = layer % 2 ? L::rows - 1 : 0;
        auto accepts = [&](int index) {
            if constexpr (Decode) {
                if (index != which) {
                    return false;
                }
                masks = {flip, flip, flip, layer % 2 ? in : out};
                for (int x = 0; x < M; ++x) {
                    masks[0] ^= chosen[x].p << (Z * x);
                    masks[1] ^= chosen[x].q << (Z * x);
                    masks[2] ^= chosen[x].send << (Z * x);
                }
            } else {
                for (int x = 0; x < M; ++x) {
                    if (chosen[x].p != L::slice(masks[0] ^ flip, x) ||
                        chosen[x].q != L::slice(masks[1] ^ flip, x) ||
                        chosen[x].send != L::slice(masks[2] ^ flip, x)) {
                        return false;
                    }
                }
            }
            return true;
        };
        const auto& first = get(0, in, out);
        const auto& second = get(1, in, out);
        for (int h = 0; h < L::width; ++h) {
            for (const auto& a : first[h]) {
                chosen[0] = a;
                for (const auto& b : second[a.send]) {
                    chosen[1] = b;
                    if constexpr (M == 2) {
                        if (b.send == h && accepts(match++)) {
                            return match - 1;
                        }
                    } else {
                        for (const auto& c : get(2, in, out)[b.send]) {
                            chosen[2] = c;
                            for (const auto& d : get(3, in, out)[c.send]) {
                                if (d.send == h) {
                                    chosen[3] = d;
                                    if (accepts(match++)) {
                                        return match - 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        throw std::invalid_argument("inconsistent layer boundary or rank");
    }

  public:
    explicit Routes(const L& table) {
        for (int odd = 0; odd < 2; ++odd) {
            for (int i = 0; i < L::width; ++i) {
                for (int h = 0; h < L::width; ++h) {
                    for (const auto& t : table.table[odd][i][h]) {
                        lists_[key(odd, i, t.out)][h].push_back(t);
                    }
                }
            }
        }
        if constexpr (M == 4) {
            prepare_strips();
        }
    }
    void decode(int i, int j, int layer, int value, State<M, Z, Y>& state) const {
        if constexpr (M == 4) {
            decode_strips(i, j, layer, value, state.masks[layer]);
        } else {
            route<true>(i, j, layer, value, state.masks[layer]);
        }
    }
    int encode(int i, int j, int layer, const State<M, Z, Y>& state) const {
        auto row = state.masks[layer];
        return route<false>(i, j, layer, 0, row);
    }
};

template <int M, int Z = M, int Y = M> struct Permutations {
    using L = Layer<M, Z>;
    Symmetries<M, Z> direct;
    std::array<std::array<std::vector<int>, Symmetries<M, Z>::order>, 2> inverse;
    Permutations() {
        for (int a = 0; a < 2; ++a) {
            for (int s = 0; s < Symmetries<M, Z>::order; ++s) {
                auto& p = inverse[a][s];
                p.resize(L::rows);
                for (int i = 0; i < L::rows; ++i) {
                    p[direct.perm[a][s][i]] = i;
                }
            }
        }
    }
    int move(int side, const Image& g, int w, bool reverse) const {
        int flip = g.complement != reverse ? L::rows - 1 : 0;
        return direct.perm[side][g.sym][w] ^ flip;
    }
    int undo(int side, const Image& g, int w, bool reverse) const {
        int flip = g.complement != reverse ? L::rows - 1 : 0;
        return inverse[side][g.sym][w ^ flip];
    }
};

// A snapshot is just the two tables as little-endian words in a fixed order.
// Dimensions are derived from M, never read from the byte stream. The public
// Python interface also checks an expected digest before passing any bytes.
class Snapshot {
    std::string_view bytes_;

  public:
    explicit Snapshot(std::string_view bytes) : bytes_(bytes) {}
    template <class U> U take() {
        if (bytes_.size() < sizeof(U)) {
            throw std::invalid_argument("short ice snapshot");
        }
        unsigned v = 0;
        for (std::size_t i = 0; i < sizeof(U); ++i) {
            v |= unsigned(static_cast<unsigned char>(bytes_[i])) << (8 * i);
        }
        bytes_.remove_prefix(sizeof(U));
        if (v > (std::numeric_limits<U>::max)()) {
            throw std::invalid_argument("invalid ice snapshot value");
        }
        return static_cast<U>(v);
    }
    template <class U> static void write(std::string& dest, U v) {
        for (std::size_t i = 0; i < sizeof(U); ++i) {
            dest.push_back(static_cast<char>((unsigned(v) >> (8 * i)) & 255u));
        }
    }
    bool empty() const { return bytes_.empty(); }
};

struct Where {
    int orbit, image;
};

template <int M, int Z = M, int Y = M> class Section {
    using L = Layer<M, Z>;
    using Entry = std::int16_t;
    using Row = std::vector<Entry>;
    using Acc = std::uint32_t;
    static constexpr int chunk = 64;
    using Group = std::vector<Rank>;
    Sector<M, Z> s_;
    std::vector<Where> owner_;
    std::vector<Row> matrix_;
    std::vector<std::vector<Acc>> gram_;
    std::vector<Group> prefix_;
    // Squared row norms at each chunk boundary. For sampling only, never
    // change the rank order, serialization or ordinary draw stream.
    std::vector<std::vector<Acc>> squares_;
    std::vector<Rank> ends_;
    Rank half_ = 0;

    const Image& image(Where q) const { return s_.orbits[q.orbit].members[q.image]; }
    int count(int orbit, int j) const { return matrix_[orbit][j]; }

    static Acc dot(const Row& x, const Row& y) {
        // Checked bound below allows SIMD pairs of signed 16-bit products.
        std::int32_t v = 0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            v += x[i] * y[i];
        }
        return static_cast<Acc>(v);
    }
    void prepare(const Permutations<M, Z, Y>& p, const L& tiles) {
        int n = static_cast<int>(s_.orbits.size());
        int errors = 0, max_entry = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(+ : errors) reduction(max : max_entry) if (n >= 8)
#endif
        {
            std::vector<int> work(L::rows);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
            for (int r = 0; r < n; ++r) {
                std::fill(work.begin(), work.end(), 0);
                tiles.visit(s_.orbits[r].rep, [&](int j, int, int) { ++work[j]; });
                auto& row = matrix_[r];
                row.resize(s_.n);
                for (int j = 0; j < s_.n; ++j) {
                    int v = work[s_.words[j]];
                    max_entry = std::max(max_entry, v);
                    row[j] = static_cast<Entry>(v);
                }
                for (int j = 0; j < L::rows; ++j) {
                    if (work[j] && s_.idx[j] < 0) {
                        ++errors;
                    }
                }
            }
        }
        if (errors || max_entry > std::numeric_limits<Entry>::max() ||
            std::uint64_t(max_entry) * max_entry * s_.n >
                std::numeric_limits<std::int32_t>::max()) {
            throw std::overflow_error("transfer count or Gram bound");
        }
        if constexpr (Y == 4) {
            for (auto& row : gram_) {
                row.resize(s_.n);
            }
#ifdef _OPENMP
#pragma omp parallel if (s_.n >= 32)
#endif
            {
                Row other(s_.n);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
                for (int word = 0; word < s_.n; ++word) {
                    const auto w = owner_[word];
                    const auto& g = image(w);
                    for (int j = 0; j < s_.n; ++j) {
                        const int v = p.move(1, g, s_.words[j], false);
                        other[s_.idx[v]] = matrix_[w.orbit][j];
                    }
                    for (int i = w.orbit; i < n; ++i) {
                        gram_[i][word] = dot(matrix_[i], other);
                    }
                }
            }
            // R is a symmetric Gram matrix invariant under simultaneous
            // action. R(i,g r) = R(r,g^{-1} i). The upper off-diagonal
            // blocks therefore cost only a permutation, no products.
            for (int word = 0; word < s_.n; ++word) {
                const auto w = owner_[word];
                const auto& g = image(w);
                for (int i = 0; i < w.orbit; ++i) {
                    int j = p.undo(0, g, s_.orbits[i].rep, false);
                    gram_[i][word] = gram_[w.orbit][s_.idx[j]];
                }
            }
        }
    }
    void load(Snapshot& data) {
        for (auto& row : matrix_) {
            row.resize(s_.n);
            for (auto& v : row) {
                v = data.take<Entry>();
                if (std::uint64_t(v) * v * s_.n > std::numeric_limits<std::int32_t>::max()) {
                    throw std::invalid_argument("invalid transfer entry");
                }
            }
        }
        if constexpr (Y == 4) {
            for (auto& row : gram_) {
                row.resize(s_.n);
                for (auto& v : row) {
                    v = data.take<Acc>();
                }
            }
        }
    }
    void build_prefix() {
        for (int r = 0; r < static_cast<int>(s_.orbits.size()); ++r) {
            auto& sums = prefix_[r];
            Rank v = 0;
            if constexpr (Y == 4) {
                for (int i = 0; i < s_.n; ++i) {
                    auto g = gram_[r][i];
                    v += Rank(g) * g;
                    if (i % chunk == chunk - 1 || i + 1 == s_.n) {
                        sums.push_back(v);
                    }
                }
            } else {
                v = dot(matrix_[r], matrix_[r]);
                sums.push_back(v);
            }
            if (!v) {
                throw std::logic_error("empty row");
            }
            half_ += v * s_.orbits[r].members.size();
            ends_.push_back(half_);
        }
    }
    // Product of the two layer counts sharing an intermediate boundary.
    struct EntryPair {
        int first, second;
    };
    EntryPair pair(int r, int k, int j, const Permutations<M, Z, Y>& p) const {
        auto w = owner_[k];
        int inv = p.undo(1, image(w), s_.words[j], false);
        return {count(r, j), count(w.orbit, s_.idx[inv])};
    }
    void decode_pair(int r, int k, const Image& t, bool flip, int layer, Acc value,
                     const Permutations<M, Z, Y>& p, const Routes<M, Z, Y>& routes,
                     State<M, Z, Y>& dest) const {
        for (int j = 0; j < s_.n; ++j) {
            auto u = pair(r, k, j, p);
            Acc mass = Acc(u.first) * u.second;
            if (value >= mass) {
                value -= mass;
                continue;
            }
            int i0 = p.move(0, t, s_.orbits[r].rep, flip), i1 = p.move(0, t, s_.words[k], flip);
            int mid = p.move(1, t, s_.words[j], flip);
            routes.decode(i0, mid, layer == 2 ? 3 : 0, static_cast<int>(value / u.second), dest);
            routes.decode(i1, mid, layer == 2 ? 2 : 1, static_cast<int>(value % u.second), dest);
            return;
        }
        throw std::logic_error("rank past row");
    }
    // The terms a_j b_j are expensive to accumulate for each new pair
    // of boundary words. Draw one of a_j^2 + b_j^2 slots. Accept
    // exactly 2 a_j b_j of them, two per ordered pair of fillings. The
    // second row is only a permutation of its orbit representative.
    template <class RNG>
    bool product_pair(int r, int k, const Image& t, bool flip, int layer,
                      const Permutations<M, Z, Y>& p, const Routes<M, Z, Y>& routes,
                      State<M, Z, Y>& dest, RNG& rng) const {
        const auto w = owner_[k];
        const Acc a2 = squares_[r].back(), b2 = squares_[w.orbit].back();
        const Acc denominator = a2 + b2;
        if (!denominator || denominator < a2) {
            throw std::overflow_error("row norms");
        }
        std::uniform_int_distribution<Acc> draw(0, denominator - 1);
        for (int tries = 0; tries < 16; ++tries) {
            Acc v = draw(rng);
            const bool second = v >= a2;
            if (second) {
                v -= a2;
            }
            const int row = second ? w.orbit : r;
            const auto& group = squares_[row];
            int block =
                static_cast<int>(std::upper_bound(group.begin(), group.end(), v) - group.begin());
            if (block) {
                v -= group[block - 1];
            }
            int j = block * chunk;
            for (; j < s_.n; ++j) {
                Acc n = static_cast<Acc>(matrix_[row][j]);
                if (v < n * n) {
                    break;
                }
                v -= n * n;
            }
            if (j >= s_.n) {
                throw std::logic_error("invalid squared prefix");
            }
            if (second) {
                j = s_.idx[p.move(1, image(w), s_.words[j], false)];
            }
            auto u = pair(r, k, j, p);
            const auto a = static_cast<Acc>(u.first), b = static_cast<Acc>(u.second);
            if (second) {
                v += a * a;
            }
            if (v >= 2 * a * b) {
                continue;
            }
            v /= 2;
            const int i0 = p.move(0, t, s_.orbits[r].rep, flip),
                      i1 = p.move(0, t, s_.words[k], flip);
            const int mid = p.move(1, t, s_.words[j], flip);
            routes.decode(i0, mid, layer == 2 ? 3 : 0, static_cast<int>(v / b), dest);
            routes.decode(i1, mid, layer == 2 ? 2 : 1, static_cast<int>(v % b), dest);
            return true;
        }
        return false;
    }
    Acc encode_pair(int r, int k, const Image& t, bool flip, int layer,
                    const Permutations<M, Z, Y>& p, const Routes<M, Z, Y>& routes,
                    const State<M, Z, Y>& state) const {
        int i0 = state.masks[(layer + Y - 1) % Y][3], i1 = state.masks[layer + 1][3];
        int mid = state.masks[layer][3];
        int j = s_.idx[p.undo(1, t, mid, flip)];
        if (j < 0) {
            throw std::invalid_argument("inconsistent winding");
        }
        Acc offset = 0;
        for (int l = 0; l < j; ++l) {
            auto q = pair(r, k, l, p);
            offset += Acc(q.first) * q.second;
        }
        const auto u = pair(r, k, j, p);
        int a = routes.encode(i0, mid, layer, state);
        int b = routes.encode(i1, mid, layer + 1, state);
        if (layer == 2) {
            std::swap(a, b);
        }
        if (a >= u.first || b >= u.second) {
            throw std::logic_error("incorrect table entry");
        }
        return offset + Acc(a) * u.second + b;
    }

  public:
    Section(int k, const Permutations<M, Z, Y>& p, const L& tiles, Snapshot* source)
        : s_(k, p.direct), owner_(s_.n), matrix_(s_.orbits.size()), gram_(s_.orbits.size()),
          prefix_(s_.orbits.size()) {
        for (int r = 0; r < static_cast<int>(s_.orbits.size()); ++r) {
            const auto& g = s_.orbits[r];
            for (int t = 0; t < static_cast<int>(g.members.size()); ++t) {
                owner_[s_.idx[g.members[t].word]] = {r, t};
            }
        }
        if (source) {
            load(*source);
        } else {
            prepare(p, tiles);
        }
        build_prefix();
        squares_.resize(matrix_.size());
        for (std::size_t i = 0; i < matrix_.size(); ++i) {
            Acc acc = 0;
            for (int j = 0; j < s_.n; ++j) {
                auto v = static_cast<Acc>(count(static_cast<int>(i), j));
                acc += v * v;
                if (j % chunk == chunk - 1 || j + 1 == s_.n) {
                    squares_[i].push_back(acc);
                }
            }
        }
    }
    void save(std::string& dest) const {
        for (const auto& row : matrix_) {
            for (auto v : row) {
                Snapshot::write(dest, v);
            }
        }
        if constexpr (Y == 4) {
            for (const auto& row : gram_) {
                for (auto v : row) {
                    Snapshot::write(dest, v);
                }
            }
        }
    }
    Rank count() const { return (s_.k * 2 == L::sites ? 1 : 2) * half_; }
    template <class RNG = std::mt19937_64>
    State<M, Z, Y> decode(Rank rank, const Permutations<M, Z, Y>& p, const Routes<M, Z, Y>& routes,
                          RNG* stream = nullptr) const {
        if (rank >= count()) {
            throw std::out_of_range("rank out of section");
        }
        const bool flip = rank >= half_;
        if (flip) {
            rank -= half_;
        }
        int r =
            static_cast<int>(std::upper_bound(ends_.begin(), ends_.end(), rank) - ends_.begin());
        if (r) {
            rank -= ends_[r - 1];
        }
        const auto& group = prefix_[r];
        int move = static_cast<int>(rank / group.back());
        rank %= group.back();
        const auto& g = s_.orbits[r].members[move];
        State<M, Z, Y> result{};
        auto draw_pair = [&](int k, int side, Acc original) {
            if (stream && product_pair(r, k, g, flip, side, p, routes, result, *stream)) {
                return;
            }
            // Given r,k and the orbit move the original rank digits are
            // independent uniforms, independent of the auxiliary trials.
            decode_pair(r, k, g, flip, side, original, p, routes, result);
        };
        if constexpr (Y == 2) {
            draw_pair(s_.idx[s_.orbits[r].rep], 0, static_cast<Acc>(rank));
        } else {
            int bucket = static_cast<int>(std::upper_bound(group.begin(), group.end(), rank) -
                                          group.begin());
            if (bucket) {
                rank -= group[bucket - 1];
            }
            int k = bucket * chunk;
            for (; k < s_.n; ++k) {
                Acc v = gram_[r][k];
                Rank mass = Rank(v) * v;
                if (rank >= mass) {
                    rank -= mass;
                    continue;
                }
                draw_pair(k, 0, static_cast<Acc>(rank / v));
                // The second pair is traversed from the far end back to the first.
                draw_pair(k, 2, static_cast<Acc>(rank % v));
                break;
            }
            if (k == s_.n) {
                throw std::logic_error("empty bucket");
            }
        }
        return result;
    }
    Rank encode(const State<M, Z, Y>& state, const Permutations<M, Z, Y>& p,
                const Routes<M, Z, Y>& routes) const {
        const int i = state.masks[Y - 1][3];
        bool flip = weight(i) * 2 > L::sites;
        int pos = s_.idx[i ^ (flip ? L::rows - 1 : 0)];
        if (pos < 0) {
            throw std::invalid_argument("invalid vertical word");
        }
        const auto w = owner_[pos];
        const auto& t = image(w);
        int r = w.orbit;
        Rank total = (flip ? half_ : 0) + (r ? ends_[r - 1] : 0) + w.image * prefix_[r].back();
        int k = s_.idx[p.undo(0, t, state.masks[1][3], flip)];
        if (k < 0) {
            throw std::invalid_argument("unbalanced layer");
        }
        Acc a = encode_pair(r, k, t, flip, 0, p, routes, state);
        if constexpr (Y == 2) {
            return total + a;
        }
        Acc b = encode_pair(r, k, t, flip, 2, p, routes, state);
        if (k >= chunk) {
            total += prefix_[r][k / chunk - 1];
        }
        for (int l = k - k % chunk; l < k; ++l) {
            total += Rank(gram_[r][l]) * gram_[r][l];
        }
        return total + Rank(a) * gram_[r][k] + b;
    }
};

// The index owns only independent integer data. Concurrent const calls
// require a separate random generator per caller.
template <int M, int Z = M, int Y = M> class Index {
    using L = Layer<M, Z>;
    static_assert(Y == 2 || Y == 4, "two or four vertical layers");
    static constexpr std::uint32_t tag = 0x01484900u + (M == Z && Z == Y ? M : 16 * M + 4 * Z + Y);
    L cells_;
    Permutations<M, Z, Y> permutations_;
    Routes<M, Z, Y> routes_;
    std::vector<Section<M, Z, Y>> sections_;
    std::vector<Rank> starts_;
    Rank size_{};

  public:
    Index() : Index(nullptr) {}
    // Loading requires a trusted, authenticated snapshot of the same dimensions.
    explicit Index(Snapshot* source) : routes_(cells_) {
        if (source && source->take<std::uint32_t>() != (tag)) {
            throw std::invalid_argument("incompatible ice snapshot");
        }
        sections_.reserve(L::sites / 2 + 1);
        for (int k = 0; k <= L::sites / 2; ++k) {
            sections_.emplace_back(k, permutations_, cells_, source);
            starts_.push_back(size_);
            size_ += sections_.back().count();
        }
        if (source && !source->empty()) {
            throw std::invalid_argument("extra snapshot data");
        }
    }
    std::string snapshot() const {
        std::string out;
        Snapshot::write(out, std::uint32_t(tag));
        for (const auto& section : sections_) {
            section.save(out);
        }
        return out;
    }
    Rank size() const { return size_; }
    Rank equator() const { return sections_.back().count(); }
    State<M, Z, Y> unrank(Rank rank) const {
        if (rank >= size_) {
            throw std::out_of_range("rank must be below size()");
        }
        int k = static_cast<int>(std::upper_bound(starts_.begin(), starts_.end(), rank) -
                                 starts_.begin()) -
                1;
        return sections_[k].decode(rank - starts_[k], permutations_, routes_);
    }
    Rank rank(const State<M, Z, Y>& state) const {
        for (auto& masks : state.masks) {
            for (int w : masks) {
                if (w < 0 || w >= L::rows) {
                    throw std::invalid_argument("invalid layer bits");
                }
            }
        }
        int k = weight(state.masks[Y - 1][3]);
        k = std::min(k, L::sites - k);
        return starts_[k] + sections_[k].encode(state, permutations_, routes_);
    }
    template <class RNG>
    State<M, Z, Y> product_draw(RNG& rng, bool zero_only = false,
                                std::size_t max_tries = 10000) const {
        for (std::size_t i = 0; i < (zero_only ? max_tries : 1); ++i) {
            const Rank rank =
                zero_only ? starts_.back() + below(equator(), rng) : below(size_, rng);
            const int k = static_cast<int>(std::upper_bound(starts_.begin(), starts_.end(), rank) -
                                           starts_.begin()) -
                          1;
            auto state = sections_[k].decode(rank - starts_[k], permutations_, routes_, &rng);
            if (!zero_only || state.winding() == std::array<int, 3>{}) {
                return state;
            }
        }
        throw std::runtime_error("no zero-winding sample within attempt limit");
    }
    template <class RNG> State<M, Z, Y> sample(RNG& rng) const { return unrank(below(size_, rng)); }
    template <class RNG> State<M, Z, Y> zero(RNG& rng, std::size_t max_tries = 10000) const {
        for (std::size_t i = 0; i < max_tries; ++i) {
            auto state = unrank(starts_.back() + below(equator(), rng));
            auto w = state.winding();
            if (w[0] == 0 && w[1] == 0 && w[2] == 0) {
                return state;
            }
        }
        throw std::runtime_error("no zero-winding sample within attempt limit");
    }
};
} // namespace ice
