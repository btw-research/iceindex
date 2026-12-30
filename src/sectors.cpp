// Exact numbers of labelled ice-rule states at each integer winding vector.
// Compare all small entries against tests/oracle.py by sorting the output rows.
#include "layer.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace ice {
using Count = boost::multiprecision::int128_t;
using Clock = std::chrono::steady_clock;
constexpr int base = 65, center = 16 * base + 32, box = 2 * center + 1;

struct Term {
    std::uint16_t index = 0, coefficient = 0;
};
struct Column {
    // Each term represents an integral jump pair. The support is very small
    // because all differences with the same endpoints have even winding.
    int size = 0;
    std::array<Term, 25> items{};
    void add(int h, int z) {
        if (h < 0 || h > 16 || z < -16 || z > 16) {
            throw std::logic_error("jump outside box");
        }
        const int key = h * base + z + 16;
        for (int i = 0; i < size; ++i) {
            if (items[i].index == key) {
                if (items[i].coefficient == 65535) {
                    throw std::overflow_error("coefficient");
                }
                ++items[i].coefficient;
                return;
            }
        }
        if (size == 25) {
            throw std::overflow_error("column support");
        }
        items[size++] = {static_cast<std::uint16_t>(key), 1};
    }
};

struct PolyRow {
    std::vector<int> start;
    std::vector<Term> terms;
    int largest = 0;
    template <int M, int Z = M, int Y = M>
    void build(const Layer<M, Z>& layer, const Sector<M, Z>& s, int in) {
        std::vector<Column> cols(s.n);
        layer.visit(in, [&](int j, int x, int z) {
            int n = x + Layer<M, Z>::sites + s.k;
            if (n % 3 || s.idx[j] < 0) {
                throw std::logic_error("inconsistent degree");
            }
            cols[s.idx[j]].add(n / 3, z);
        });
        start.clear();
        terms.clear();
        start.reserve(s.n + 1);
        terms.reserve(s.n * 5);
        for (auto& c : cols) {
            start.push_back(static_cast<int>(terms.size()));
            int n = 0;
            for (int i = 0; i < c.size; ++i) {
                terms.push_back(c.items[i]);
                n += c.items[i].coefficient;
            }
            largest = std::max(largest, n);
        }
        start.push_back(static_cast<int>(terms.size()));
    }
    template <int M, int Z = M, int Y = M>
    void transform(const PolyRow& src, const Sector<M, Z>& s, const Symmetries<M, Z>& sym,
                   const Image& g) {
        const auto& p = sym.perm[1][g.sym];
        start.resize(s.n + 1);
        terms.clear();
        terms.reserve(src.terms.size());
        std::vector<int> inverse(s.n);
        for (int i = 0; i < s.n; ++i) {
            int j = s.idx[p[s.words[i]] ^ (g.complement ? Layer<M, Z>::rows - 1 : 0)];
            inverse[j] = i;
        }
        for (int i = 0; i < s.n; ++i) {
            int j = inverse[i];
            start[i] = static_cast<int>(terms.size());
            for (int k = src.start[j]; k < src.start[j + 1]; ++k) {
                Term t = src.terms[k];
                int h = t.index / base, z = (t.index % base) - 16;
                if (g.complement) {
                    h = Layer<M, Z>::sites - h;
                    z = -z;
                }
                if (g.sym & 1) {
                    z = -z;
                }
                t.index = static_cast<std::uint16_t>(h * base + z + 16);
                terms.push_back(t);
            }
        }
        start[s.n] = static_cast<int>(terms.size());
    }
};

struct Grid {
    static constexpr int pitch = 33;
    std::array<Count, pitch * pitch> values{};
    void add(int x, int z, const Count& c) {
        if (x < -16 || x > 16 || z < -16 || z > 16) {
            throw std::logic_error("unsupported winding");
        }
        values[(x + 16) * pitch + z + 16] += c;
    }
    Count at(int x, int z) const { return values[(x + 16) * pitch + z + 16]; }
    void include(const Grid& g, int normal, int mirror) {
        for (int x = -16; x <= 16; ++x) {
            for (int z = -16; z <= 16; ++z) {
                auto w = g.at(x, z);
                if (w) {
                    add(x, z, w * normal);
                    add(x, -z, w * mirror);
                }
            }
        }
    }
    void validate(int xmax, int zmax) const {
        for (int x = -16; x <= 16; ++x) {
            for (int z = -16; z <= 16; ++z) {
                const auto w = at(x, z);
                if (!w) {
                    continue;
                }
                if (x % 2 || z % 2 || std::abs(x) > xmax || std::abs(z) > zmax || w != at(-x, z) ||
                    w != at(x, -z)) {
                    throw std::logic_error("winding symmetry violated");
                }
            }
        }
    }
};

// H encodes the number of inter-row edges selected in a layer.
// The correlation indices are differences of H and of the signed side jumps.
// Intermediate differences are allowed to represent nonintegral cell winding.
template <int M, int Z = M, int Y = M>
void multiply(Grid& dest, const PolyRow& a, const PolyRow& b, int factor) {
    std::array<std::uint32_t, box> hist{};
    const auto* l = a.terms.data();
    const auto* r = b.terms.data();
    for (std::size_t col = 0; col + 1 < a.start.size(); ++col) {
        const int begin = b.start[col], end = b.start[col + 1];
        for (int i = a.start[col]; i < a.start[col + 1]; ++i) {
            int offset = center + l[i].index;
            std::uint32_t value = l[i].coefficient;
            for (int j = begin; j < end; ++j) {
                hist[offset - r[j].index] += value * r[j].coefficient;
            }
        }
    }
    struct Item {
        int h, z;
        std::uint32_t value;
    };
    std::array<Item, box> src;
    int len = 0;
    for (int i = 0; i < box; ++i) {
        if (hist[i]) {
            src[len++] = {i / base - 16, i % base - 32, hist[i]};
        }
    }
    if (!len) {
        return;
    }
    for (int i = 0; i < len; ++i) {
        if constexpr (Y == 2) {
            if ((2 * src[i].h) % M || src[i].z % Z) {
                throw std::logic_error("half winding");
            }
            dest.add(2 * src[i].h / M, src[i].z / Z, Count(src[i].value) * factor);
        } else {
            if ((src[i].h - src[0].h) % M || (src[i].z - src[0].z) % (2 * Z)) {
                throw std::logic_error("residue mismatch");
            }
            dest.add(0, 0, Count(src[i].value) * src[i].value * factor);
            for (int j = 0; j < i; ++j) {
                int x = 2 * (src[i].h - src[j].h) / M, z = (src[i].z - src[j].z) / Z;
                auto n = Count(src[i].value) * src[j].value * factor;
                dest.add(x, z, n);
                dest.add(-x, -z, n);
            }
        }
    }
}

template <int M, int Z = M, int Y = M>
Grid solve(const Layer<M, Z>& tiles, const Symmetries<M, Z>& sym, int k, bool full) {
    Sector<M, Z> s(k, sym);
    int n = static_cast<int>(s.orbits.size()), largest = 0;
    std::vector<PolyRow> basis(n);
    std::size_t mass = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) reduction(max : largest) reduction(+ : mass)
#endif
    for (int i = 0; i < n; ++i) {
        basis[i].build(tiles, s, s.orbits[i].rep);
        largest = std::max(largest, basis[i].largest);
        mass += basis[i].terms.size();
    }
    if (std::uint64_t(largest) * largest * s.n > std::numeric_limits<std::uint32_t>::max()) {
        throw std::overflow_error("Gram coefficient");
    }
    std::cerr << "k=" << k << " words=" << s.n << " rows=" << n << " maximum=" << largest
              << " average terms=" << double(mass) / s.n / n << std::endl;
    Grid result{};
    // In each pair, one row is a representative and the other varies over
    // an entire orbit. A swapped pair gives the same autocorrelation.
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        Grid local{};
        PolyRow other;
        std::vector<Grid> sums(n);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int j = n - 1; j >= 0; --j) {
            if constexpr (Y == 2) {
                multiply<M, Z, Y>(sums[j], basis[j], basis[j], 1);
            } else {
                for (const auto& g : s.orbits[j].members) {
                    other.transform(basis[j], s, sym, g);
                    for (int i = 0; i < (full ? n : j + 1); ++i) {
                        multiply<M, Z, Y>(sums[i], basis[i], other, full || i == j ? 1 : 2);
                    }
                }
            }
        }
        for (int i = 0; i < n; ++i) {
            int normal = 0, mirror = 0;
            for (const auto& g : s.orbits[i].members) {
                if (g.sym & 1) {
                    ++mirror;
                } else {
                    ++normal;
                }
            }
            local.include(sums[i], normal, mirror);
        }
#ifdef _OPENMP
#pragma omp critical
#endif
        result.include(local, 1, 0);
    }
    result.validate(Y * Z, Y * M);
    return result;
}

template <int M, int Z = M, int Y = M> void collect(int first, int last, bool full) {
    constexpr int sites = Layer<M, Z>::sites;
    Layer<M, Z> tiles;
    Symmetries<M, Z> sym;
    if (last < 0) {
        last = sites / 2;
    }
    if (first < 0 || first > last || last > sites / 2) {
        throw std::invalid_argument("sector range");
    }
    std::cout << "x,y,z,states\n";
    for (int k = first; k <= last; ++k) {
        auto tic = Clock::now();
        auto hist = solve<M, Z, Y>(tiles, sym, k, full);
        int y = 2 * k - sites;
        Count total = 0;
        for (int x = -16; x <= 16; ++x) {
            for (int z = -16; z <= 16; ++z) {
                auto value = hist.at(x, z);
                if (!value) {
                    continue;
                }
                total += value;
                std::cout << x << ',' << y << ',' << z << ',' << value << '\n';
                if (y) {
                    std::cout << -x << ',' << -y << ',' << -z << ',' << value << '\n';
                }
            }
        }
        std::cout.flush();
        std::cerr << "sum=" << total
                  << " seconds=" << std::chrono::duration<double>(Clock::now() - tic).count()
                  << std::endl;
    }
}
} // namespace ice

namespace {
int decimal_argument(const std::string& value) {
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos) {
        throw std::invalid_argument("expected a nonnegative decimal integer");
    }
    return std::stoi(value);
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2 && argc != 4 && argc != 5) {
        throw std::invalid_argument("ice-sectors REPLICATION [FIRST LAST [full]]");
    }
    const int r = decimal_argument(argv[1]);
    const int lo = argc == 2 ? 0 : decimal_argument(argv[2]);
    const int hi = argc == 2 ? -1 : decimal_argument(argv[3]);
    bool full = argc == 5 && std::string(argv[4]) == "full";
    if (argc == 5 && !full) {
        throw std::invalid_argument("unexpected option");
    }
    if (r == 1) {
        ice::collect<2>(lo, hi, full);
    } else if (r == 2) {
        ice::collect<4>(lo, hi, full);
    } else {
        throw std::invalid_argument("expected replication 1 or 2");
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
