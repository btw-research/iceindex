#include "index.hpp"
#include <cstdint>
#include <exception>
#include <memory>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
namespace {
using Bytes = py::array_t<std::uint8_t, py::array::c_style>;
template <int M, int Z = M, int Y = M> struct Binding {
    static constexpr int bits = 4 * M * Z * Y;
    ice::Index<M, Z, Y> index;
    explicit Binding(ice::Snapshot* snapshot = nullptr) : index(snapshot) {}

    static void write(const ice::State<M, Z, Y>& s, std::uint8_t* dst) {
        for (auto row : s.masks) {
            for (int i = 0; i < M * Z; ++i) {
                for (int j = 0; j < 4; ++j) {
                    *dst++ = (row[j] >> i) & 1;
                }
            }
        }
    }
    static ice::State<M, Z, Y> read(const Bytes& input) {
        if (input.ndim() != 1 || input.shape(0) != bits) {
            throw std::invalid_argument("expected one state");
        }
        auto p = input.data();
        ice::State<M, Z, Y> state{};
        for (auto& layer : state.masks) {
            for (int i = 0; i < M * Z; ++i) {
                for (int j = 0; j < 4; ++j) {
                    if (*p > 1) {
                        throw std::invalid_argument("nonbinary direction");
                    }
                    layer[j] |= static_cast<int>(*p++) << i;
                }
            }
        }
        return state;
    }
    Bytes unrank(const std::string& value) const {
        auto rank = ice::number(value);
        Bytes out(bits);
        write(index.unrank(rank), out.mutable_data());
        return out;
    }
    std::string rank(const Bytes& data) const { return ice::decimal(index.rank(read(data))); }
    using Short = py::array_t<std::int16_t, py::array::c_style>;
    Short winding(const Bytes& data, const Short& bonds, bool verify) const {
        if (data.ndim() != 2 || data.shape(1) != bits || bonds.ndim() != 2 ||
            bonds.shape(0) != bits || bonds.shape(1) != 5) {
            throw std::invalid_argument("wrong data or bond shape");
        }
        // Fix a small copy before using any supplied endpoints as indices.
        std::array<std::array<int, 5>, bits> geometry{};
        for (int i = 0; i < bits; ++i) {
            for (int a = 0; a < 5; ++a) {
                int v = bonds.at(i, a);
                if (a < 2 ? (v < 0 || v >= bits / 2) : (v < -1 || v > 1)) {
                    throw std::invalid_argument("invalid bond data");
                }
                geometry[i][a] = v;
            }
        }
        const auto n = data.shape(0);
        Short result({n, py::ssize_t(3)});
        auto* output = result.mutable_data();
        const auto* input = data.data();
        int bad = 0;
        {
            py::gil_scoped_release unlock;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(| : bad) if (n > 1024)
#endif
            for (py::ssize_t r = 0; r < n; ++r) {
                auto* row = input + r * bits;
                int x = 0, y = 0, z = 0;
                std::array<int, bits / 2> counts{};
                for (int i = 0; i < bits; ++i) {
                    const auto& e = geometry[i];
                    int v = row[i];
                    bad |= v > 1;
                    int sign = 2 * v - 1;
                    if (verify) {
                        ++counts[e[v != 0]];
                    }
                    x += sign * e[2];
                    y += sign * e[3];
                    z += sign * e[4];
                }
                if (verify) {
                    for (int count : counts) {
                        bad |= count != 2;
                    }
                }
                output[3 * r] = static_cast<std::int16_t>(x);
                output[3 * r + 1] = static_cast<std::int16_t>(y);
                output[3 * r + 2] = static_cast<std::int16_t>(z);
            }
        }
        if (bad) {
            throw std::invalid_argument(
                "nonbinary directions or not all sites have two incoming bonds");
        }
        return result;
    }
    Bytes draw(py::ssize_t n, std::uint64_t seed, bool zero, std::size_t limit,
               bool product) const {
        if (n < 0 || n > (std::numeric_limits<py::ssize_t>::max)() / bits) {
            throw std::invalid_argument("invalid batch size");
        }
        Bytes dest({n, py::ssize_t(bits)});
        auto* begin = dest.mutable_data();
        {
            py::gil_scoped_release unlock;
            // Draw rank values in the original order for the full ensemble.
            // Conditional draws use one independent stream per fixed block.
            // Scheduling cannot change which state goes to which output slot.
            constexpr py::ssize_t block = 64;
            const auto chunks = (n + block - 1) / block;
            std::mt19937_64 rng(seed);
            std::vector<ice::Rank> ranks;
            std::vector<std::uint64_t> seeds;
            if (zero || product) {
                seeds.resize(chunks);
                for (auto& v : seeds) {
                    v = rng();
                }
            } else {
                ranks.resize(n);
                for (auto& v : ranks) {
                    v = ice::below(index.size(), rng);
                }
            }
            std::vector<std::exception_ptr> errors(chunks);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if (chunks >= 4)
#endif
            for (py::ssize_t i = 0; i < chunks; ++i) {
                try {
                    const auto end = std::min(n, (i + 1) * block);
                    if (zero || product) {
                        std::mt19937_64 stream(seeds[i]);
                        for (auto r = i * block; r < end; ++r) {
                            const auto state = product ? index.product_draw(stream, zero, limit)
                                                       : index.zero(stream, limit);
                            write(state, begin + r * bits);
                        }
                    } else {
                        for (auto r = i * block; r < end; ++r) {
                            write(index.unrank(ranks[r]), begin + r * bits);
                        }
                    }
                } catch (...) {
                    errors[i] = std::current_exception();
                }
            }
            for (const auto& e : errors) {
                if (e) {
                    std::rethrow_exception(e);
                }
            }
        }
        return dest;
    }
};

template <int M, int Z = M, int Y = M> void bind(py::module_& m, const char* name) {
    using B = Binding<M, Z, Y>;
    py::class_<B>(m, name)
        .def(py::init([]() {
            py::gil_scoped_release unlock;
            return std::make_unique<B>();
        }))
        .def(py::init([](const py::bytes& blob) {
            const auto data = static_cast<std::string_view>(blob);
            py::gil_scoped_release unlock;
            ice::Snapshot snapshot(data);
            return std::make_unique<B>(&snapshot);
        }))
        .def("snapshot", [](const B& b) { return py::bytes(b.index.snapshot()); })
        .def_property_readonly("size", [](const B& b) { return ice::decimal(b.index.size()); })
        .def("rank", &B::rank, py::arg("bits").noconvert())
        .def("unrank", &B::unrank)
        .def("winding", &B::winding, py::arg("data").noconvert(), py::arg("bonds").noconvert(),
             py::arg("verify"))
        .def("draw", &B::draw, py::arg("n"), py::arg("seed"), py::arg("zero"), py::arg("limit"),
             py::arg("product") = false);
}
} // namespace

void bind_split(py::module_& m);

PYBIND11_MODULE(_native, m) {
    bind_split(m);
    m.doc() = "Exact finite ice Ih indices and ordered seed replay.";
    bind<2>(m, "Small");
    bind<4>(m, "Large");
}
