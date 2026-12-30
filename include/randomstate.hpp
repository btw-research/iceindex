#pragma once
#include <cstdint>
#include <numpy/random/bitgen.h>
#include <pybind11/pybind11.h>
#include <stdexcept>

namespace ice::python {
// NumPy RandomState.randint on these small positive intervals uses rejection
// from low-order bits. Do not prefetch past the end of this proposal.
class Draw {
    bitgen_t* gen_;

  public:
    explicit Draw(const pybind11::capsule& obj)
        : gen_(static_cast<bitgen_t*>(PyCapsule_GetPointer(obj.ptr(), "BitGenerator"))) {
        if (!gen_) {
            throw pybind11::error_already_set();
        }
    }
    std::uint32_t operator()(std::uint32_t stop) const {
        if (stop < 2) {
            throw std::invalid_argument("invalid random range");
        }
        std::uint32_t mask = stop - 1;
        mask |= mask >> 1;
        mask |= mask >> 2;
        mask |= mask >> 4;
        mask |= mask >> 8;
        mask |= mask >> 16;
        for (;;) {
            auto v = gen_->next_uint32(gen_->state) & mask;
            if (v < stop) {
                return v;
            }
        }
    }
};
} // namespace ice::python
