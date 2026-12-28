#pragma once
#include <cstdint>
#include <type_traits>
#if defined(_MSC_VER)
#include <intrin.h>
#endif

namespace refresh
{
    namespace math
    {
        template <typename T>
		class fast_div_mod
        {
            static_assert(std::is_same_v<T, uint32_t> || std::is_same_v<T, uint64_t>,
                "FastMod: T must be uint32_t or uint64_t");

            static constexpr bool is32 = std::is_same_v<T, uint32_t>;

            uint64_t d;
            uint64_t m;     // 32 bit: floor((2^64-1)/d) + 1;  64 bit: floor((2^64-1)/d)

            static uint64_t mul_hi(uint64_t a, uint64_t b)
            {
#if defined(_MSC_VER)
                return __umulh(a, b);
#else
                return (uint64_t)(((unsigned __int128)a * b) >> 64);
#endif
            }

        public:
            explicit fast_div_mod(T d) : d(d), m(UINT64_MAX / d + (is32 ? 1 : 0)) {}   // d != 0

            T mod(T a) const
            {
                if constexpr (is32)
                    return (T)mul_hi(m * a, d);
                else
                {
                    uint64_t r = a - mul_hi(a, m) * d;      // 0 <= r < 2d
                    return r >= d ? r - d : r;
                }
            }

            T div(T a) const
            {
                if constexpr (is32)
                    return (T)mul_hi(m - 1, (uint64_t)a + 1);
                else
                {
                    uint64_t q = mul_hi(a, m);              // floor(a/d) or 1 less
                    return q + (a - q * d >= d);
                }
            }
        };
    }
}

