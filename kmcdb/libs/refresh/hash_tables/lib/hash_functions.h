#pragma once
#include <cstdint>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
#include <bit>

namespace refresh 
{
    namespace hash 
    {
        template <typename T>
        struct MurMur;

        // **********************************************************************************
        template <>
        struct MurMur<uint32_t>
        {
            std::size_t operator()(uint32_t h) const noexcept
            {
                h ^= h >> 16;
                h *= 0x85ebca6b;
                h ^= h >> 13;
                h *= 0xc2b2ae35;
                h ^= h >> 16;

                return static_cast<std::size_t>(h);
            }
        };

        // **********************************************************************************
        template <>
        struct MurMur<uint64_t>
        {
            std::size_t operator()(uint64_t h) const noexcept
            {
                h ^= h >> 33;
                h *= 0xff51afd7ed558ccdULL;
                h ^= h >> 33;
                h *= 0xc4ceb9fe1a85ec53ULL;
                h ^= h >> 33;

                return static_cast<std::size_t>(h);
            }
        };

        // **********************************************************************************
        template <typename T1, typename T2>
        struct MurMur<std::pair<T1, T2>>
        {
            std::size_t operator()(const std::pair<T1, T2>& x) const noexcept
            {
                size_t h1 = MurMur<T1>{}(x.first);
                size_t h2 = MurMur<T2>{}(x.second);

                return (h1 * static_cast<std::size_t>(0x87c37b91114253d5ULL)) ^ h2;
            }
        };

        // **********************************************************************************
        template <>
        struct MurMur<std::string_view>
        {
        private:
            static uint64_t load64(const char*& p)
            {
                uint64_t x = (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                x <<= 8; x += (uint64_t)(*p++);
                return x;
            }

        public:
            std::size_t operator()(const std::string_view& s) const
            {
                uint64_t h1 = 0;
                uint64_t h2 = 0;

                const uint64_t c1 = 0x87c37b91114253d5ULL;
                const uint64_t c2 = 0x4cf5ad432745937fULL;

                const char* data = s.data();

                for (std::size_t i = 0; i < s.size() / 16; i++)
                {
                    uint64_t k1 = load64(data);
                    uint64_t k2 = load64(data);

                    k1 *= c1; k1 = std::rotl<uint64_t>(k1, 31); k1 *= c2; h1 ^= k1;
                    h1 = std::rotl<uint64_t>(h1, 27); h1 += h2; h1 = h1 * 5 + 0x52dce729;

                    k2 *= c2; k2 = std::rotl<uint64_t>(k2, 33); k2 *= c1; h2 ^= k2;
                    h2 = std::rotl<uint64_t>(h2, 31); h2 += h1; h2 = h2 * 5 + 0x38495ab5;
                }

                std::size_t tail = s.size() % 16;
                uint64_t k1 = 0;
                uint64_t k2 = 0;

                switch (tail & 15)
                {
                case 15: k2 ^= ((uint64_t)data[14]) << 48; [[fallthrough]];
                case 14: k2 ^= ((uint64_t)data[13]) << 40; [[fallthrough]];
                case 13: k2 ^= ((uint64_t)data[12]) << 32; [[fallthrough]];
                case 12: k2 ^= ((uint64_t)data[11]) << 24; [[fallthrough]];
                case 11: k2 ^= ((uint64_t)data[10]) << 16; [[fallthrough]];
                case 10: k2 ^= ((uint64_t)data[9]) << 8; [[fallthrough]];
                case  9: k2 ^= ((uint64_t)data[8]) << 0;
                    k2 *= c2; k2 = std::rotl<uint64_t>(k2, 33); k2 *= c1; h2 ^= k2;
                    [[fallthrough]];
                case  8: k1 ^= ((uint64_t)data[7]) << 56; [[fallthrough]];
                case  7: k1 ^= ((uint64_t)data[6]) << 48; [[fallthrough]];
                case  6: k1 ^= ((uint64_t)data[5]) << 40; [[fallthrough]];
                case  5: k1 ^= ((uint64_t)data[4]) << 32; [[fallthrough]];
                case  4: k1 ^= ((uint64_t)data[3]) << 24; [[fallthrough]];
                case  3: k1 ^= ((uint64_t)data[2]) << 16; [[fallthrough]];
                case  2: k1 ^= ((uint64_t)data[1]) << 8; [[fallthrough]];
                case  1: k1 ^= ((uint64_t)data[0]) << 0;
                    k1 *= c1; k1 = std::rotl<uint64_t>(k1, 31); k1 *= c2; h1 ^= k1;
                }

                h1 ^= (uint64_t)s.size(); 
                h2 ^= (uint64_t)s.size();
                h1 += h2; 
                h2 += h1;
                h1 = (uint64_t) MurMur<uint64_t>{}(h1);
                h2 = (uint64_t) MurMur<uint64_t>{}(h2);
                h1 += h2; 
                h2 += h1;

                return std::size_t(h1 ^ h2);
            }
        };

        template <>
        struct MurMur<std::string>
        {
            std::size_t operator()(const std::string& s) const
            {
                return MurMur<std::string_view>{}(s);
            }
        };

        // **********************************************************************************
        //
        // **********************************************************************************

        template <typename T>
        struct MurMurSeeded;

        // **********************************************************************************
        template <>
        struct MurMurSeeded<uint32_t>
        {
            std::size_t operator()(uint32_t h) const noexcept
            {
                h ^= 0x85ebca6bUL; 
                h ^= h >> 16;
                h *= 0x85ebca6b;
                h ^= h >> 13;
                h *= 0xc2b2ae35;
                h ^= h >> 16;

                return std::size_t(h);
            }
        };

        // **********************************************************************************
        template <>
        struct MurMurSeeded<uint64_t>
        {
            std::size_t operator()(uint64_t h) const noexcept
            {
                h ^= 0x87c37b91114253d5ULL;
                h ^= h >> 33;
                h *= 0xff51afd7ed558ccdULL;
                h ^= h >> 33;
                h *= 0xc4ceb9fe1a85ec53ULL;
                h ^= h >> 33;

                return std::size_t(h);
            }
        };

        // **********************************************************************************
        template <typename T1, typename T2>
        struct MurMurSeeded<std::pair<T1, T2>>
        {
            std::size_t operator()(const std::pair<T1, T2>&x) const noexcept
            {
                size_t h1 = MurMurSeeded<T1>{}(x.first);
                size_t h2 = MurMurSeeded<T2>{}(x.second);

                return (h1 * std::size_t(0x87c37b91114253d5ULL)) ^ h2;
            }
        };

        // **********************************************************************************
        template <>
        struct MurMurSeeded<std::string>
        {
            std::size_t operator()(const std::string& s) const
            {
                return MurMur<std::string>{}(s);
            }
        };

        // **********************************************************************************
        template <>
        struct MurMurSeeded<std::string_view>
        {
            std::size_t operator()(const std::string_view& s) const
            {
                return MurMur<std::string_view>{}(s);
            }
        };

        // **********************************************************************************
        // 
        // **********************************************************************************
        template <typename T>
        struct MurMurSimplified;

        // **********************************************************************************
        template <>
        struct MurMurSimplified<uint32_t>
        {
            std::size_t operator()(uint32_t h) const noexcept
            {
                h ^= h >> 16;
                h *= 0x85ebca6b;
                h ^= h >> 13;

                return std::size_t(h);
            }
        };

        // **********************************************************************************
        template <>
        struct MurMurSimplified<uint64_t>
        {
            std::size_t operator()(uint64_t h) const noexcept
            {
                h ^= h >> 33;
                h *= 0xff51afd7ed558ccdULL;
                h ^= h >> 33;

                return std::size_t(h);
            }
        };

        // **********************************************************************************
        // MurmurHash3 x64 of a block of data (bytes; 64-bit words are read little-endian).
        //  - MurMurData128: 128 bits (h1, h2); below MURMUR_DATA128_LANED_MIN bytes it is exactly MurmurHash3_x64_128(data, len, seed)
        //  - MurMurData64: 64 bits, the body of MurmurHash3 x64 with the state h1 only (8-byte words), the tail and fmix64
        // Long data is hashed in MURMUR_DATA_LANES independent lanes (lane j: the blocks j, j + LANES, ..., each lane a MurmurHash3
        // state seeded with seed + j), then the lanes, the hash of the rest and the length are hashed together
        // **********************************************************************************
        constexpr std::size_t MURMUR_DATA_LANES = 8;
        constexpr std::size_t MURMUR_DATA128_LANED_MIN = 2 * MURMUR_DATA_LANES * 16;    // bytes
        constexpr std::size_t MURMUR_DATA64_LANED_MIN = 2 * MURMUR_DATA_LANES * 8;      // bytes

        namespace murmur_data_details
        {
            constexpr uint64_t c1 = 0x87c37b91114253d5ULL;
            constexpr uint64_t c2 = 0x4cf5ad432745937fULL;

            inline uint64_t load64le(const uint8_t* p)
            {
                uint64_t x = 0;
                for (int i = 7; i >= 0; --i)
                    x = (x << 8) | p[i];
                return x;
            }

            inline uint64_t fmix64(uint64_t h)
            {
                return (uint64_t)MurMur<uint64_t>{}(h);
            }

            // MurmurHash3_x64_128: the body over n_blocks blocks of 16 bytes (state h1, h2)
            inline void body128(const uint8_t* data, std::size_t n_blocks, std::size_t stride, uint64_t& h1, uint64_t& h2)
            {
                for (std::size_t i = 0; i < n_blocks; ++i, data += stride)
                {
                    uint64_t k1 = load64le(data);
                    uint64_t k2 = load64le(data + 8);

                    k1 *= c1; k1 = std::rotl<uint64_t>(k1, 31); k1 *= c2; h1 ^= k1;
                    h1 = std::rotl<uint64_t>(h1, 27); h1 += h2; h1 = h1 * 5 + 0x52dce729;

                    k2 *= c2; k2 = std::rotl<uint64_t>(k2, 33); k2 *= c1; h2 ^= k2;
                    h2 = std::rotl<uint64_t>(h2, 31); h2 += h1; h2 = h2 * 5 + 0x38495ab5;
                }
            }

            // MurmurHash3_x64_128: the tail (< 16 bytes) and the finalization
            inline std::pair<uint64_t, uint64_t> finish128(const uint8_t* tail, std::size_t len, uint64_t h1, uint64_t h2)
            {
                uint64_t k1 = 0;
                uint64_t k2 = 0;

                switch (len & 15)
                {
                case 15: k2 ^= ((uint64_t)tail[14]) << 48; [[fallthrough]];
                case 14: k2 ^= ((uint64_t)tail[13]) << 40; [[fallthrough]];
                case 13: k2 ^= ((uint64_t)tail[12]) << 32; [[fallthrough]];
                case 12: k2 ^= ((uint64_t)tail[11]) << 24; [[fallthrough]];
                case 11: k2 ^= ((uint64_t)tail[10]) << 16; [[fallthrough]];
                case 10: k2 ^= ((uint64_t)tail[9]) << 8; [[fallthrough]];
                case  9: k2 ^= ((uint64_t)tail[8]) << 0;
                    k2 *= c2; k2 = std::rotl<uint64_t>(k2, 33); k2 *= c1; h2 ^= k2;
                    [[fallthrough]];
                case  8: k1 ^= ((uint64_t)tail[7]) << 56; [[fallthrough]];
                case  7: k1 ^= ((uint64_t)tail[6]) << 48; [[fallthrough]];
                case  6: k1 ^= ((uint64_t)tail[5]) << 40; [[fallthrough]];
                case  5: k1 ^= ((uint64_t)tail[4]) << 32; [[fallthrough]];
                case  4: k1 ^= ((uint64_t)tail[3]) << 24; [[fallthrough]];
                case  3: k1 ^= ((uint64_t)tail[2]) << 16; [[fallthrough]];
                case  2: k1 ^= ((uint64_t)tail[1]) << 8; [[fallthrough]];
                case  1: k1 ^= ((uint64_t)tail[0]) << 0;
                    k1 *= c1; k1 = std::rotl<uint64_t>(k1, 31); k1 *= c2; h1 ^= k1;
                }

                h1 ^= (uint64_t)len;
                h2 ^= (uint64_t)len;
                h1 += h2;
                h2 += h1;
                h1 = fmix64(h1);
                h2 = fmix64(h2);
                h1 += h2;
                h2 += h1;

                return { h1, h2 };
            }

            // MurmurHash3_x64_128 (the reference function)
            inline std::pair<uint64_t, uint64_t> murmur3_128(const uint8_t* data, std::size_t len, uint64_t seed)
            {
                uint64_t h1 = seed, h2 = seed;
                body128(data, len / 16, 16, h1, h2);
                return finish128(data + len / 16 * 16, len, h1, h2);
            }

            // the h1-only body over n_words words of 8 bytes
            inline void body64(const uint8_t* data, std::size_t n_words, std::size_t stride, uint64_t& h)
            {
                for (std::size_t i = 0; i < n_words; ++i, data += stride)
                {
                    uint64_t k = load64le(data);
                    k *= c1; k = std::rotl<uint64_t>(k, 31); k *= c2; h ^= k;
                    h = std::rotl<uint64_t>(h, 27); h = h * 5 + 0x52dce729;
                }
            }

            inline uint64_t finish64(const uint8_t* tail, std::size_t len, uint64_t h)
            {
                uint64_t k = 0;
                for (std::size_t i = len & 7; i > 0; --i)
                    k = (k << 8) | tail[i - 1];
                if (len & 7)
                {
                    k *= c1; k = std::rotl<uint64_t>(k, 31); k *= c2; h ^= k;
                }
                h ^= (uint64_t)len;
                return fmix64(h);
            }

            inline uint64_t murmur3_64(const uint8_t* data, std::size_t len, uint64_t seed)
            {
                uint64_t h = seed;
                body64(data, len / 8, 8, h);
                return finish64(data + len / 8 * 8, len, h);
            }

            // the lanes (after their bodies) with the rest of the data hashed together (also used by the vectorized versions)
            inline std::pair<uint64_t, uint64_t> combine128(const uint64_t* lane_h1, const uint64_t* lane_h2, std::size_t n_rounds,
                const uint8_t* rest, std::size_t rest_len, std::size_t len, uint64_t seed)
            {
                uint64_t buf[2 * MURMUR_DATA_LANES + 3];
                for (std::size_t j = 0; j < MURMUR_DATA_LANES; ++j)
                {
                    auto [a, b] = finish128(nullptr, n_rounds * 16, lane_h1[j], lane_h2[j]);
                    buf[2 * j] = a;
                    buf[2 * j + 1] = b;
                }
                auto [r1, r2] = murmur3_128(rest, rest_len, seed);
                buf[2 * MURMUR_DATA_LANES] = r1;
                buf[2 * MURMUR_DATA_LANES + 1] = r2;
                buf[2 * MURMUR_DATA_LANES + 2] = (uint64_t)len;
                return murmur3_128(reinterpret_cast<const uint8_t*>(buf), sizeof(buf), seed);
            }

            inline uint64_t combine64(const uint64_t* lane_h, std::size_t n_rounds, const uint8_t* rest, std::size_t rest_len, std::size_t len, uint64_t seed)
            {
                uint64_t buf[MURMUR_DATA_LANES + 2];
                for (std::size_t j = 0; j < MURMUR_DATA_LANES; ++j)
                    buf[j] = finish64(nullptr, n_rounds * 8, lane_h[j]);
                buf[MURMUR_DATA_LANES] = murmur3_64(rest, rest_len, seed);
                buf[MURMUR_DATA_LANES + 1] = (uint64_t)len;
                return murmur3_64(reinterpret_cast<const uint8_t*>(buf), sizeof(buf), seed);
            }
        }

        // **********************************************************************************
        struct MurMurData128
        {
            std::pair<uint64_t, uint64_t> operator()(const void* data, std::size_t len, uint64_t seed = 0) const noexcept
            {
                using namespace murmur_data_details;
                const uint8_t* p = static_cast<const uint8_t*>(data);
                if (len < MURMUR_DATA128_LANED_MIN)
                    return murmur3_128(p, len, seed);

                constexpr std::size_t round_bytes = MURMUR_DATA_LANES * 16;
                const std::size_t n_rounds = len / round_bytes;
                uint64_t h1[MURMUR_DATA_LANES], h2[MURMUR_DATA_LANES];
                for (std::size_t j = 0; j < MURMUR_DATA_LANES; ++j)
                {
                    h1[j] = h2[j] = seed + j;
                    body128(p + 16 * j, n_rounds, round_bytes, h1[j], h2[j]);
                }
                return combine128(h1, h2, n_rounds, p + n_rounds * round_bytes, len - n_rounds * round_bytes, len, seed);
            }
        };

        // **********************************************************************************
        struct MurMurData64
        {
            uint64_t operator()(const void* data, std::size_t len, uint64_t seed = 0) const noexcept
            {
                using namespace murmur_data_details;
                const uint8_t* p = static_cast<const uint8_t*>(data);
                if (len < MURMUR_DATA64_LANED_MIN)
                    return murmur3_64(p, len, seed);

                constexpr std::size_t round_bytes = MURMUR_DATA_LANES * 8;
                const std::size_t n_rounds = len / round_bytes;
                uint64_t h[MURMUR_DATA_LANES];
                for (std::size_t j = 0; j < MURMUR_DATA_LANES; ++j)
                {
                    h[j] = seed + j;
                    body64(p + 8 * j, n_rounds, round_bytes, h[j]);
                }
                return combine64(h, n_rounds, p + n_rounds * round_bytes, len - n_rounds * round_bytes, len, seed);
            }
        };

    } // namespace hash
} // namespace refresh
