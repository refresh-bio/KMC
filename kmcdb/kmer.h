#ifndef KMER_H_
#define KMER_H_

#ifdef _WIN32
#define KMCDB_KMER_FORCE_INLINE __forceinline
#else
#define KMCDB_KMER_FORCE_INLINE inline __attribute__((always_inline))
#endif

#ifdef _WIN32
#define KMCDB_KMER_BSWAP64(x) _byteswap_uint64(x)
#else
#define KMCDB_KMER_BSWAP64(x) __builtin_bswap64(x)
#endif

#ifdef _WIN32
#define KMCDB_KMER_EXPECT(x, y)	(x)
#else
#define KMCDB_KMER_EXPECT(x, y)	(__builtin_expect(x, y))
#endif

#include <string>
#include <random>
#include <ostream>
#include <cstdint>
#include <cassert>
#ifdef __aarch64__
#include <arm_neon.h>
#else
#include <emmintrin.h>
#endif
#include <refresh/conversions/lib/conversions.h>
#include <refresh/hash_tables/lib/hash_functions.h>

#ifdef _WIN32
#include <malloc.h>
#else
#include <alloca.h>
#endif

//INFO: regarding data organization
// * most significant symbol of a k-mer is also most significant two bits in CKmer<SIZE> representation
// * data[SIZE - 1] is most significant uint64_t of k-mer

namespace kmcdb
{
	KMCDB_KMER_FORCE_INLINE uint32_t get_rev_compl_shift(uint32_t len)
	{
		return (len + 31) / 32 * 32 - len;
	}

	//instead of x << 2*p there is (x<<p) << p, because
	//for p=32 we would have x << 64 which is UB
	KMCDB_KMER_FORCE_INLINE uint64_t shl_2p(uint64_t x, uint64_t p) {
		return (x << p) << p;
	}
	//instead of x >> 2*p there is (x>>p) >> p, because
	//for p=32 we would have x >> 64 which is UB
	KMCDB_KMER_FORCE_INLINE uint64_t shr_2p(uint64_t x, uint64_t p) {
		return (x >> p) >> p;
	}

	//mkokot_TODO: not tested just moved from GetRevCompl when I was cleaning template parameter for alignment
	KMCDB_KMER_FORCE_INLINE uint64_t get_rev_compl_from_right_aligned_short_kmer(uint64_t kmer, const uint32_t shift)
	{
		constexpr uint64_t mask4 = 0b0000111100001111000011110000111100001111000011110000111100001111ull;
		constexpr uint64_t mask2 = 0b0011001100110011001100110011001100110011001100110011001100110011ull;

		const uint64_t sf4 = ((kmer & mask4) << 4) + ((kmer >> 4) & mask4);
		const uint64_t sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);

		return shr_2p((~KMCDB_KMER_BSWAP64(sf2)), shift);
	}

	KMCDB_KMER_FORCE_INLINE uint64_t rev_compl_word(uint64_t x)
	{
		constexpr uint64_t mask4 = 0x0F0F0F0F0F0F0F0Full;
		constexpr uint64_t mask2 = 0x3333333333333333ull;

		x = ((x & mask4) << 4) + ((x >> 4) & mask4);
		x = ((x & mask2) << 2) + ((x >> 2) & mask2);

		return ~KMCDB_KMER_BSWAP64(x);
	}

#ifdef __aarch64__
	using rc_vec_t = uint64x2_t;

	KMCDB_KMER_FORCE_INLINE rc_vec_t rc_load(const uint64_t* p) { return vld1q_u64(p); }
	KMCDB_KMER_FORCE_INLINE void rc_store(uint64_t* p, rc_vec_t v) { vst1q_u64(p, v); }

	// [a, b] -> [rc(b), rc(a)]
	KMCDB_KMER_FORCE_INLINE rc_vec_t rev_compl_2words(rc_vec_t v)
	{
		const uint8x16_t m4 = vdupq_n_u8(0x0F);
		const uint8x16_t m2 = vdupq_n_u8(0x33);

		uint8x16_t b = vreinterpretq_u8_u64(v);
		b = vorrq_u8(vshlq_n_u8(vandq_u8(b, m4), 4), vandq_u8(vshrq_n_u8(b, 4), m4));
		b = vorrq_u8(vshlq_n_u8(vandq_u8(b, m2), 2), vandq_u8(vshrq_n_u8(b, 2), m2));
		b = vmvnq_u8(vrev64q_u8(b));				// bswap each lane, complement

		rc_vec_t r = vreinterpretq_u64_u8(b);
		return vextq_u64(r, r, 1);					// swap lanes
	}

	// lanes: (hi << 2*shift) | (lo >> 2*(32 - shift)); the right shift is split
	// in two so it never reaches 64
	KMCDB_KMER_FORCE_INLINE rc_vec_t rc_shl_pair(rc_vec_t hi, rc_vec_t lo, uint32_t shift)
	{
		const int64x2_t l = vdupq_n_s64(2 * (int64_t)shift);
		const int64x2_t r = vdupq_n_s64(-(int64_t)(32 - shift));

		return vorrq_u64(vshlq_u64(hi, l), vshlq_u64(vshlq_u64(lo, r), r));
	}
#else
	using rc_vec_t = __m128i;

	KMCDB_KMER_FORCE_INLINE rc_vec_t rc_load(const uint64_t* p) { return _mm_loadu_si128((const __m128i*)p); }
	KMCDB_KMER_FORCE_INLINE void rc_store(uint64_t* p, rc_vec_t v) { _mm_storeu_si128((__m128i*)p, v); }

	// [a, b] -> [rc(b), rc(a)]
	KMCDB_KMER_FORCE_INLINE rc_vec_t rev_compl_2words(rc_vec_t v)
	{
		const __m128i m4 = _mm_set1_epi8(0x0F);
		const __m128i m2 = _mm_set1_epi8(0x33);

		v = _mm_or_si128(_mm_slli_epi64(_mm_and_si128(v, m4), 4), _mm_and_si128(_mm_srli_epi64(v, 4), m4));
		v = _mm_or_si128(_mm_slli_epi64(_mm_and_si128(v, m2), 2), _mm_and_si128(_mm_srli_epi64(v, 2), m2));

		// Reversing all 16 bytes = bswap of each lane + swap of lanes
#ifdef KMCDB_RC_HAVE_SSSE3
		v = _mm_shuffle_epi8(v, _mm_set_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15));
#else
		v = _mm_or_si128(_mm_slli_epi16(v, 8), _mm_srli_epi16(v, 8));		// bytes within 16-bit words
		v = _mm_shufflehi_epi16(_mm_shufflelo_epi16(v, 0x1B), 0x1B);		// 16-bit words within lanes
		v = _mm_shuffle_epi32(v, 0x4E);										// lanes
#endif
		return _mm_xor_si128(v, _mm_set1_epi32(-1));
	}

	// lanes: (hi << 2*shift) | (lo >> 2*(32 - shift)); SSE yields 0 for counts >= 64
	KMCDB_KMER_FORCE_INLINE rc_vec_t rc_shl_pair(rc_vec_t hi, rc_vec_t lo, uint32_t shift)
	{
		return _mm_or_si128(_mm_sll_epi64(hi, _mm_cvtsi32_si128(2 * shift)),
			_mm_srl_epi64(lo, _mm_cvtsi32_si128(64 - 2 * shift)));
	}
#endif

	KMCDB_KMER_FORCE_INLINE void GetRevComplInPlace(uint64_t* data, const size_t size_in_words, const uint32_t shift)
	{
		assert(size_in_words > 0);
		assert(shift < 32);

		// 1. Reverse word order + rev-compl each word: 2-word blocks from both ends
		size_t i = 0;
		size_t j = size_in_words;

		for (; i + 4 <= j; i += 2, j -= 2)
		{
			rc_vec_t front = rc_load(data + i);
			rc_vec_t back = rc_load(data + j - 2);

			rc_store(data + i, rev_compl_2words(back));
			rc_store(data + j - 2, rev_compl_2words(front));
		}

		if (j - i >= 2)						// 2 or 3 words left in the middle
		{
			uint64_t a = rev_compl_word(data[i]);
			data[i] = rev_compl_word(data[j - 1]);
			data[j - 1] = a;
			++i;
			--j;
		}

		if (j - i == 1)
			data[i] = rev_compl_word(data[i]);

		// 2. SHL(shift), top-down so that data[k - 1] is still unmodified when read
		if (shift == 0)
			return;

		size_t k = size_in_words;			// words [k, size_in_words) are done

		for (; k >= 3; k -= 2)				// pair [k - 2, k - 1] needs data[k - 3]
			rc_store(data + k - 2, rc_shl_pair(rc_load(data + k - 2), rc_load(data + k - 3), shift));

		for (; k >= 2; --k)
			data[k - 1] = shl_2p(data[k - 1], shift) + shr_2p(data[k - 2], 32 - shift);

		data[0] = shl_2p(data[0], shift);
	}

// *************************************************************************
// CKmer class for k > 32 with classic kmer counting
template<unsigned SIZE> struct CKmer {
	uint64_t data[SIZE];

	static uint32_t KMER_SIZE;

	KMCDB_KMER_FORCE_INLINE void set(const CKmer<SIZE>& x);

	template<unsigned KXMER_SIZE>
	KMCDB_KMER_FORCE_INLINE void from_kxmer(const CKmer<KXMER_SIZE>& x, uint32_t shift, const CKmer<SIZE>& _mask);

	KMCDB_KMER_FORCE_INLINE void mask(const CKmer<SIZE>& x);
	KMCDB_KMER_FORCE_INLINE void set_2bits(const uint64_t x, const uint32_t p);
	KMCDB_KMER_FORCE_INLINE uint8_t get_2bits(const uint32_t p) const;
	KMCDB_KMER_FORCE_INLINE uint8_t get_byte(const uint32_t p) const;
	KMCDB_KMER_FORCE_INLINE void set_byte(const uint32_t p, uint8_t x);
	KMCDB_KMER_FORCE_INLINE void set_bits(const uint32_t p, const uint32_t n, uint64_t x);

	KMCDB_KMER_FORCE_INLINE void SHR(const uint32_t p);
	KMCDB_KMER_FORCE_INLINE void SHL(const uint32_t p);

	// *** SD
	KMCDB_KMER_FORCE_INLINE void clear_2bits(const uint32_t p);
	KMCDB_KMER_FORCE_INLINE void SHL_insert_2bits(const uint64_t x);
	KMCDB_KMER_FORCE_INLINE uint64_t get_word(const uint32_t p) const;
	// ***

	KMCDB_KMER_FORCE_INLINE uint64_t extract_prefix(const uint32_t p) const; //for left aligned k-mers, requires: p > 0 && p < 32

	KMCDB_KMER_FORCE_INLINE uint64_t extract_prefix_and_SHL(const uint32_t p); //for left aligned k-mers, requires: p > 0 && p < 32

	KMCDB_KMER_FORCE_INLINE void set_n_1(const uint32_t n);

	//before calling this method prefix must be not set (zeroed, i.e. just AAA...), likely by calling SHR first
	KMCDB_KMER_FORCE_INLINE void set_prefix(uint64_t prefix, const uint32_t len_in_symb);

	void store(uint8_t*& buffer, uint64_t k) const;

	void load(const uint8_t*& buffer, uint64_t k);

	KMCDB_KMER_FORCE_INLINE bool operator==(const CKmer<SIZE>& x) const;
	KMCDB_KMER_FORCE_INLINE bool operator<(const CKmer<SIZE>& x) const;
	KMCDB_KMER_FORCE_INLINE bool operator<=(const CKmer<SIZE>& x) const;
	KMCDB_KMER_FORCE_INLINE bool operator>(const CKmer<SIZE>& x) const;

	KMCDB_KMER_FORCE_INLINE void clear(void);

	KMCDB_KMER_FORCE_INLINE char get_symbol(int p) const;

	KMCDB_KMER_FORCE_INLINE void fill_T();

	KMCDB_KMER_FORCE_INLINE void random_init(uint32_t pos, uint64_t value);
	
	KMCDB_KMER_FORCE_INLINE void to_string(uint64_t kmer_len, char* out, char term = '\0') const;

	KMCDB_KMER_FORCE_INLINE std::string to_string(uint64_t kmer_len) const;

	KMCDB_KMER_FORCE_INLINE void from_string(const std::string& str);

	//similar to substring
	//n must be <= 32
	//p = 0 takes the least significant symbols of k-mer
	//p is in symbols (p = 1 means skip two least significant bits)
	KMCDB_KMER_FORCE_INLINE uint64_t subkmer(uint64_t n, uint64_t p) const;
	
	KMCDB_KMER_FORCE_INLINE std::size_t hash() const;

	KMCDB_KMER_FORCE_INLINE CKmer<SIZE> GetRevCompl(const uint32_t shift) const;

	KMCDB_KMER_FORCE_INLINE bool IsDirectLessEq(const uint32_t shift) const;

	template<unsigned DATA_SIZE>
	KMCDB_KMER_FORCE_INLINE bool IsRevCompSymmetric(const uint32_t shift) const;

	KMCDB_KMER_FORCE_INLINE void Print(uint32_t kmer_len, std::ostream& oss) const;

	KMCDB_KMER_FORCE_INLINE void GetBitsRepr(std::ostream& oss) const;

	KMCDB_KMER_FORCE_INLINE uint64_t& operator[](int idx);
	KMCDB_KMER_FORCE_INLINE const uint64_t& operator[](int idx) const;
};

template <unsigned SIZE> uint32_t CKmer<SIZE>::KMER_SIZE = SIZE;

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::set(const CKmer<SIZE>& x)
{
	for (uint32_t i = 0; i < SIZE; ++i)
		data[i] = x.data[i];
}

// *********************************************************************
template<unsigned SIZE>
template<unsigned KXMER_SIZE>
KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::from_kxmer(const CKmer<KXMER_SIZE>& x, uint32_t shift, const CKmer<SIZE>& _mask)
{
	static_assert(SIZE == KXMER_SIZE || KXMER_SIZE == SIZE + 1);
	constexpr unsigned DIFF = KXMER_SIZE - SIZE;

	for (uint32_t i = SIZE - 1; i > 1; --i)
		data[i] = shl_2p(x.data[i + DIFF], shift) + shr_2p(x.data[i - 1 + DIFF], 32 - shift);

	data[1] = (shl_2p(x.data[1 + DIFF], shift) + shr_2p(x.data[DIFF], 32 - shift)) & _mask.data[1];

	if constexpr (DIFF == 0)
		data[0] = shl_2p(x.data[0], shift) & _mask.data[0];
	else
		data[0] = (shl_2p(x.data[1], shift) + shr_2p(x.data[0], 32 - shift)) & _mask.data[0];
}


// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::mask(const CKmer<SIZE>& x)
{
	for (uint32_t i = 0; i < SIZE; ++i)
		data[i] &= x.data[i];
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::set_2bits(const uint64_t x, const uint32_t p)
{
	data[p >> 6] += x << (p & 63);
}

template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint8_t CKmer<SIZE>::get_2bits(const uint32_t p) const
{
	return (data[p >> 6] >> (p & 63)) & 3;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint64_t CKmer<SIZE>::get_word(const uint32_t p) const
{
	assert(p < SIZE);

	return data[p];
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::SHR(const uint32_t p)
{
	uint64_t xd[SIZE - 1];

	for (uint32_t i = 1; i < SIZE; ++i)
		xd[i - 1] = shl_2p(data[i], 32 - p);

	for (uint32_t i = 0; i < SIZE - 1; ++i)
		data[i] = shr_2p(data[i], p) + xd[i];

	data[SIZE - 1] = shr_2p(data[SIZE - 1], p);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::SHL(const uint32_t p)
{
	uint64_t xd[SIZE - 1];

	for (auto i = 0; i < static_cast<int>(SIZE) - 1; ++i)
		xd[i] = shr_2p(data[i], 32 - p);

	for (auto i = static_cast<int>(SIZE) - 1; i > 0; --i)
		data[i] = shl_2p(data[i], p) + xd[i - 1];

	data[0] = shl_2p(data[0], p);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::SHL_insert_2bits(const uint64_t x)
{
	for (uint32_t i = SIZE - 1; i > 0; --i)
	{
		data[i] <<= 2;
		data[i] += data[i - 1] >> (64 - 2);
	}

	data[0] <<= 2;
	data[0] += x;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::clear_2bits(const uint32_t p)
{
	data[p >> 6] &= ~(3ull << (p & 63));
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint8_t CKmer<SIZE>::get_byte(const uint32_t p) const
{
	return (data[p >> 3] >> ((p << 3) & 63)) & 0xFF;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::set_byte(const uint32_t p, uint8_t x)
{
	data[p >> 3] += ((uint64_t)x) << ((p & 7) << 3);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::set_bits(const uint32_t p, const uint32_t n, uint64_t x)
{
	data[p >> 6] += x << (p & 63);
	if ((p >> 6) != ((p + n - 1) >> 6))
		data[(p >> 6) + 1] += x >> (64 - (p & 63));
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE bool CKmer<SIZE>::operator==(const CKmer<SIZE>& x) const {
	for (uint32_t i = 0; i < SIZE; ++i)
		if (data[i] != x.data[i])
			return false;

	return true;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE bool CKmer<SIZE>::operator<(const CKmer<SIZE>& x) const {
	for (int32_t i = SIZE - 1; i >= 0; --i)
		if (KMCDB_KMER_EXPECT(data[i] != x.data[i], 1))
			return data[i] < x.data[i];

	return false;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE bool CKmer<SIZE>::operator<=(const CKmer<SIZE>& x) const {
	return !(*this > x);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE bool CKmer<SIZE>::operator>(const CKmer<SIZE> &x) const {

	for (int32_t i = SIZE-1; i >= 0; --i)
		if (KMCDB_KMER_EXPECT(data[i] != x.data[i], 1))
			return data[i] > x.data[i];

	return false;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::clear(void)
{
	for (uint32_t i = 0; i < SIZE; ++i)
		data[i] = 0;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint64_t CKmer<SIZE>::extract_prefix(const uint32_t p) const
{
	//mkokot_TODO: no ale co jesli jest tak, ze prefiks jest czesciowo na najstarszym slowie, a czesciowo na mlodszym?!
	//ahh no przeciez skoro to jest wyrownane i tak do najstarszego to on sie zawsze musi tutaj znalexc, uf, ok
	return data[SIZE - 1] >> (64 - 2 * p);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint64_t CKmer<SIZE>::extract_prefix_and_SHL(const uint32_t p)
{
	uint64_t prefix = extract_prefix(p);
	SHL(p);
	return prefix;
}

// *********************************************************************
template<unsigned SIZE>
KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::set_n_1(const uint32_t n)
{
	//the n most significant bits set (n <= 64 * SIZE): n / 64 full words from the top, then r = n % 64 top bits of the
	//next word

	assert(n <= 64 * SIZE);

	clear();//mkokot_TODO: is clear really needed?
	for (uint32_t i = 0; i < (n >> 6); ++i)
		data[SIZE - 1 - i] = ~((uint64_t)0);

	uint32_t r = n & 63;

	if (r)
		data[SIZE - 1 - (n >> 6)] = ((1ull << r) - 1) << (64 - r);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::set_prefix(uint64_t prefix, const uint32_t len_in_symb)
{
	data[SIZE - 1] += prefix << (64 - 2 * len_in_symb);
	//uint32_t p = n >> 6; // / 64;
	//uint32_t r = n & 63;	// % 64;
	//
	//if (p == SIZE - 1)
	//	data[p] += prefix << r;
	//else
	//{
	//	data[p + 1] += prefix >> (64 - r);
	//	data[p] += prefix << r;
	//}
}

// *********************************************************************
template<unsigned SIZE> void CKmer<SIZE>::store(uint8_t*& buffer, uint64_t k) const
{
	//first make a copy to work on, after changing the representation the copy will not be needed
	//CKmer<SIZE> copy = *this;

	//this could be precomputed
	//if k % 32 != 0 we need to shl first
	//if (k & 31)
	//	copy.SHL(32 - (k & 31)); //align toward most significant
	//if ((k + 31) / 32 != SIZE) //if we store prefix a suffix separately we may pass k that is lower than it may seem from SIZE
	//{
	//	//mkokot_TODO: this is quite ugly, but lets make if work first
	//	copy.SHL(16);
	//	copy.SHL(16);
	//}

	uint32_t bytes = static_cast<uint32_t>((k + 3) / 4);

	for (uint32_t pos = 0 ; pos < bytes ; ++pos)
		//*buffer++ = copy.get_byte(SIZE * 8 - 1 - pos);
		*buffer++ = get_byte(SIZE * 8 - 1 - pos);
}


template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::load(const uint8_t*& buffer, uint64_t k)
{
	//mkokot_TODO: is clear needed, probably yes
	clear();

	uint32_t bytes = static_cast<uint32_t>((k + 3) / 4);

	for (uint32_t pos = 0 ; pos < bytes ; ++pos)
		set_byte(SIZE * 8 - 1 - pos, *buffer++);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE char CKmer<SIZE>::get_symbol(int p) const
{
	uint32_t x = (data[p >> 5] >> (2 * (p & 31))) & 0x03;

	switch (x)
	{
		case 0: return 'A';
		case 1: return 'C';
		case 2: return 'G';
		default: return 'T';
	}
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::fill_T()
{
	for (uint32_t i = 0; i < SIZE; ++i)
		data[i] = ~0ull;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::random_init(uint32_t pos, uint64_t value)
{
	data[pos] = value;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE CKmer<SIZE> CKmer<SIZE>::GetRevCompl(const uint32_t shift) const
{
	CKmer<SIZE> res;

	const uint64_t mask4 = 0b0000111100001111000011110000111100001111000011110000111100001111ull;
	const uint64_t mask2 = 0b0011001100110011001100110011001100110011001100110011001100110011ull;
#ifdef __aarch64__
	const uint64x2_t v_mask4 = vdupq_n_u64(mask4);
	const uint64x2_t v_mask2 = vdupq_n_u64(mask2);
	const uint64x2_t v_mask_xor = vdupq_n_u64(~0ULL);

	for (auto i = 0; i + 1 < static_cast<int>(SIZE); i += 2)
	{
		uint64x2_t d = vcombine_u64(vcreate_u64(KMCDB_KMER_BSWAP64(data[i + 1])), vcreate_u64(KMCDB_KMER_BSWAP64(data[i])));
		uint64x2_t sf4 = vaddq_u64(vshlq_n_u64(vandq_u64(d, v_mask4), 4), vandq_u64(vshrq_n_u64(d, 4), v_mask4));
		uint64x2_t sf2 = vaddq_u64(vshlq_n_u64(vandq_u64(sf4, v_mask2), 2), vandq_u64(vshrq_n_u64(sf4, 2), v_mask2));

		sf2 = veorq_u64(sf2, v_mask_xor);

		vst1q_u64(res.data + SIZE - 2 - i, sf2);
	}
#else
	const __m128i v_mask4 = _mm_set1_epi64x(mask4);
	const __m128i v_mask2 = _mm_set1_epi64x(mask2);
	const __m128i v_mask_xor = _mm_set1_epi64x(-1);

	for (auto i = 0; i + 1 < static_cast<int>(SIZE); i += 2)
	{
		__m128i d = _mm_set_epi64x(KMCDB_KMER_BSWAP64(data[i]), KMCDB_KMER_BSWAP64(data[i + 1]));
		__m128i sf4 = _mm_add_epi64(_mm_slli_epi64(_mm_and_si128(d, v_mask4), 4), _mm_and_si128(_mm_srli_epi64(d, 4), v_mask4));
		__m128i sf2 = _mm_add_epi64(_mm_slli_epi64(_mm_and_si128(sf4, v_mask2), 2), _mm_and_si128(_mm_srli_epi64(sf4, 2), v_mask2));

		sf2 = _mm_xor_si128(sf2, v_mask_xor);

		_mm_storeu_si128((__m128i*) (res.data + SIZE - 2 - i), sf2);
	}
#endif

	if constexpr (SIZE % 2 == 1)
	{
		uint64_t sf4 = ((data[SIZE - 1] & mask4) << 4) + ((data[SIZE - 1] >> 4) & mask4);
		uint64_t sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);

		res.data[0] = ~KMCDB_KMER_BSWAP64(sf2);
	}

	res.SHL(shift);

	return res;
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::to_string(uint64_t kmer_len, char* out, char term) const
{
	//auto pos = static_cast<uint32_t>(2 * kmer_len - 2);
	//for (uint32_t i = 0; i < kmer_len; ++i, pos -= 2)
	//	out[i] = "ACGT"[get_2bits(pos)];
	refresh::kmer_to_pchar((uint64_t*)data, out, kmer_len, true, term);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE std::string CKmer<SIZE>::to_string(uint64_t kmer_len) const
{
	//std::string res(kmer_len, ' ');
	//to_string(kmer_len, res.data());
	//return res;
	return refresh::kmer_to_string((uint64_t*)data, kmer_len, true);
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::from_string(const std::string& str)
{
	//mkokot_TODO: should probably be optimized
	clear();
	if (str.empty())
		return;

	//auto pos = static_cast<uint32_t>(2 * str.length() - 2);
	auto pos = SIZE * 64 - 2;
	for (uint32_t i = 0; i < str.length(); ++i, pos -= 2)
	{
		switch (str[i])
		{
		case 'A': set_2bits(0, pos); break;
		case 'C': set_2bits(1, pos); break;
		case 'G': set_2bits(2, pos); break;
		case 'T': set_2bits(3, pos); break;
		}
	}
}


// *********************************************************************
template<unsigned SIZE>
KMCDB_KMER_FORCE_INLINE bool CKmer<SIZE>::IsDirectLessEq(const uint32_t shift) const
{
	const uint64_t mask4 = 0b0000111100001111000011110000111100001111000011110000111100001111ull;
	const uint64_t mask2 = 0b0011001100110011001100110011001100110011001100110011001100110011ull;

	const auto l_shift = 32 - shift;

	uint64_t sf4;
	uint64_t sf2;

	sf4 = ((data[0] & mask4) << 4) + ((data[0] >> 4) & mask4);
	sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);

	uint64_t res = shl_2p(~KMCDB_KMER_BSWAP64(sf2), shift);

	for (uint32_t i = 1; i < SIZE ; ++i)
	{
		sf4 = ((data[i] & mask4) << 4) + ((data[i] >> 4) & mask4);
		sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);
		uint64_t x = ~KMCDB_KMER_BSWAP64(sf2);

		res += shr_2p(x, l_shift);

		if (res != data[SIZE - i])
			return data[SIZE - i] < res;

		res = shl_2p(x, shift);
	}
	return data[0] <= res;

}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint64_t CKmer<SIZE>::subkmer(uint64_t n, uint64_t p) const
{
	assert(n >= 1 && n <= 32);
	assert(p + n <= SIZE * 32);
	const uint64_t L = 32ull * SIZE - p - n;        // lowest symbol slot of the window
	uint64_t result = data[L >> 5] >> ((2 * L) & 63);
	if ((L >> 5) != ((L + n - 1) >> 5))
		result += data[(L >> 5) + 1] << (64 - ((2 * L) & 63));
	result <<= 64 - 2 * n;                           // top-align (was: &= ((1<<n)<<n)-1)
	return result;

	//assert(n + p <= SIZE * 32);

	//uint64_t result = data[p >> 5] >> ((2 * p) & 63);

	//if ((p >> 5) != ((p + n - 1) >> 5))
	//	result += data[(p >> 5) + 1] << (64 - ((2 * p) & 63));

	//result &= ((1ull << n) << n) - 1ull;

	//return result;
}

// *********************************************************************
template<unsigned SIZE>
KMCDB_KMER_FORCE_INLINE std::size_t CKmer<SIZE>::hash() const {
	//std::size_t res = std::hash<uint64_t>()(data[0]);
	std::size_t res = refresh::hash::MurMurSeeded<uint64_t>{}(data[0]);
	for (size_t i = 1; i < SIZE; ++i) {
		//res ^= std::hash<uint64_t>()(data[i]) << i;
		res ^= refresh::hash::MurMurSeeded<uint64_t>{}(data[i]) << i;
	}
	return res;
}

// *********************************************************************
template<unsigned SIZE>
template<unsigned DATA_SIZE>
KMCDB_KMER_FORCE_INLINE bool CKmer<SIZE>::IsRevCompSymmetric(const uint32_t shift) const
{
	static_assert(DATA_SIZE == SIZE || DATA_SIZE + 1 == SIZE);

	const uint64_t mask4 = 0b0000111100001111000011110000111100001111000011110000111100001111ull;
	const uint64_t mask2 = 0b0011001100110011001100110011001100110011001100110011001100110011ull;

	const auto l_shift = 32 - shift;

	uint64_t sf4;
	uint64_t sf2;

	//mkokot_TODO: to be tested!
	constexpr unsigned DIFF = SIZE - DATA_SIZE; //0 or 1
	sf4 = ((data[DIFF] & mask4) << 4) + ((data[DIFF] >> 4) & mask4);
	sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);

	uint64_t res = shl_2p(~KMCDB_KMER_BSWAP64(sf2), shift);

	for (uint32_t i = 1 + DIFF; i < ((SIZE + 1) / 2) + 1; ++i)
	{
		sf4 = ((data[i] & mask4) << 4) + ((data[i] >> 4) & mask4);
		sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);
		uint64_t x = ~KMCDB_KMER_BSWAP64(sf2);

		res += shr_2p(x, l_shift);

		if (res != data[SIZE - i])
			return false;

		res = shl_2p(x, shift);
	}

	return true;
}

// *********************************************************************
template<unsigned SIZE>
KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::Print(uint32_t kmer_len, std::ostream& oss) const
{
	auto p = SIZE * 64 - 2;
	for (uint32_t i = 0; i < kmer_len; ++i) {
		oss << "ACGT"[get_2bits(p)];
		p -= 2;
	}
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE void CKmer<SIZE>::GetBitsRepr(std::ostream& oss) const {
	for (int i = SIZE - 1; i >= 0; --i) {
		//oss << i << ": ";
		for (int p = 63; p >= 0; --p)
			oss << "01"[(data[i] >> p) & 1];

		oss << " ";
	}
	oss << "\n";
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE uint64_t& CKmer<SIZE>::operator[](int idx)
{
	return data[idx];
}

// *********************************************************************
template<unsigned SIZE> KMCDB_KMER_FORCE_INLINE const uint64_t& CKmer<SIZE>::operator[](int idx) const
{
	return data[idx];
}

// *********************************************************************
// *********************************************************************
// *********************************************************************
// *********************************************************************
// CKmer class for k <= 32 with classic kmer counting
template<> struct CKmer<1> {
	uint64_t data;

	static uint32_t KMER_SIZE;

	KMCDB_KMER_FORCE_INLINE void set(const CKmer<1>& x);
	template<unsigned KXMER_SIZE>
	KMCDB_KMER_FORCE_INLINE void from_kxmer(const CKmer<KXMER_SIZE>& x, uint32_t shift, const CKmer<1>& _mask);

	KMCDB_KMER_FORCE_INLINE void mask(const CKmer<1>& x);
	KMCDB_KMER_FORCE_INLINE void set_2bits(const uint64_t x, const uint32_t p);
	KMCDB_KMER_FORCE_INLINE uint8_t get_2bits(const uint32_t p) const;
	KMCDB_KMER_FORCE_INLINE uint8_t get_byte(const uint32_t p) const;
	KMCDB_KMER_FORCE_INLINE void set_byte(const uint32_t p, uint8_t x);
	KMCDB_KMER_FORCE_INLINE void set_bits(const uint32_t p, const uint32_t n, uint64_t x);

	KMCDB_KMER_FORCE_INLINE void SHR(const uint32_t p);
	KMCDB_KMER_FORCE_INLINE void SHL(const uint32_t p);

	// *** SD
	KMCDB_KMER_FORCE_INLINE void clear_2bits(const uint32_t p);
	KMCDB_KMER_FORCE_INLINE void SHL_insert_2bits(const uint64_t x);
	KMCDB_KMER_FORCE_INLINE uint64_t get_word(const uint32_t p) const;
	//	KMCDB_KMER_FORCE_INLINE void SHR_insert_2bits(const uint64_t x, const uint32_t p);
	// ***

	KMCDB_KMER_FORCE_INLINE uint64_t extract_prefix(const uint32_t p) const;  //for left aligned k-mers, requires: p > 0 && p < 32

	KMCDB_KMER_FORCE_INLINE uint64_t extract_prefix_and_SHL(const uint32_t p);  //for left aligned k-mers, requires: p > 0 && p < 32

	KMCDB_KMER_FORCE_INLINE void set_n_1(const uint32_t n);

	//before calling this method prefix must be not set (zeroed, i.e. just AAA...), likely by calling SHR first
	KMCDB_KMER_FORCE_INLINE void set_prefix(uint64_t prefix, const uint32_t len_in_symb);

	//maybe its not the best way to pass k here, but compute what is needed outsize and use, like the number of bytes, etc.
	KMCDB_KMER_FORCE_INLINE void store(uint8_t*& buffer, uint64_t k) const;

	KMCDB_KMER_FORCE_INLINE void load(const uint8_t*& buffer, uint64_t k);

	KMCDB_KMER_FORCE_INLINE bool operator==(const CKmer<1>& x) const;
	KMCDB_KMER_FORCE_INLINE bool operator<(const CKmer<1>& x) const;
	KMCDB_KMER_FORCE_INLINE bool operator<=(const CKmer<1>& x) const;
	KMCDB_KMER_FORCE_INLINE bool operator>(const CKmer<1>& x) const;

	KMCDB_KMER_FORCE_INLINE void clear(void);

	KMCDB_KMER_FORCE_INLINE char get_symbol(int p) const;

	KMCDB_KMER_FORCE_INLINE void fill_T();

	KMCDB_KMER_FORCE_INLINE void random_init(uint32_t pos, uint64_t value);

	KMCDB_KMER_FORCE_INLINE void to_string(uint64_t kmer_len, char* out, char term = '\0') const;

	KMCDB_KMER_FORCE_INLINE std::string to_string(uint64_t kmer_len) const;

	KMCDB_KMER_FORCE_INLINE void from_string(const std::string& str);

	//similar to substring
	//n must be <= 32
	//p = 0 takes the least significant symbols of k-mer
	//p is in symbols (p = 1 means skip two least significant bits)
	KMCDB_KMER_FORCE_INLINE uint64_t subkmer(uint64_t n, uint64_t p) const;

	KMCDB_KMER_FORCE_INLINE std::size_t hash() const;

	KMCDB_KMER_FORCE_INLINE CKmer<1> GetRevCompl(const uint32_t shift) const;

	KMCDB_KMER_FORCE_INLINE bool IsDirectLessEq(const uint32_t shift) const;

	template<unsigned DATA_SIZE>
	KMCDB_KMER_FORCE_INLINE bool IsRevCompSymmetric(const uint32_t shift) const;

	KMCDB_KMER_FORCE_INLINE void Print(uint32_t kmer_len, std::ostream& oss) const;

	KMCDB_KMER_FORCE_INLINE void GetBitsRepr(std::ostream& oss) const;

	KMCDB_KMER_FORCE_INLINE uint64_t& operator[](int idx);

	KMCDB_KMER_FORCE_INLINE const uint64_t& operator[](int idx) const;
};

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::mask(const CKmer<1>& x)
{
	data &= x.data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::set(const CKmer<1>& x)
{
	data = x.data;
}

// *********************************************************************
template<unsigned KXMER_SIZE>
KMCDB_KMER_FORCE_INLINE void CKmer<1>::from_kxmer(const CKmer<KXMER_SIZE>& x, uint32_t shift, const CKmer<1>& _mask)
{
	static_assert(KXMER_SIZE == 1 || KXMER_SIZE == 2);
	if constexpr (KXMER_SIZE == 1)
	{
		data = (x.data << (2 * shift)) & _mask.data;
	}
	else
	{
		data = (shl_2p(x.data[1], shift) + shr_2p(x.data[0], 32 - shift)) & _mask.data;
	}
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::set_2bits(const uint64_t x, const uint32_t p)
{
	data += x << p;
}
// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint8_t CKmer<1>::get_2bits(const uint32_t p) const
{
	return (data >> p) & 3;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::SHR(const uint32_t p)
{
	data = shr_2p(data, p);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::SHL(const uint32_t p)
{
	data = shl_2p(data, p);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::SHL_insert_2bits(const uint64_t x)
{
	data = (data << 2) + x;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint64_t CKmer<1>::get_word(const uint32_t p) const
{
	assert(p == 0);

	return data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::clear_2bits(const uint32_t p)
{
	data &= ~(3ull << p);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint8_t CKmer<1>::get_byte(const uint32_t p) const
{
	return (data >> (p << 3)) & 0xFF;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::set_byte(const uint32_t p, uint8_t x)
{
	data += ((uint64_t)x) << (p << 3);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::set_bits(const uint32_t p, const uint32_t /*n*/, uint64_t x)
{
	data += x << p;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE bool CKmer<1>::operator==(const CKmer<1>& x) const {
	return data == x.data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE bool CKmer<1>::operator<(const CKmer<1>& x) const {
	return data < x.data;
}
// *********************************************************************
KMCDB_KMER_FORCE_INLINE bool CKmer<1>::operator<=(const CKmer<1>& x) const {
	return data <= x.data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE bool CKmer<1>::operator>(const CKmer<1> &x) const{
	return data > x.data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::clear(void)
{
	data = 0ull;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint64_t CKmer<1>::extract_prefix(const uint32_t p) const
{
	return data >> (64 - 2 * p);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint64_t CKmer<1>::extract_prefix_and_SHL(const uint32_t p)
{
	uint64_t prefix = extract_prefix(p);
	SHL(p);
	return prefix;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::set_n_1(const uint32_t n)
{
	if (n == 64)
		data = ~(0ull);
	else
		data = ((1ull << n) - 1) << (64 - n);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::set_prefix(uint64_t prefix, const uint32_t len_in_symb)
{
	data += prefix << (64 - 2 * len_in_symb);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::store(uint8_t*& buffer, uint64_t k) const
{
	uint32_t bytes = static_cast<uint32_t>((k + 3) / 4);

	for (uint32_t pos = 0 ; pos < bytes ; ++pos)
		*buffer++ = get_byte(7 - pos);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::load(const uint8_t*& buffer, uint64_t k)
{
	//mkokot_TODO: is clear needed, probably yes
	clear();

	uint32_t bytes = static_cast<uint32_t>((k + 3) / 4);

	for (uint32_t pos = 0 ; pos < bytes ; ++pos)
		set_byte(7 - pos, *buffer++);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE char CKmer<1>::get_symbol(int p) const
{
	uint32_t x = (data >> (2 * p)) & 0x03;

	switch (x)
	{
	case 0: return 'A';
	case 1: return 'C';
	case 2: return 'G';
	default: return 'T';
	}
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::fill_T()
{
	data = ~0ull;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::random_init(uint32_t /*pos*/, uint64_t value)
{
	data = value;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::to_string(uint64_t kmer_len, char* out, char term) const
{
	//auto pos = static_cast<uint32_t>(2 * kmer_len - 2);
	//for (uint32_t i = 0; i < kmer_len; ++i, pos -= 2)
	//	out[i] = "ACGT"[get_2bits(pos)];
	refresh::kmer_to_pchar(data, out, kmer_len, true, term);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE std::string CKmer<1>::to_string(uint64_t kmer_len) const
{
	//std::string res(kmer_len, ' ');
	//to_string(kmer_len, res.data());
	//return res;
	return refresh::kmer_to_string(data, kmer_len, true);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::from_string(const std::string& str)
{
	//mkokot_TODO: should probably be optimized
	clear();
	if (str.empty())
		return;

	//auto pos = static_cast<uint32_t>(2 * str.length() - 2);
	auto pos = 62;
	for (uint32_t i = 0; i < str.length(); ++i, pos -= 2)
	{
		switch (str[i])
		{
		case 'A': set_2bits(0, pos); break;
		case 'C': set_2bits(1, pos); break;
		case 'G': set_2bits(2, pos); break;
		case 'T': set_2bits(3, pos); break;
		}
	}
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint64_t CKmer<1>::subkmer(uint64_t n, uint64_t p) const
{
	assert(n >= 1 && n <= 32);
	assert(p + n <= 32);
	return (data << (2ull * p)) & ~((1ull << (64 - 2 * n)) - 1ull);
	//return (data >> (2ull * p)) & (((1ull << n) << n) - 1ull);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE std::size_t CKmer<1>::hash() const {
	//return std::hash<uint64_t>()(data);
	return refresh::hash::MurMurSeeded<uint64_t>{}(data);
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE CKmer<1> CKmer<1>::GetRevCompl(const uint32_t shift) const
{
	CKmer<1> res;

	const uint64_t mask4 = 0b0000111100001111000011110000111100001111000011110000111100001111ull;
	const uint64_t mask2 = 0b0011001100110011001100110011001100110011001100110011001100110011ull;

	uint64_t sf4 = ((data & mask4) << 4) + ((data >> 4) & mask4);
	uint64_t sf2 = ((sf4 & mask2) << 2) + ((sf4 >> 2) & mask2);

	res.data = shl_2p((~KMCDB_KMER_BSWAP64(sf2)), shift);

	return res;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE bool CKmer<1>::IsDirectLessEq(const uint32_t shift) const
{
	CKmer<1> res = GetRevCompl(shift);

	return data <= res.data;
}

// *********************************************************************
template<unsigned DATA_SIZE>
KMCDB_KMER_FORCE_INLINE bool CKmer<1>::IsRevCompSymmetric(const uint32_t shift) const
{
	auto res = GetRevCompl(shift);

	return data == res.data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::Print(uint32_t kmer_len, std::ostream& oss) const
{
	auto p = 62;
	for (uint32_t i = 0; i < kmer_len; ++i) {
		oss << "ACGT"[get_2bits(p)];
		p -= 2;
	}
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE void CKmer<1>::GetBitsRepr(std::ostream& oss) const {
	//oss <<  "0: ";
	for (int p = 63; p >= 0; --p)
		oss << "01"[(data >> p) & 1];
	oss << "\n";
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE uint64_t& CKmer<1>::operator[](int idx)
{
	(void)idx;
	assert(idx == 0);
	return data;
}

// *********************************************************************
KMCDB_KMER_FORCE_INLINE const uint64_t& CKmer<1>::operator[](int idx) const
{
	(void)idx;
	assert(idx == 0);
	return data;
}

template<unsigned SIZE>
struct KmerHash {
	std::size_t operator()(const CKmer<SIZE>& k) const
	{
		return k.hash();
	}
};


}

#endif
