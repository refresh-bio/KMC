#pragma once
// Portable software prefetch: MSVC x86-64 / x86: _mm_prefetch, MSVC ARM64: __prefetch, GCC / Clang: __builtin_prefetch,
// otherwise none. A prefetch is only a hint: it never changes results.
#if defined(_MSC_VER) && !defined(__clang__)
#if defined(_M_X64) || defined(_M_IX86)
#include <xmmintrin.h>
#elif defined(_M_ARM64)
#include <intrin.h>
#endif
#endif

namespace refresh
{
	// Prefetch for reading into all cache levels (_MM_HINT_T0)
	inline void prefetch_t0(const void* p)
	{
#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_X64) || defined(_M_IX86))
		_mm_prefetch(static_cast<const char*>(p), _MM_HINT_T0);
#elif defined(_MSC_VER) && !defined(__clang__) && defined(_M_ARM64)
		__prefetch(p);
#elif defined(__GNUC__) || defined(__clang__)
		__builtin_prefetch(p, 0, 3);
#else
		(void)p;
#endif
	}

	// Prefetch for writing into all cache levels (MSVC: as prefetch_t0)
	inline void prefetch_w(const void* p)
	{
#if defined(__GNUC__) || defined(__clang__)
		__builtin_prefetch(p, 1, 3);
#else
		prefetch_t0(p);
#endif
	}
}
