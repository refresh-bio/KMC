#pragma once
// Allocation of memory with a given alignment (std::aligned_alloc does not exist in MSVC).

#include <cstddef>
#include <cstdlib>

#if defined(_WIN32)
#include <malloc.h>
#endif

namespace refresh
{
	// alignment: a power of 2, at least sizeof(void*). Returns nullptr if there is not enough memory.
	// The memory must be released by aligned_free(), never by free() or delete
	inline void* aligned_malloc(size_t size, size_t alignment)
	{
#if defined(_WIN32)
		return ::_aligned_malloc(size, alignment);
#else
		void* p = nullptr;

		return ::posix_memalign(&p, alignment, size) == 0 ? p : nullptr;
#endif
	}

	// p can be nullptr
	inline void aligned_free(void* p)
	{
#if defined(_WIN32)
		::_aligned_free(p);
#else
		std::free(p);
#endif
	}
}
