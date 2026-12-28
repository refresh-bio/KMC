#pragma once
// Wrappers of functions from <cstdio> that work the same way on all systems, also for files larger than 2 GB.

#include <cstdio>
#include <cstdint>
#include <cstddef>
#include <cstdlib>
#include <string>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#else
#include <sys/types.h>
#endif

namespace refresh
{
	namespace io
	{
		// *******************************************************************************************
		// Windows sometimes fails to open a file with the error "invalid parameter" (87) although all parameters are
		// correct, and the next attempt succeeds. It was seen a few times per million of opens, when many threads opened
		// a file written a moment before, also in a program that used only the Windows API.
		// open() opens the file, retry(result) tells if it failed in this way.
		template<typename OPEN, typename RETRY>
		auto open_with_retries(const OPEN& open, const RETRY& retry)
		{
			const int max_no_retries = 10;

			auto result = open();
			for (int i = 0; i < max_no_retries && retry(result); ++i)
				result = open();

			return result;
		}

		// *******************************************************************************************
		inline FILE* fopen(const std::string& file_name, const char* mode)
		{
#ifdef _WIN32
			return open_with_retries([&] { return std::fopen(file_name.c_str(), mode); },
				[](FILE* f) { return f == nullptr && _doserrno == 87; });		// ERROR_INVALID_PARAMETER
#else
			return std::fopen(file_name.c_str(), mode);
#endif
		}

		// *******************************************************************************************
		// Write in 2GB parts - due to MSVC bug when writing 4GB+ data at one call
		inline size_t fwrite(const void* buffer, size_t size, size_t count, FILE* stream)
		{
			const size_t part_size = 2ull << 30;

			size_t tot_written = 0;
			size_t to_write = size * count;
			if (to_write == 0)			// buffer may be null
				return 0;

			const char* ptr = static_cast<const char*>(buffer);

			while (true)
			{
				if (to_write <= part_size)
				{
					tot_written += std::fwrite(ptr, 1, to_write, stream);
					break;
				}

				tot_written += std::fwrite(ptr, 1, part_size, stream);
				to_write -= part_size;
				ptr += part_size;
			}

			return tot_written;
		}

		// *******************************************************************************************
		inline size_t fread(void* buffer, size_t size, size_t count, FILE* stream)
		{
			const size_t part_size = 2ull << 30;

			size_t tot_readed = 0;
			size_t to_read = size * count;
			if (to_read == 0)			// buffer may be null
				return 0;

			char* ptr = static_cast<char*>(buffer);

			while (true)
			{
				if (to_read <= part_size)
				{
					tot_readed += std::fread(ptr, 1, to_read, stream);
					break;
				}

				tot_readed += std::fread(ptr, 1, part_size, stream);
				to_read -= part_size;
				ptr += part_size;
			}

			return tot_readed;
		}

		// *******************************************************************************************
		inline int fseek(FILE* stream, long long offset, int origin)
		{
#ifdef _WIN32
			return _fseeki64(stream, offset, origin);
#else
			// Not std::fseek(), as long has 32 bits on some platforms, e.g., in WebAssembly
			const off_t off = static_cast<off_t>(offset);

			return off == offset ? ::fseeko(stream, off, origin) : -1;
#endif
		}

		// *******************************************************************************************
		inline long long ftell(std::FILE* stream)
		{
#ifdef _WIN32
			return _ftelli64(stream);
#else
			return ::ftello(stream);
#endif
		}
	}
}
