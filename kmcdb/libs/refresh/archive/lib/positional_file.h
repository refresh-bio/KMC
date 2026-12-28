#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX		// no min and max macros
#endif
#include <windows.h>
#else
#include <cerrno>
#include <fcntl.h>
#include <unistd.h>
#include <sys/types.h>
#endif

#include "io_utils.h"

namespace refresh
{
	namespace io
	{
#ifdef _WIN32
		// *******************************************************************************************
		// CreateFileA() with retries, see open_with_retries()
		inline HANDLE create_file(const std::string& file_name, const DWORD access, const DWORD share_mode, const DWORD disposition, const DWORD flags)
		{
			return open_with_retries([&] { return CreateFileA(file_name.c_str(), access, share_mode, NULL, disposition, flags, NULL); },
				[](HANDLE handle) { return handle == INVALID_HANDLE_VALUE && GetLastError() == ERROR_INVALID_PARAMETER; });
		}
#endif

		// *******************************************************************************************
		// Reads of a file from a given position. There is no current position, so read_at() may be called from many
		// threads at once, and it does not disturb other users of the same file.
		// *******************************************************************************************
		class positional_file
		{
		public:
#ifdef _WIN32
			// The handle must be opened with FILE_FLAG_OVERLAPPED: without it Windows makes the reads of a handle one
			// after another (and moves its file pointer)
			using handle_t = HANDLE;
#else
			using handle_t = int;
#endif

		private:
#ifdef _WIN32
			handle_t handle = INVALID_HANDLE_VALUE;
#else
			handle_t handle = -1;
#endif
			bool owned = false;

		public:
			// *******************************************************************************************
			positional_file() = default;
			positional_file(const positional_file&) = delete;
			positional_file& operator=(const positional_file&) = delete;

			// *******************************************************************************************
			~positional_file()
			{
				close();
			}

			// *******************************************************************************************
			bool opened() const
			{
#ifdef _WIN32
				return handle != INVALID_HANDLE_VALUE;
#else
				return handle >= 0;
#endif
			}

			// *******************************************************************************************
			// Opens the file with a handle of its own
			bool open(const std::string& file_name)
			{
				close();

#ifdef _WIN32
				handle = create_file(file_name, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
					OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL | FILE_FLAG_OVERLAPPED);
#else
				handle = ::open(file_name.c_str(), O_RDONLY);
#endif
				owned = opened();

				return owned;
			}

			// *******************************************************************************************
			// Uses a handle opened (and later closed) by someone else
			void attach(const handle_t _handle)
			{
				close();

				handle = _handle;
			}

			// *******************************************************************************************
			// For a file already opened with stdio. On POSIX systems its descriptor is used, so no other file is opened;
			// on Windows a second handle is needed, because the one of stdio is not opened for overlapped reads.
			bool attach(std::FILE* stream, [[maybe_unused]] const std::string& file_name)
			{
#ifdef _WIN32
				(void)stream;
				return open(file_name);
#else
				attach(fileno(stream));
				return opened();
#endif
			}

			// *******************************************************************************************
			void close()
			{
				if (owned)
				{
#ifdef _WIN32
					CloseHandle(handle);
#else
					::close(handle);
#endif
				}

				owned = false;
#ifdef _WIN32
				handle = INVALID_HANDLE_VALUE;
#else
				handle = -1;
#endif
			}

			// *******************************************************************************************
			// Returns true if all size bytes were read
			bool read_at(size_t pos, uint8_t* ptr, size_t size) const
			{
				if (!opened())
					return false;

				// a single system call cannot read more than about 2 GB (macOS and Windows report an error then)
				const size_t max_single_read = 1ull << 30;

#ifdef _WIN32
				struct event_t
				{
					HANDLE handle = CreateEventA(NULL, TRUE, FALSE, NULL);
					~event_t() { if (handle != NULL) CloseHandle(handle); }
				};
				thread_local event_t event;

				if (event.handle == NULL)
					return false;
#endif

				while (size)
				{
					const size_t to_read = std::min<size_t>(size, max_single_read);

#ifdef _WIN32
					OVERLAPPED overlapped{};
					overlapped.Offset = (DWORD)(pos & 0xFFFFFFFF);
					overlapped.OffsetHigh = (DWORD)(pos >> 32);
					overlapped.hEvent = event.handle;

					if (!ReadFile(handle, ptr, (DWORD)to_read, NULL, &overlapped) && GetLastError() != ERROR_IO_PENDING)
						return false;

					DWORD n = 0;
					if (!GetOverlappedResult(handle, &overlapped, &n, TRUE) || n == 0)
						return false;
#else
					const auto n = ::pread(handle, ptr, to_read, static_cast<off_t>(pos));

					if (n < 0 && errno == EINTR)
						continue;
					if (n <= 0)
						return false;
#endif

					ptr += n;
					pos += static_cast<size_t>(n);
					size -= static_cast<size_t>(n);
				}

				return true;
			}
		};
	}
}
