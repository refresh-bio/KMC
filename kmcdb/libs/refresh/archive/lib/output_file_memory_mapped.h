#pragma once

#include "output_common.h"
#include "io_utils.h"
#include "positional_file.h"

#include <vector>
#include <string>
#include <cstring>
#include <algorithm>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX		// no min and max macros
#endif
#include <windows.h>
#else // Linux, MacOS
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/types.h>
#endif

namespace refresh
{
	namespace io
	{
		// *******************************************************************************************
		// Output file written through memory mappings: data are collected in a buffer; when it is full (or a large
		// block is written) the file is extended and the new bytes are copied into a mapping of the file's tail.
		// *******************************************************************************************
		class output_file_memory_mapped : public output_common
		{
		protected:
#ifdef _WIN32
			HANDLE file_handle = INVALID_HANDLE_VALUE;
#else
			int file_handle = -1;
#endif
			const std::string file_name;
			size_t file_size_on_disk{};
			std::vector<uint8_t> buffer;
			const size_t buffer_size;
			size_t granularity{};
			bool close_after_flush = false;			// reopen mode outside of a transaction

			// *******************************************************************************************
			static size_t determine_granularity()
			{
#ifdef _WIN32
				SYSTEM_INFO sys_info;
				GetSystemInfo(&sys_info);
				return static_cast<size_t>(sys_info.dwAllocationGranularity);
#else
				auto page_size = sysconf(_SC_PAGESIZE);
				return page_size > 0 ? static_cast<size_t>(page_size) : 4096;
#endif
			}

			// *******************************************************************************************
			bool is_file_open() const
			{
#ifdef _WIN32
				return file_handle != INVALID_HANDLE_VALUE;
#else
				return file_handle >= 0;
#endif
			}

			// *******************************************************************************************
			bool open_file(const bool truncate)
			{
				if (is_file_open())
					return true;

#ifdef _WIN32
				file_handle = create_file(file_name, GENERIC_READ | GENERIC_WRITE, 0,
					truncate ? CREATE_ALWAYS : OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL);
#else
				file_handle = ::open(file_name.c_str(), O_RDWR | O_CREAT | (truncate ? O_TRUNC : 0), 0644);
#endif
				return is_file_open();
			}

			// *******************************************************************************************
			bool close_file()
			{
				if (!is_file_open())
					return true;

#ifdef _WIN32
				bool r = CloseHandle(file_handle) != 0;
				file_handle = INVALID_HANDLE_VALUE;
#else
				bool r = ::close(file_handle) == 0;
				file_handle = -1;
#endif
				return r;
			}

			// *******************************************************************************************
			// Appends n_bytes at the end of the file (file_size_on_disk)
			bool flush_block(const uint8_t* ptr, const size_t n_bytes)
			{
				if (n_bytes == 0)
					return true;

				const bool opened_here = !is_file_open();

				if (opened_here && !open_file(false))
					return false;

				const size_t new_size = file_size_on_disk + n_bytes;
				const size_t map_start = file_size_on_disk / granularity * granularity;		// mapping offset must be aligned
				const size_t map_size = new_size - map_start;
				const size_t in_map_offset = file_size_on_disk - map_start;

				bool ok = false;

#ifdef _WIN32
				// The mapping object of the new size extends the file
				HANDLE map_handle = CreateFileMappingA(file_handle, NULL, PAGE_READWRITE,
					static_cast<DWORD>(static_cast<uint64_t>(new_size) >> 32), static_cast<DWORD>(new_size & 0xFFFFFFFFull), NULL);

				if (map_handle != NULL)
				{
					void* addr = MapViewOfFile(map_handle, FILE_MAP_WRITE,
						static_cast<DWORD>(static_cast<uint64_t>(map_start) >> 32), static_cast<DWORD>(map_start & 0xFFFFFFFFull), map_size);

					if (addr != NULL)
					{
						memcpy(static_cast<uint8_t*>(addr) + in_map_offset, ptr, n_bytes);
						ok = UnmapViewOfFile(addr) != 0;
					}

					CloseHandle(map_handle);
				}
#else
				if (ftruncate(file_handle, static_cast<off_t>(new_size)) == 0)
				{
					void* addr = mmap(NULL, map_size, PROT_READ | PROT_WRITE, MAP_SHARED, file_handle, static_cast<off_t>(map_start));

					if (addr != MAP_FAILED)
					{
						memcpy(static_cast<uint8_t*>(addr) + in_map_offset, ptr, n_bytes);
						ok = munmap(addr, map_size) == 0;
					}
				}
#endif

				if (ok)
					file_size_on_disk = new_size;

				if (opened_here && close_after_flush)
					ok &= close_file();

				return ok;
			}

			// *******************************************************************************************
			bool flush_buffer()
			{
				if (buffer.empty())
					return true;

				if (!flush_block(buffer.data(), buffer.size()))
					return false;

				buffer.clear();

				return true;
			}

		public:
			// *******************************************************************************************
			output_file_memory_mapped(const std::string& file_name, size_t buffer_size) :
				output_common(),
				file_name(file_name),
				buffer_size(std::max<size_t>(buffer_size, 1))
			{
				granularity = determine_granularity();
				file_size_on_disk = 0;

				buffer.reserve(this->buffer_size);

				active = open_file(true);
			}

			// *******************************************************************************************
			virtual ~output_file_memory_mapped()
			{
				if (active)
					close();
				else
					close_file();
			}

			// *******************************************************************************************
			virtual bool close()
			{
				if (!active)
					return false;

				bool r = flush_buffer();
				r &= close_file();

				active = false;

				return r;
			}

			// *******************************************************************************************
			virtual bool put(const uint8_t c)
			{
				buffer.emplace_back(c);

				++f_size;

				if (buffer.size() >= buffer_size)
					if (!flush_buffer())
						return false;

				return true;
			}

			// *******************************************************************************************
			virtual size_t write(const uint8_t* ptr, const size_t n_bytes)
			{
				if (buffer.size() + n_bytes >= buffer_size)
				{
					if (!flush_buffer())
						return 0;
					if (!flush_block(ptr, n_bytes))
						return 0;
				}
				else
					buffer.insert(buffer.end(), ptr, ptr + n_bytes);

				f_size += n_bytes;

				return n_bytes;
			}

			// *******************************************************************************************
			virtual size_t write_uint(const uint64_t val, const size_t n_bytes)
			{
				uint64_t x = val;

				for (size_t i = 0; i < n_bytes; ++i)
				{
					if (!put((uint8_t)(x & 0xffull)))
						return 0;
					x >>= 8;
				}

				return n_bytes;
			}
		};

		// *******************************************************************************************
		// The file is open only inside transactions (and for a moment when the buffer must be flushed outside of them)
		// *******************************************************************************************
		class output_file_memory_mapped_reopen : public output_file_memory_mapped
		{
			bool in_transaction{};

		public:
			// *******************************************************************************************
			output_file_memory_mapped_reopen(const std::string& file_name, const size_t buffer_size) :
				output_file_memory_mapped(file_name, buffer_size)
			{
				// The file is created (truncated) by the base class; out of a transaction it stays closed
				close_file();
				close_after_flush = true;
			}

			// *******************************************************************************************
			virtual ~output_file_memory_mapped_reopen()
			{}

			// *******************************************************************************************
			virtual bool start_transaction() final
			{
				if (in_transaction)
					return false;

				// Delayed file open - the file is opened when the buffer contents must be stored
				in_transaction = true;
				close_after_flush = false;

				return true;
			};

			// *******************************************************************************************
			virtual bool stop_transaction() final
			{
				if (!in_transaction)
					return false;

				in_transaction = false;
				close_after_flush = true;

				return close_file();
			};
		};
	}
}
