#pragma once

#include "output_common.h"
#include "io_utils.h"

#include <string>
#include <vector>

namespace refresh
{
	namespace io
	{
		// *******************************************************************************************
		// 
		// *******************************************************************************************
		class output_file_buffered_basic : public output_common
		{
		protected:
			FILE* f{};
			std::vector<uint8_t> buffer;
			const size_t buffer_size;

			// *******************************************************************************************
			bool flush_buffer()
			{
				if (refresh::io::fwrite(buffer.data(), 1, buffer.size(), f) != buffer.size())
					return false;

				buffer.clear();
				return true;
			}

		public:
			// *******************************************************************************************
			output_file_buffered_basic(const std::string& file_name, size_t buffer_size) :
				output_common(),
				buffer_size(buffer_size)
			{
				f = refresh::io::fopen(file_name, "wb");

				buffer.reserve(buffer_size);

				active = f != nullptr;
			}

			// *******************************************************************************************
			virtual ~output_file_buffered_basic()
			{
			}
		};

		// *******************************************************************************************
		// 
		// *******************************************************************************************
		class output_file_buffered : public output_file_buffered_basic
		{
		public:
			// *******************************************************************************************
			output_file_buffered(const std::string& file_name, size_t buffer_size) :
				output_file_buffered_basic(file_name, buffer_size)
			{
			}

			// *******************************************************************************************
			virtual ~output_file_buffered()
			{
				close();
			}

			// *******************************************************************************************
			virtual bool close() final
			{
				if (f)
				{
					if (!buffer.empty())
						if (!flush_buffer())
							return false;

					FILE* to_close = f;
					f = nullptr;			// fclose() releases the stream even if it fails
					if (std::fclose(to_close) != 0)
						return false;
				}

				active = false;

				return true;
			}

			// *******************************************************************************************
			virtual bool put(const uint8_t c) final
			{
				buffer.emplace_back(c);

				++f_size;

				if (buffer.size() == buffer_size)
					if (!flush_buffer())
						return false;

				return true;
			}

			// *******************************************************************************************
			virtual size_t write(const uint8_t* ptr, const size_t n_bytes) final
			{
				if (buffer.size() + n_bytes >= buffer_size)
				{
					if (!flush_buffer())
						return 0;
					if (refresh::io::fwrite(ptr, 1, n_bytes, f) != n_bytes)
						return 0;
				}
				else
					buffer.insert(buffer.end(), ptr, ptr + n_bytes);

				f_size += n_bytes;

				return n_bytes;
			}

			// *******************************************************************************************
			virtual size_t write_uint(const uint64_t val, const size_t n_bytes) final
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
		// 
		// *******************************************************************************************
		class output_file_buffered_reopen : public output_file_buffered_basic
		{
			std::string file_name;
			bool in_transaction{};

		public:
			// *******************************************************************************************
			output_file_buffered_reopen(const std::string& file_name, const size_t buffer_size) :
				output_file_buffered_basic(file_name, buffer_size),
				file_name(file_name)
			{
				// After creating the file it is closed and we are out-of-transaction
				if (f)
				{
					fclose(f);
					f = nullptr;
				}
			}

			// *******************************************************************************************
			bool open_for_write(bool& opened_here)
			{
				opened_here = false;

				if (f)
					return true;

				f = refresh::io::fopen(file_name, "ab");
				if (!f)
					return false;

				opened_here = !in_transaction;		// inside a transaction the file stays open until stop_transaction()

				return true;
			}

			// *******************************************************************************************
			bool close_after_write(const bool opened_here)
			{
				if (!opened_here)
					return true;

				bool r = fclose(f) == 0;
				f = nullptr;

				return r;
			}

			// *******************************************************************************************
			virtual ~output_file_buffered_reopen()
			{
				if (active && !buffer.empty())
					close();
			}

			// *******************************************************************************************
			virtual bool close() final
			{
				if (!f)
				{
					f = refresh::io::fopen(file_name, "ab");
					if (!f)
						return false;

					if (!flush_buffer())
						return false;

					FILE* to_close = f;
					f = nullptr;			// fclose() releases the stream even if it fails
					if (std::fclose(to_close) != 0)
						return false;
				}

				active = false;

				return true;
			}

			// *******************************************************************************************
			virtual bool start_transaction()
			{
				if (in_transaction)
					return false;

				// In out-of-transaction state file must be closed
				assert(f == nullptr);

				// Delayed file open - no need to open file until need to store buffer contents

				in_transaction = true;

				return true;
			};

			// *******************************************************************************************
			virtual bool stop_transaction()
			{
				if (!in_transaction)
					return false;

				in_transaction = false;
				
				if (f)					// file can be not opened due to delayed file open in start_transaction
				{
					FILE* to_close = f;
					f = nullptr;
					if (std::fclose(to_close) != 0)
						return false;
				}

				return true;
			};

			// *******************************************************************************************
			virtual bool put(const uint8_t c) final
			{
				buffer.emplace_back(c);

				++f_size;

				if (buffer.size() == buffer_size)
				{
					// Outside of a transaction (e.g. parts flushed by archive_output::close()) the file is opened only for this write
					bool opened_here = false;
					if (!open_for_write(opened_here))
						return false;

					bool ok = flush_buffer();

					if (!close_after_write(opened_here))
						return false;

					return ok;
				}

				return true;
			}

			// *******************************************************************************************
			virtual size_t write(const uint8_t* ptr, const size_t n_bytes) final
			{
				if (buffer.size() + n_bytes >= buffer_size)
				{
					bool opened_here = false;
					if (!open_for_write(opened_here))
						return 0;

					bool ok = flush_buffer() && refresh::io::fwrite(ptr, 1, n_bytes, f) == n_bytes;

					if (!close_after_write(opened_here) || !ok)
						return 0;
				}
				else
					buffer.insert(buffer.end(), ptr, ptr + n_bytes);

				f_size += n_bytes;

				return n_bytes;
			}

			// *******************************************************************************************
			virtual size_t write_uint(const uint64_t val, const size_t n_bytes) final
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
	}
}