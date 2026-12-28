#pragma once

#include <cinttypes>
#include <cstddef>
#include <cassert>

namespace refresh
{
	namespace io
	{
		class input_common
		{
		protected:
			bool active{false};
			size_t f_size{};
			size_t f_pos{};

		public:
			// *******************************************************************************************
			input_common() = default;

			// *******************************************************************************************
			virtual ~input_common() = default;

			// *******************************************************************************************
			virtual bool start_transaction() 
			{ 
				return true;						// For most types do nothing
			};
			
			// *******************************************************************************************
			virtual bool stop_transaction() 
			{ 
				return true;						// For most types do nothing
			};		

			// *******************************************************************************************
			size_t file_size() const 
			{
				return f_size;
			}

			// *******************************************************************************************
			size_t get_pos() const 
			{
				return f_pos;
			}

			// *******************************************************************************************
			bool opened() const
			{
				return active;
			}

			// *******************************************************************************************
			// Positional (concurrent) read of size bytes: it does not change the current position and may be called
			// from many threads at once (also concurrently with one thread using the sequential interface, and in
			// the reopen mode also outside transactions).
			virtual bool read_at(const size_t pos, uint8_t* ptr, const size_t size) const = 0;

			// *******************************************************************************************
			virtual bool close() = 0;
			virtual bool get(uint8_t& x) = 0;
			virtual bool read_uint(const int no_bytes, uint64_t& x) = 0;
			virtual size_t read(uint8_t* ptr, size_t size) = 0;
			virtual bool eof() const = 0;
			virtual bool seek(const size_t requested_pos) = 0;
		};
	}
}
