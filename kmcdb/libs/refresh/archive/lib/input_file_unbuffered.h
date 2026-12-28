#pragma once

#include "input_common.h"
#include "io_utils.h"
#include "positional_file.h"

#include <filesystem>

namespace refresh
{
	namespace io
	{
		// *******************************************************************************************
		//
		// *******************************************************************************************
		class input_file_unbuffered : public input_common
		{
		protected:
			FILE* f{};
			positional_file pos_file;		// for read_at()

		public:
			// *******************************************************************************************
			input_file_unbuffered(const std::string& file_name)
			{
				std::filesystem::path fp(file_name);

				if (!std::filesystem::exists(fp))
					return;

				f_size = std::filesystem::file_size(fp);
				f_pos = 0;

				f = refresh::io::fopen(file_name, "rb");

				active = f != nullptr && pos_file.attach(f, file_name);
			}

			// *******************************************************************************************
			virtual ~input_file_unbuffered()
			{
				close();
			}

			// *******************************************************************************************
			virtual bool close() final
			{
				pos_file.close();

				if (f)
				{
					FILE* to_close = f;
					f = nullptr;			// fclose() releases the stream even if it fails
					if (std::fclose(to_close) != 0)
						return false;
				}

				active = false;

				return true;
			}

			// *******************************************************************************************
			virtual bool get(uint8_t& x) final
			{
				int c = std::getc(f);
				++f_pos;

				if (c < 0)
					return false;

				x = (uint8_t)c;

				return true;
			}

			// *******************************************************************************************
			virtual bool read_uint(const int no_bytes, uint64_t& x) final
			{
				uint64_t shift = 0;
				x = 0;

				for (int i = 0; i < no_bytes; ++i)
				{
					int c = std::getc(f);
					++f_pos;

					if (c < 0)
						return false;

					x += ((uint64_t) c) << shift;
					shift += 8;
				}

				return true;
			}

			// *******************************************************************************************
			virtual size_t read(uint8_t* ptr, size_t size) final
			{
				size_t readed = refresh::io::fread(ptr, 1, size, f);

				f_pos += readed;

				return readed;
			}

			// *******************************************************************************************
			virtual bool eof() const final
			{
				return std::feof(f);
			}

			// *******************************************************************************************
			virtual bool seek(const size_t requested_pos) final
			{
				auto r = refresh::io::fseek(f, requested_pos, SEEK_SET) == 0;

				if (r)
					f_pos = requested_pos;

				return r;
			}

			// *******************************************************************************************
			virtual bool read_at(const size_t pos, uint8_t* ptr, const size_t size) const
			{
				if (pos > f_size || size > f_size - pos)
					return false;

				return pos_file.read_at(pos, ptr, size);
			}
		};

		// *******************************************************************************************
		//
		// *******************************************************************************************
		class input_file_unbuffered_reopen : public input_file_unbuffered
		{
			std::string file_name;
			bool in_transaction;

		public:
			// *******************************************************************************************
			input_file_unbuffered_reopen(const std::string& file_name) :
				input_file_unbuffered(file_name),
				file_name(file_name),
				in_transaction(false)
			{
				pos_file.close();

				if (f)
				{
					fclose(f);
					f = nullptr;
				}
			}

			// *******************************************************************************************
			virtual ~input_file_unbuffered_reopen()
			{
				close();
			}

			// *******************************************************************************************
			virtual bool start_transaction() final
			{
				if (in_transaction)
					return false;

				assert(f == nullptr);

				f = refresh::io::fopen(file_name, "rb");
				if (!f)
					return false;

				if (refresh::io::fseek(f, f_pos, SEEK_SET) != 0)
				{
					fclose(f);
					f = nullptr;

					return false;
				}

				in_transaction = true;

				return true;
			}

			// *******************************************************************************************
			virtual bool stop_transaction() final
			{
				if (!in_transaction)
					return false;

				assert(f != nullptr);

				in_transaction = false;
				fclose(f);
				f = nullptr;

				return true;
			}

			// *******************************************************************************************
			// The file of the sequential interface is open only inside transactions (of one thread), so each
			// positional read opens the file for itself
			virtual bool read_at(const size_t pos, uint8_t* ptr, const size_t size) const final
			{
				if (pos > f_size || size > f_size - pos)
					return false;

				positional_file file;

				return file.open(file_name) && file.read_at(pos, ptr, size);
			}
		};
	}
}