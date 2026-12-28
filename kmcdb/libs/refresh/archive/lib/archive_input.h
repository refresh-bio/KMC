#pragma once

#include <memory>
#include <filesystem>
#include <algorithm>

#include "archive_common.h"
#include "input_stdin_memory.h"
#include "input_file_buffered.h"
#include "input_file_unbuffered.h"
#include "input_file_memory_mapped.h"

namespace refresh
{
	class archive_input : public archive_common
	{
		std::unique_ptr<refresh::io::input_common> input;

		// Parts of all streams: parts of stream i are v_parts[v_parts_begin[i] .. v_parts_begin[i + 1])
		std::vector<part_t> v_parts;
		std::vector<size_t> v_parts_begin;

		// State of sequential sub-part reads (get_sub_part), only for streams read in this way
		struct sub_part_state_t {
			size_t id{};
			size_t offset{};
			bool metadata_known{};			// false also inside a part, if its previous sub-parts were read concurrently
			size_t metadata_size{};
			uint64_t metadata{};
		};
		std::unordered_map<int, sub_part_state_t> m_sub_parts;

		// *******************************************************************************************
		size_t no_parts_impl(const int stream_id) const
		{
			return v_parts_begin[stream_id + 1] - v_parts_begin[stream_id];
		}

		// *******************************************************************************************
		// Is the sequential read state at the end of the stream
		bool no_more_parts(const int stream_id) const
		{
			return v_streams[stream_id].cur_id >= no_parts_impl(stream_id);
		}

		// *******************************************************************************************
		const part_t& part_at(const int stream_id, const size_t part_id) const
		{
			return v_parts[v_parts_begin[stream_id] + part_id];
		}

		// *******************************************************************************************
		// Size of the sub-part that will be read by the next get_sub_part(); the stream must have a next part
		size_t next_sub_part_size(const int stream_id, const size_t max_sub_part_size) const
		{
			const auto p = m_sub_parts.find(stream_id);
			const size_t offset = p == m_sub_parts.end() ? 0 : p->second.offset;

			return std::min<size_t>(max_sub_part_size, part_at(stream_id, v_streams[stream_id].cur_id).size - offset);
		}

		// *******************************************************************************************
		void reset_sub_part(const int stream_id)
		{
			if (!m_sub_parts.empty())
				m_sub_parts.erase(stream_id);
		}

		// *******************************************************************************************
		void unget_part(const int id)
		{
			if (v_streams[id].cur_id)
				--v_streams[id].cur_id;
		}

		// *******************************************************************************************
		// Everything that is known about the opened archive is removed (the lazy filter is a setting, so it stays)
		void reset_archive()
		{
			input.reset();
			params = params_t();

			v_streams.clear();
			rm_streams.clear();
			vn_streams.clear();
			v_parts.clear();
			v_parts_begin.clear();
			m_sub_parts.clear();

			lazy_pending = false;
			lazy_count = 0;
			lazy_table.clear();
			lazy_table.shrink_to_fit();
			lazy_mask = 0;
		}

		// *******************************************************************************************
		bool deserialize_params()
		{
			std::map<std::string, uint64_t> dict;

			size_t dict_size{};
			read(dict_size);
			std::string par_name;
			uint64_t par_val;

			// Load whole dictionary
			for (size_t i = 0; i < dict_size; ++i)
			{
				if (!read(par_name))		return false;
				if (!read(par_val))			return false;

				dict[par_name] = par_val;
			}

			// Set known parameters
			auto p = dict.find(params_t::str_archive_version);
			if (p != dict.end())
				params.archive_version = p->second;

			p = dict.find(params_t::str_parts_metadata_fixed_size);
			if (p != dict.end())
				params.parts_metadata_fixed_size = (bool)p->second;

			p = dict.find(params_t::str_parts_metadata_empty);
			if (p != dict.end())
				params.parts_metadata_empty = (bool)p->second;

			return true;
		}

		// *******************************************************************************************
		bool deserialize()
		{
			size_t nb = 0;
			size_t footer_size{};
			size_t file_size_ = input->file_size();

			input->seek(file_size_ - 8ull);
			read_fixed(footer_size);

			input->seek(file_size_ - (size_t)(8 + footer_size));

			size_t readed = 0;

			// Read stream part offsets
			size_t n_streams;
			readed += (nb = read(n_streams));
			if (nb == 0)		return false;

			v_streams.resize(n_streams);
			v_parts.reserve(n_streams);
			v_parts_begin.assign(n_streams + 1, 0);
			if (!lazy_filter)
				rm_streams.reserve(2 * n_streams);

			for (size_t i = 0; i < n_streams; ++i)
			{
				auto& stream_second = v_streams[i];

				readed += (nb = read(stream_second.stream_name));
				if (nb == 0)		return false;
				readed += (nb = read(stream_second.cur_id));
				if (nb == 0)		return false;
				readed += (nb = read(stream_second.metadata));
				if (nb == 0)		return false;

				for (size_t j = 0; j < stream_second.cur_id; ++j)
				{
					part_t part;
					readed += (nb = read(part.offset));
					if (nb == 0)		return false;
					readed += (nb = read(part.size));
					if (nb == 0)		return false;

					stream_second.total_size += part.size + 8;		// approximated (cannot check part metadata sizes w/o reading the archive)
					stream_second.data_size += part.size;

					v_parts.emplace_back(part);
				}
				v_parts_begin[i + 1] = v_parts.size();

				stream_second.cur_id = 0;

				if(is_num_stream_name(stream_second.stream_name))
				{
					size_t num = get_num_from_stream_name(stream_second.stream_name);

					if (num >= vn_streams.size())
						vn_streams.resize(num * 3 / 2 + 16, empty_stream_id);

					vn_streams[num] = i;
				}
				else if (lazy_filter && lazy_filter(stream_second.stream_name))
				{
					lazy_pending.store(true, std::memory_order_release);
					++lazy_count;
				}
				else
					rm_streams[stream_second.stream_name] = i;
			}

			// Optional params dictionary 
			if (readed < footer_size)
				if (!deserialize_params())
					return false;

			if (!input->seek(0))
				return false;

			return true;
		}

		// *******************************************************************************************
		template<typename T>
		size_t read_fixed(T& x)
		{
			uint64_t tmp;

			if (!input->read_uint(sizeof(T), tmp))
				return 0;

			x = static_cast<T>(tmp);

			return sizeof(T);
		}

		// *******************************************************************************************
		size_t read(std::string& s)
		{
			s.clear();

			while (true)
			{
				uint8_t c;
				if (!input->get(c))
					return 0;

				if (c == 0)
					return s.size() + 1;

				s.push_back((char)c);
			}

			return 0;			// Never be here
		}

		// *******************************************************************************************
		template<typename T>
		size_t read(T& x)
		{
			uint8_t no_bytes;
			uint8_t c;

			if (!input->get(no_bytes))
				return 0;

			x = 0;

			for (int i = 0; i < no_bytes; ++i)
			{
				x <<= 8;
				if (!input->get(c))
					return 0;
				x += static_cast<T>(c);
			}

			return no_bytes + 1;
		}

		// *******************************************************************************************
		size_t get_stream_total_size_impl(const int stream_id)
		{
			if (stream_id < 0 || stream_id >= static_cast<int>(v_streams.size()))
				return 0;

			return v_streams[stream_id].total_size;
		}

		// *******************************************************************************************
		size_t get_stream_data_size_impl(const int stream_id)
		{
			if (stream_id < 0 || stream_id >= static_cast<int>(v_streams.size()))
				return 0;

			return v_streams[stream_id].data_size;
		}

		// *******************************************************************************************
		bool get_part_impl(const int stream_id, uint8_t* data, uint64_t& metadata)
		{
			auto& p = v_streams[stream_id];

			const auto& part = part_at(stream_id, p.cur_id);

			input->seek(part.offset);

			if (part.size != 0)
			{
				if (params.parts_metadata_empty)
					metadata = 0;
				else if (params.parts_metadata_fixed_size)
				{
					if (read_fixed(metadata) == 0)
						return false;
				}
				else
				{
					if (read(metadata) == 0)
						return false;
				}
			}
			else
			{
				metadata = 0;
				p.cur_id++;
				return true;
			}

			if (input->read(data, part.size) != part.size)
				return false;

			p.cur_id++;

			reset_sub_part(stream_id);

			return true;
		}

		// *******************************************************************************************
		bool get_part_impl(const int stream_id, const int part_id, uint8_t* data, uint64_t& metadata)
		{
			auto& p = v_streams[stream_id];

			(void)p;
			if ((size_t)part_id >= no_parts_impl(stream_id))
				return false;

			const auto& part = part_at(stream_id, part_id);

			if (!input->seek(part.offset))
				return false;

			if (part.size != 0)
			{
				if (params.parts_metadata_empty)
					metadata = 0;
				else if (params.parts_metadata_fixed_size)
				{
					if (read_fixed(metadata) == 0)
						return false;
				}
				else
				{
					if (read(metadata) == 0)
						return false;
				}
			}
			else
			{
				metadata = 0;
				return true;
			}

			if (input->read(data, part.size) != part.size)
				return false;

			return true;
		}

		// *******************************************************************************************
		// Takes the next part of the stream (nothing is read) and moves the sequential read state after it.
		// Only this needs the mutex in the concurrent reads of next parts.
		bool take_part(const int stream_id, part_t& part)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (stream_id < 0 || stream_id >= static_cast<int>(v_streams.size()))
				return false;

			auto& p = v_streams[stream_id];

			if (p.cur_id >= no_parts_impl(stream_id))
				return false;

			part = part_at(stream_id, p.cur_id);

			p.cur_id++;
			reset_sub_part(stream_id);

			return true;
		}

		// *******************************************************************************************
		// Metadata of a (non-empty) part, with positional reads only (no shared state is modified)
		bool read_part_metadata_at(const part_t& part, uint64_t& metadata, size_t& metadata_size) const
		{
			metadata = 0;

			if (params.parts_metadata_empty)
				metadata_size = 0;
			else if (params.parts_metadata_fixed_size)
			{
				uint8_t buf[8];
				if (!input->read_at(part.offset, buf, 8))
					return false;

				for (int i = 7; i >= 0; --i)
					metadata = (metadata << 8) + buf[i];

				metadata_size = 8;
			}
			else
			{
				uint8_t buf[9];
				const size_t hdr_size = std::min<size_t>(sizeof(buf), input->file_size() - part.offset);

				if (hdr_size == 0 || !input->read_at(part.offset, buf, hdr_size))
					return false;

				const size_t no_bytes = buf[0];
				if (no_bytes + 1 > hdr_size)
					return false;

				for (size_t i = 1; i <= no_bytes; ++i)
					metadata = (metadata << 8) + buf[i];

				metadata_size = 1 + no_bytes;
			}

			return true;
		}

		// *******************************************************************************************
		// Part read with positional reads only (no shared state is modified)
		bool get_part_concurrent_impl(const part_t& part, uint8_t* data, uint64_t& metadata) const
		{
			metadata = 0;

			if (part.size == 0)
				return true;

			size_t metadata_size;

			if (!read_part_metadata_at(part, metadata, metadata_size))
				return false;

			return input->read_at(part.offset + metadata_size, data, part.size);
		}

		// *******************************************************************************************
		// A sub-part taken from a stream, not read yet
		struct taken_sub_part_t {
			part_t part;
			sub_part_state_t state;		// before the sub-part
			size_t size{};
		};

		// *******************************************************************************************
		// Takes the next sub-part of the stream (nothing is read) and moves the sequential read state after it.
		// Only this needs the mutex in get_sub_part_concurrent().
		bool take_sub_part(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, bool& last_sub_part, taken_sub_part_t& taken)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (stream_id < 0 || stream_id >= static_cast<int>(v_streams.size()))
				return false;

			auto& p = v_streams[stream_id];

			if (p.cur_id >= no_parts_impl(stream_id))
				return false;

			auto& sp = m_sub_parts[stream_id];

			taken.part = part_at(stream_id, p.cur_id);
			taken.state = sp;
			taken.size = std::min<size_t>(max_sub_part_size, taken.part.size - sp.offset);

			part_id = static_cast<int>(p.cur_id);
			sub_part_id = static_cast<int>(sp.id);
			last_sub_part = sp.offset + taken.size == taken.part.size;

			if (last_sub_part)
			{
				p.cur_id++;
				sp = sub_part_state_t{};
			}
			else
			{
				sp.id++;
				sp.offset += taken.size;
			}

			return true;
		}

		// *******************************************************************************************
		// Read of a taken sub-part with positional reads only (no shared state is modified)
		bool get_sub_part_concurrent_impl(const taken_sub_part_t& taken, uint8_t* data, uint64_t& metadata) const
		{
			metadata = 0;

			if (taken.part.size == 0)
				return true;

			size_t metadata_size = taken.state.metadata_size;

			if (taken.state.metadata_known)
				metadata = taken.state.metadata;
			else if (!read_part_metadata_at(taken.part, metadata, metadata_size))
				return false;

			return input->read_at(taken.part.offset + metadata_size + taken.state.offset, data, taken.size);
		}

		// *******************************************************************************************
		bool get_part_size_impl(const int stream_id, size_t& size)
		{
			auto& p = v_streams[stream_id];

			if (p.cur_id >= no_parts_impl(stream_id))
				return false;

			size = part_at(stream_id, p.cur_id).size;

			return true;
		}

		// *******************************************************************************************
		bool get_part_size_impl(const int stream_id, const int part_id, size_t& size)
		{
			if (stream_id < 0 || stream_id >= static_cast<int>(v_streams.size()))
				return false;

			if (part_id < 0 || part_id >= static_cast<int>(no_parts_impl(stream_id)))
				return false;

			size = part_at(stream_id, part_id).size;

			return true;
		}

		// *******************************************************************************************
		bool get_parts_impl(const std::vector<int>& stream_ids, std::vector<uint8_t*> datas, std::vector<uint64_t>& metadatas)
		{
			size_t no_streams = stream_ids.size();

			for (size_t i = 0; i < no_streams; ++i)
				if (!get_part_impl(stream_ids[i], datas[i], metadatas.at(i)))
				{
					for (size_t j = 0; j < i; ++j)
						unget_part(stream_ids[j]);

					return false;
				}

			return true;
		}

		// *******************************************************************************************
		bool get_sub_part_impl(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, bool& last_sub_part, uint8_t* data, size_t& sub_part_size, uint64_t& metadata)
		{
			auto& p = v_streams[stream_id];

			if (p.cur_id >= no_parts_impl(stream_id))
				return false;

			auto& sp = m_sub_parts[stream_id];
			const auto& part = part_at(stream_id, p.cur_id);

			part_id = static_cast<int>(p.cur_id);
			sub_part_id = static_cast<int>(sp.id++);

			if (part.size == 0)
			{
				metadata = 0;
				sub_part_size = 0;
				p.cur_id++;
				sp = sub_part_state_t{};		// next call starts a new part
				last_sub_part = true;
				return true;
			}

			bool at_data = false;		// is the input at the beginning of the sub-part

			if (!sp.metadata_known)
			{
				bool ok = input->seek(part.offset);

				if (params.parts_metadata_empty)
					sp.metadata_size = 0;
				else if (ok)
				{
					sp.metadata_size = params.parts_metadata_fixed_size ? read_fixed(sp.metadata) : read(sp.metadata);
					ok = sp.metadata_size != 0;
				}

				if (!ok)
				{
					--sp.id;			// position is not changed
					return false;
				}

				sp.metadata_known = true;
				at_data = sp.offset == 0;
			}

			if (!at_data && !input->seek(part.offset + sp.metadata_size + sp.offset))
			{
				--sp.id;
				return false;
			}

			sub_part_size = std::min<size_t>(max_sub_part_size, part.size - sp.offset);

			if (input->read(data, sub_part_size) != sub_part_size)
			{
				--sp.id;			// position is not changed
				return false;
			}
			sp.offset += sub_part_size;

			metadata = sp.metadata;

			if (part.size == sp.offset)
			{
				p.cur_id++;
				sp = sub_part_state_t{};
				last_sub_part = true;
			}
			else
				last_sub_part = false;

			return true;
		}

		// *******************************************************************************************
		// Returns the error code
		uint64_t get_excerpt_impl(const int stream_id, const size_t max_excerpt_size, const size_t offset, uint8_t* v_data, size_t& excerpt_size)
		{
			size_t acc_part_size = 0;

			excerpt_size = 0;

			for (size_t j = 0; j < no_parts_impl(stream_id); ++j)
			{
				const auto& part = part_at(stream_id, j);

				if (offset < acc_part_size + part.size)
				{
					size_t metadata_len;

					if (params.parts_metadata_empty)
						metadata_len = 0;
					else if (params.parts_metadata_fixed_size)
						metadata_len = 8;
					else
					{
						uint8_t c;
						if (!input->seek(part.offset) || !input->get(c))
							return ec_file_read;
						metadata_len = c + 1;
					}

					size_t local_offset = offset - acc_part_size;
					excerpt_size = std::min<size_t>(max_excerpt_size, part.size - local_offset);

					if (!input->seek(part.offset + metadata_len + local_offset))
					{
						excerpt_size = 0;
						return ec_file_read;
					}
					if (input->read(v_data, excerpt_size) != excerpt_size)
					{
						excerpt_size = 0;
						return ec_file_read;
					}

					return excerpt_size == max_excerpt_size ? ec_ok : ec_excerpt_truncated;
				}

				acc_part_size += part.size;
			}

			return ec_unknown_stream_part;		// offset behind the end of the stream
		}

		// *******************************************************************************************
		bool rewind_impl(const int stream_id)
		{
			if (stream_id < 0 || stream_id >= static_cast<int>(v_streams.size()))
				return false;

			auto& s = v_streams[stream_id];

			s.cur_id = 0;
			reset_sub_part(stream_id);

			return true;
		}

		// *******************************************************************************************
		// Must be called at the beginning of each open_*()
		void prepare_open()
		{
			forget_err_codes();
			reset_archive();
		}

		// *******************************************************************************************
		// After a failure nothing is left of the archive
		bool prepare()
		{
			if (prepare_impl())
				return true;

			reset_archive();
			return false;
		}

		// *******************************************************************************************
		bool prepare_impl()
		{
			if (!input->opened())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!deserialize())
			{
				set_err_code(ec_file_read);
				return false;
			}

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			// Unknown archive version or inconsistent params
			if (!params.verify())
			{
				set_err_code(ec_archive_params);
				return false;
			}

			clear_err_code();
			return true;
		}

	public:
		// *******************************************************************************************
		archive_input() : archive_common()
		{}

		// *******************************************************************************************
		bool open_memory(const std::vector<uint8_t>& data)
		{
			prepare_open();

			input = std::make_unique<refresh::io::input_memory>(data);

			return prepare();
		}

		// *******************************************************************************************
		bool open_memory(std::vector<uint8_t>&& data)
		{
			prepare_open();

			input = std::make_unique<refresh::io::input_memory>(std::move(data));

			return prepare();
		}

		// *******************************************************************************************
		bool open_stdin()
		{
			prepare_open();

			input = std::make_unique<refresh::io::input_stdin>();

			return prepare();
		}
		
		// *******************************************************************************************
		bool open_file_unbuffered(const std::string& file_name, const bool reopen_mode)
		{
			prepare_open();

			if (reopen_mode)
				input = std::make_unique<refresh::io::input_file_unbuffered_reopen>(file_name);
			else
				input = std::make_unique<refresh::io::input_file_unbuffered>(file_name);

			return prepare();
		}

		// *******************************************************************************************
		bool open_file_all_buffered(const std::string& file_name)
		{
			prepare_open();

			input = std::make_unique<refresh::io::input_file_all_buffered>(file_name);

			return prepare();
		}

		// *******************************************************************************************
		bool open_file_buffered(const std::string& file_name, const bool reopen_mode, const size_t buffer_size = 32 << 20)
		{
			prepare_open();

			std::filesystem::path fp(file_name);

			if (!std::filesystem::exists(fp))
			{
				set_err_code(ec_file_open);
				return false;
			}
			
			if (std::filesystem::file_size(fp) <= buffer_size)
				return open_file_all_buffered(file_name);

			if (reopen_mode)
				input = std::make_unique<refresh::io::input_file_buffered_reopen>(file_name, buffer_size);
			else
				input = std::make_unique<refresh::io::input_file_buffered>(file_name, buffer_size);

			return prepare();
		}

		// *******************************************************************************************
		// Whole file mapped at once; with prefetch the OS is asked to read it ahead. Concurrent part reads are lock-free.
		bool open_file_memory_mapped_whole(const std::string& file_name, const bool prefetch = false)
		{
			prepare_open();

			std::filesystem::path fp(file_name);

			if (!std::filesystem::exists(fp))
			{
				set_err_code(ec_file_open);
				return false;
			}

			input = std::make_unique<refresh::io::input_file_memory_mapped_whole>(file_name, prefetch);

			return prepare();
		}

		// *******************************************************************************************
		// Streams whose names are accepted by the filter are not indexed when the archive is opened (saves time
		// and memory for archives with many streams when only a few are needed); the index is completed
		// on the first lookup of a name that is not indexed yet, or by build_stream_index().
		// Must be called before open_*(). Numbered streams (register_stream(size_t)) are always indexed.
		void set_lazy_filter(std::function<bool(const std::string&)> filter)
		{
			std::lock_guard<std::mutex> lck(mtx);

			lazy_filter = std::move(filter);
		}

		// *******************************************************************************************
		void build_stream_index()
		{
			std::lock_guard<std::mutex> lck(mtx);

			build_lazy_index_impl();
		}

		// *******************************************************************************************
		// Stream lookup that may run concurrently with other lookups and concurrent part reads
		// (locks only while the lazy index is not complete).
		int get_stream_id_concurrent(const std::string& stream_name)
		{
			if (lazy_pending.load(std::memory_order_acquire))
			{
				std::lock_guard<std::mutex> lck(mtx);

				return get_stream_id_impl(stream_name);
			}

			return get_stream_id_impl(stream_name);
		}

		// *******************************************************************************************
		// True if the *_concurrent() methods read without locking: now for every opened input
		bool concurrent_reads_lock_free() const
		{
			return input != nullptr;
		}

		// *******************************************************************************************
		// Random-access part read that may be called from many threads at once, the reads are done at the same time
		// (without locking). Does not change the sequential read state.
		bool get_part_concurrent(const int stream_id, const int part_id, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			if (!check_stream(stream_id))
				return false;

			if (part_id < 0 || part_id >= static_cast<int>(no_parts_impl(stream_id)))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			v_data.resize(part_at(stream_id, part_id).size);

			if (!get_part_concurrent_impl(part_at(stream_id, part_id), v_data.data(), metadata))
			{
				set_err_code(ec_file_read);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// As above, data_size is set to the part size; data must have room for it (see get_part_size()).
		bool get_part_concurrent(const int stream_id, const int part_id, uint8_t* data, size_t& data_size, uint64_t& metadata)
		{
			if (!check_stream(stream_id))
				return false;

			if (part_id < 0 || part_id >= static_cast<int>(no_parts_impl(stream_id)))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			data_size = part_at(stream_id, part_id).size;

			if (!get_part_concurrent_impl(part_at(stream_id, part_id), data, metadata))
			{
				set_err_code(ec_file_read);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// Next part of the stream, as get_part(stream_id, ...) and with the same sequential read state (so both may be
		// mixed), but the mutex is held only to take the part: threads read at the same time. Threads reading the same
		// stream get different parts. The state is moved before the reading, so after a failed read the next call returns
		// the next part (get_part() tries the same one again).
		bool get_part_concurrent(const int stream_id, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			if (!check_stream(stream_id))
				return false;

			part_t part;

			if (!take_part(stream_id, part))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			v_data.resize(part.size);

			if (!get_part_concurrent_impl(part, v_data.data(), metadata))
			{
				set_err_code(ec_file_read);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// As above, data_size is set to the part size; data must have room for it (see get_part_size()).
		bool get_part_concurrent(const int stream_id, uint8_t* data, size_t& data_size, uint64_t& metadata)
		{
			if (!check_stream(stream_id))
				return false;

			part_t part;

			if (!take_part(stream_id, part))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			data_size = part.size;

			if (!get_part_concurrent_impl(part, data, metadata))
			{
				set_err_code(ec_file_read);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// Next sub-part of the stream, as get_sub_part() and with the same sequential read state (so both may be mixed),
		// but the mutex is held only to take the sub-part: threads read at the same time. Threads reading the same stream
		// get different sub-parts (part_id and sub_part_id tell which). The state is moved before the reading, so after a
		// failed read the next call returns the next sub-part (get_sub_part() tries the same one again).
		// v_data gets the size of the sub-part, so it may be much smaller than max_sub_part_size.
		bool get_sub_part_concurrent(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, bool& last_sub_part, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			if (!check_stream(stream_id))
				return false;

			taken_sub_part_t taken;

			if (!take_sub_part(stream_id, max_sub_part_size, part_id, sub_part_id, last_sub_part, taken))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			v_data.resize(taken.size);

			if (!get_sub_part_concurrent_impl(taken, v_data.data(), metadata))
			{
				set_err_code(ec_file_read);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		bool get_sub_part_concurrent(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			bool to_ignore;

			return get_sub_part_concurrent(stream_id, max_sub_part_size, part_id, sub_part_id, to_ignore, v_data, metadata);
		}

		// *******************************************************************************************
		// As above, data must have room for max_sub_part_size bytes
		bool get_sub_part_concurrent(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, bool& last_sub_part, uint8_t* data, size_t& sub_part_size, uint64_t& metadata)
		{
			if (!check_stream(stream_id))
				return false;

			taken_sub_part_t taken;

			if (!take_sub_part(stream_id, max_sub_part_size, part_id, sub_part_id, last_sub_part, taken))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			sub_part_size = taken.size;

			if (!get_sub_part_concurrent_impl(taken, data, metadata))
			{
				set_err_code(ec_file_read);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		bool get_sub_part_concurrent(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, uint8_t* data, size_t& sub_part_size, uint64_t& metadata)
		{
			bool to_ignore;

			return get_sub_part_concurrent(stream_id, max_sub_part_size, part_id, sub_part_id, to_ignore, data, sub_part_size, metadata);
		}

		// *******************************************************************************************
		bool open_file_memory_mapped(const std::string& file_name, const bool reopen_mode, const size_t buffer_size = 32 << 20)
		{
			prepare_open();

			std::filesystem::path fp(file_name);

			if (!std::filesystem::exists(fp))
			{
				set_err_code(ec_file_open);
				return false;
			}
			
			if (reopen_mode)
				input = std::make_unique<refresh::io::input_file_memory_mapped_reopen>(file_name, buffer_size);
			else
				input = std::make_unique<refresh::io::input_file_memory_mapped>(file_name, buffer_size);

			return prepare();
		}

		// *******************************************************************************************
		bool close()
		{
			if (input)
			{
				bool r = input->close();
				input.reset();

				return r;
			}

			return true;
		}

		// *******************************************************************************************
		size_t get_stream_total_size(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			return get_stream_total_size_impl(stream_id);
		}

		// *******************************************************************************************
		std::vector<size_t> get_stream_total_sizes(const std::vector<int>& stream_ids)
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<size_t> ret;

			ret.reserve(stream_ids.size());

			for (const int sid : stream_ids)
				ret.emplace_back(get_stream_total_size_impl(sid));

			return ret;
		}

		// *******************************************************************************************
		size_t get_stream_data_size(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			return get_stream_data_size_impl(stream_id);
		}

		// *******************************************************************************************
		std::vector<size_t> get_stream_data_sizes(const std::vector<int>& stream_ids)
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<size_t> ret;

			ret.reserve(stream_ids.size());

			for (const int sid : stream_ids)
				ret.emplace_back(get_stream_data_size_impl(sid));

			return ret;
		}

		// *******************************************************************************************
		bool get_part_size(const int stream_id, size_t& size)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (get_part_size_impl(stream_id, size))
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}
		}
		// *******************************************************************************************
		bool get_part_size(const int stream_id, const int part_id, size_t& size)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			clear_err_code();

			if(get_part_size_impl(stream_id, part_id, size))
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_part_sizes(const std::vector<int>& stream_ids, std::vector<size_t>& sizes)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			auto n_items = stream_ids.size();

			sizes.resize(n_items);

			bool ret = true;

			for (size_t i = 0; i < n_items; ++i)
				if (!get_part_size_impl(stream_ids[i], sizes[i]))
				{
					set_err_code(ec_unknown_stream_part);
					return false;
				}

			clear_err_code();
			return ret;
		}

		// *******************************************************************************************
		bool get_part(const int stream_id, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			size_t size;
			if (!get_part_size_impl(stream_id, size))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			v_data.resize(size);

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_part_impl(stream_id, v_data.data(), metadata);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_parts(const std::vector<int>& stream_ids, std::vector<std::reference_wrapper<std::vector<uint8_t>>>& v_datas, std::vector<uint64_t>& metadatas)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			size_t no_streams = stream_ids.size();
			if (no_streams != v_datas.size() || no_streams != metadatas.size())
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			size_t size;

			std::vector<uint8_t*> datas;
			std::vector<size_t> data_sizes;

			datas.reserve(no_streams);
			data_sizes.reserve(no_streams);

			for (size_t i = 0; i < no_streams; ++i)
				if (get_part_size_impl(stream_ids[i], size))
				{
					v_datas.at(i).get().resize(size);
					datas.emplace_back(static_cast<uint8_t*>(v_datas.at(i).get().data()));
					data_sizes.emplace_back(size);
				}
				else
				{
					for (size_t j = 0; j < i; ++j)
						v_datas.at(j).get().clear();

					set_err_code(ec_unknown_stream_part);
					return false;
				}

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_parts_impl(stream_ids, datas, metadatas);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_part(const int stream_id, uint8_t* data, size_t& data_size, uint64_t& metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (!get_part_size_impl(stream_id, data_size))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_part_impl(stream_id, data, metadata);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_parts(const std::vector<int>& stream_ids, std::vector<uint8_t*> datas, std::vector<size_t>& data_sizes, std::vector<uint64_t>& metadatas)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			size_t no_streams = stream_ids.size();
			if (no_streams != datas.size() || no_streams != metadatas.size())
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			data_sizes.resize(no_streams);

			for (size_t i = 0; i < no_streams; ++i)
				if (!get_part_size_impl(stream_ids[i], data_sizes[i]))
				{
					set_err_code(ec_unknown_stream_part);
					return false;
				}

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_parts_impl(stream_ids, datas, metadatas);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_part(const int stream_id, const int part_id, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			size_t size;
			if (!get_part_size_impl(stream_id, part_id, size))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			v_data.resize(size);

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_part_impl(stream_id, part_id, v_data.data(), metadata);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_part(const int stream_id, const int part_id, uint8_t* data, size_t& data_size, uint64_t& metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (!get_part_size_impl(stream_id, part_id, data_size))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_part_impl(stream_id, part_id, data, metadata);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_sub_part(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, bool& last_sub_part, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (no_more_parts(stream_id))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			// max_sub_part_size may be much larger than the sub-part
			size_t sub_part_size = next_sub_part_size(stream_id, max_sub_part_size);
			v_data.resize(sub_part_size);

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_sub_part_impl(stream_id, max_sub_part_size, part_id, sub_part_id, last_sub_part, v_data.data(), sub_part_size, metadata);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				v_data.resize(sub_part_size);
				clear_err_code();
			}
			else
			{
				set_err_code(ec_file_read);
			}

			return ret;
		}

		// *******************************************************************************************
		bool get_sub_part(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, std::vector<uint8_t>& v_data, uint64_t& metadata)
		{
			bool to_ignore;

			return get_sub_part(stream_id, max_sub_part_size, part_id, sub_part_id, to_ignore, v_data, metadata);
		}

		// *******************************************************************************************
		bool get_sub_part(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, bool& last_part, uint8_t* v_data, size_t& sub_part_size, uint64_t& metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (no_more_parts(stream_id))
			{
				set_err_code(ec_unknown_stream_part);
				return false;
			}

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			bool ret = get_sub_part_impl(stream_id, max_sub_part_size, part_id, sub_part_id, last_part, v_data, sub_part_size, metadata);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			if (ret)
			{
				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_read);
				return false;
			}
		}

		// *******************************************************************************************
		bool get_sub_part(const int stream_id, const size_t max_sub_part_size, int& part_id, int& sub_part_id, uint8_t* v_data, size_t& sub_part_size, uint64_t& metadata)
		{
			bool to_ignore;

			return get_sub_part(stream_id, max_sub_part_size, part_id, sub_part_id, to_ignore, v_data, sub_part_size, metadata);
		}

		// *******************************************************************************************
		bool get_excerpt(const int stream_id, const size_t max_excerpt_size, const size_t offset, std::vector<uint8_t>& v_data)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			v_data.resize(max_excerpt_size);
			size_t excerpt_size;

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			const uint64_t code = get_excerpt_impl(stream_id, max_excerpt_size, offset, v_data.data(), excerpt_size);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			v_data.resize(excerpt_size);

			set_err_code(code);
			return code == ec_ok;
		}

		// *******************************************************************************************
		bool get_excerpt(const int stream_id, const size_t max_excerpt_size, const size_t offset, uint8_t* v_data, size_t& excerpt_size)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (!input->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			const uint64_t code = get_excerpt_impl(stream_id, max_excerpt_size, offset, v_data, excerpt_size);

			if (!input->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			set_err_code(code);
			return code == ec_ok;
		}

		// *******************************************************************************************
		bool rewind(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			return rewind_impl(stream_id);
		}

		// *******************************************************************************************
		bool rewind(const std::vector<int>& stream_ids)
		{
			std::lock_guard<std::mutex> lck(mtx);

			for (auto x : stream_ids)
				if (x < 0 || static_cast<size_t>(x) >= v_streams.size())
					return false;

			bool r = true;

			for (auto stream_id : stream_ids)
				r &= rewind_impl(stream_id);

			return r;
		}

		// *******************************************************************************************
		bool rewind_all()
		{
			std::lock_guard<std::mutex> lck(mtx);

			for (size_t i = 0; i < v_streams.size(); ++i)
				rewind_impl((int)i);

			return true;
		}

		// *******************************************************************************************
		size_t get_stream_metadata(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return 0;

			clear_err_code();
			return v_streams[stream_id].metadata;
		}

		// *******************************************************************************************
		std::string get_stream_name(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (stream_id < 0 || (size_t)stream_id >= v_streams.size())
				return "";

			return v_streams[stream_id].stream_name;
		}

		// *******************************************************************************************
		// Offset of a part in the file (e.g., to copy parts to another archive in their file order)
		size_t get_part_offset(const int stream_id, const size_t part_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return 0;

			if (part_id >= no_parts_impl(stream_id))
			{
				set_err_code(ec_unknown_stream_part);
				return 0;
			}

			clear_err_code();
			return part_at(stream_id, part_id).offset;
		}

		// *******************************************************************************************
		size_t get_no_parts(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (stream_id < 0 || (size_t)stream_id >= v_streams.size())
				return 0;

			return no_parts_impl(stream_id);
		}

		// *******************************************************************************************
		void list_streams(std::vector<stream_t>& _v_streams)
		{
			std::lock_guard<std::mutex> lck(mtx);

			_v_streams.clear();
			_v_streams.reserve(v_streams.size());

			for (size_t i = 0; i < v_streams.size(); ++i)
			{
				const auto& s = v_streams[i];
				_v_streams.emplace_back(s.stream_name, s.cur_id, s.metadata, s.total_size, s.data_size);
				_v_streams.back().parts.assign(v_parts.begin() + v_parts_begin[i], v_parts.begin() + v_parts_begin[i + 1]);

				auto p = m_sub_parts.find((int)i);
				if (p != m_sub_parts.end())
				{
					_v_streams.back().sub_part_id = p->second.id;
					_v_streams.back().sub_part_offset = p->second.offset;
					_v_streams.back().sub_part_metadata_size = p->second.metadata_size;
					_v_streams.back().sub_part_metadata = p->second.metadata;
				}
			}
		}

		// *******************************************************************************************
		std::vector<std::string> get_params_string()
		{
			std::vector<std::string> info;

			info.push_back(params.str_archive_version + ": " + std::to_string(params.archive_version));
			info.push_back(params.str_parts_metadata_empty + ": " + (params.parts_metadata_empty ? "true" : "false"));
			info.push_back(params.str_parts_metadata_fixed_size + ": " + (params.parts_metadata_fixed_size ? "true" : "false"));

			return info;
		}
	};
}