#pragma once

#include <atomic>
#include <memory>

#include "archive_common.h"
#include "output_stdout_memory.h"
#include "output_file_buffered.h"
#include "output_file_unbuffered.h"
#include "output_file_memory_mapped.h"
#include "output_file_low_level.h"

namespace refresh
{
	class archive_output : public archive_common
	{
	protected:
		std::vector<std::vector<part_t>> vv_parts;		// parts of stream i (v_streams[i])

	private:
		std::unique_ptr<refresh::io::output_common> output;
		size_t f_offset{};

		// The object may be used for many archives, one after another. Streams may be registered also before open_*(),
		// so the descriptions of the previous archive are removed by the first registration or open_*() after close().
		bool archive_opened{};			// open_*() succeeded: the descriptions belong to the archive in output
		bool archive_closed{};			// close() was called for it

		// *******************************************************************************************
		void reset_streams()
		{
			v_streams.clear();
			vv_parts.clear();
			rm_streams.clear();
			vn_streams.clear();
			m_buffer.clear();
			f_offset = 0;

			archive_opened = false;
			archive_closed = false;
		}

		// *******************************************************************************************
		size_t serialize_params()
		{
			size_t params_size = 0;
			size_t nb = 0;

			std::map<std::string, uint64_t> dict;

			dict.emplace(params.str_archive_version, (uint64_t)params.archive_version);
			dict.emplace(params.str_parts_metadata_fixed_size, (uint64_t)params.parts_metadata_fixed_size);
			dict.emplace(params.str_parts_metadata_empty, (uint64_t)params.parts_metadata_empty);

			params_size += (nb = write(dict.size()));
			if (nb == 0)	return 0;

			for (const auto& par : dict)
			{
				params_size += (nb = write(par.first));
				if (nb == 0)	return 0;

				params_size += (nb = write(par.second));
				if (nb == 0)	return 0;
			}

			return params_size;
		}

		// *******************************************************************************************
		bool serialize()
		{
			size_t footer_size = 0;
			size_t nb = 0;

			// Store stream part offsets
			footer_size += (nb = write(v_streams.size()));
			if (nb == 0)	return 0;

			for (size_t i = 0; i < v_streams.size(); ++i)
			{
				auto& stream = v_streams[i];
				size_t p = footer_size;

				footer_size += (nb = write(stream.stream_name));
				if (nb == 0)	return 0;
				footer_size += (nb = write(vv_parts[i].size()));
				if (nb == 0)	return 0;
				footer_size += (nb = write(stream.metadata));
				if (nb == 0)	return 0;

				for (auto& part : vv_parts[i])
				{
					footer_size += (nb = write(part.offset));
					if (nb == 0)	return 0;
					footer_size += (nb = write(part.size));
					if (nb == 0)	return 0;
				}

				stream.total_size += footer_size - p;
			}

			// Optional params dictionary (not stored for archive_version 1, so v1 archives stay identical to the legacy format)
			if (params.archive_version > 1)
			{
				footer_size += (nb = serialize_params());
				if (nb == 0)	return 0;
			}

			nb = write_fixed(footer_size);
			if (nb == 0)	return 0;

			return true;
		}

		// *******************************************************************************************
		template<typename T>
		size_t write_fixed(const T x)
		{
			if (output->write_uint(static_cast<uint64_t>(x), 8) != 8)
				return 0;

			return 8;
		}

		// *******************************************************************************************
		template<typename T>
		size_t write(const T _x)
		{
			uint8_t no_bytes = 0;
			uint64_t x = static_cast<uint64_t>(_x);

			for (size_t tmp = x; tmp; tmp >>= 8)
				++no_bytes;

			if (!output->put(no_bytes))
				return 0;

			for (int i = no_bytes; i; --i)
				if (!output->put((x >> ((i - 1) * 8)) & 0xff))
					return 0;

			return no_bytes + 1;
		}

		// *******************************************************************************************
		size_t write(const std::string& s)
		{
			if (output->write((uint8_t*)s.c_str(), s.size()) != s.size())
				return 0;
			if (!output->put(0))
				return 0;

			return s.size() + 1;
		}

		// *******************************************************************************************
		int register_stream_impl(const std::string& stream_name)
		{
			// "@<num>" is the name of a numbered stream
			const std::size_t num = get_num_from_stream_name(stream_name);
			if (num != empty_stream_id)
				return register_stream_impl(num);

			if (archive_closed)
				reset_streams();

			// Before adding new stream check if stream_name is already registered
			auto p = rm_streams.find(stream_name);
			if (p != rm_streams.end())
				return (int)p->second;

			int id = (int)v_streams.size();

			v_streams.emplace_back();
			vv_parts.emplace_back();

			v_streams.back().cur_id = 0;
			v_streams.back().stream_name = stream_name;
			v_streams.back().metadata = 0;
			v_streams.back().total_size = 0;
			v_streams.back().data_size = 0;

			rm_streams[stream_name] = id;

			return id;
		}

		// *******************************************************************************************
		int register_stream_impl(const std::size_t stream_num)
		{
			if (archive_closed)
				reset_streams();

			if (stream_num >= vn_streams.size())
				vn_streams.resize(stream_num * 3 / 2 + 16, empty_stream_id);

			if(vn_streams[stream_num] != empty_stream_id)
				return (int)vn_streams[stream_num];

			int id = (int)v_streams.size();

			v_streams.emplace_back();
			vv_parts.emplace_back();

			v_streams.back().cur_id = 0;
			v_streams.back().stream_name = prepare_num_stream_name(stream_num);
			v_streams.back().metadata = 0;
			v_streams.back().total_size = 0;
			v_streams.back().data_size = 0;

			vn_streams[stream_num] = id;

			return id;
		}

		// *******************************************************************************************
		bool add_part_impl(const int stream_id, const uint8_t* data, const size_t data_size, const uint64_t metadata)
		{
			size_t nb = 0;

			vv_parts[stream_id].emplace_back(f_offset, data_size);

			if (params.parts_metadata_empty)
				;
			else if (params.parts_metadata_fixed_size)
			{
				f_offset += (nb = write_fixed(metadata));
				if (nb == 0)	return false;
			}
			else
			{
				f_offset += (nb = write(metadata));
				if (nb == 0)	return false;
			}

			if (output->write(data, data_size) != data_size)
				return false;

			f_offset += data_size;

			v_streams[stream_id].total_size += f_offset - vv_parts[stream_id].back().offset;
			v_streams[stream_id].data_size += data_size;

			return true;
		}

		// *******************************************************************************************
		// All buffers are stored one after another as a single part
		bool add_part_impl(const int stream_id, const std::vector<const uint8_t*>& datas, const std::vector<size_t>& data_sizes, const uint64_t metadata)
		{
			size_t nb = 0;
			size_t total_data_size = 0;

			for (const auto data_size : data_sizes)
				total_data_size += data_size;

			vv_parts[stream_id].emplace_back(f_offset, total_data_size);

			if (params.parts_metadata_empty)
				;
			else if (params.parts_metadata_fixed_size)
			{
				f_offset += (nb = write_fixed(metadata));
				if (nb == 0)	return false;
			}
			else
			{
				f_offset += (nb = write(metadata));
				if (nb == 0)	return false;
			}

			for (size_t i = 0; i < datas.size(); ++i)
				if (output->write(datas[i], data_sizes[i]) != data_sizes[i])
					return false;

			f_offset += total_data_size;

			v_streams[stream_id].total_size += f_offset - vv_parts[stream_id].back().offset;
			v_streams[stream_id].data_size += total_data_size;

			return true;
		}

		// *******************************************************************************************
		// Id of a part returned by add_part_prepare() (stream_id is already checked)
		bool check_part(const int stream_id, const int part_id)
		{
			if (part_id >= 0 && static_cast<size_t>(part_id) < vv_parts[stream_id].size())
				return true;

			set_err_code(ec_unknown_stream_part);
			return false;
		}

		// *******************************************************************************************
		int add_part_prepare_impl(const int stream_id)
		{
			vv_parts[stream_id].push_back(part_t(0, 0));

			return static_cast<int>(vv_parts[stream_id].size()) - 1;
		}

		// *******************************************************************************************
		bool add_part_complete_impl(const int stream_id, const int part_id, const std::vector<uint8_t>& v_data, const uint64_t metadata = 0)
		{
			size_t nb = 0;

			vv_parts[stream_id][part_id] = part_t(f_offset, v_data.size());

			if (params.parts_metadata_empty)
				;
			else if (params.parts_metadata_fixed_size)
			{
				f_offset += (nb = write_fixed(metadata));
				if (nb == 0)	return false;
			}
			else
			{
				f_offset += (nb = write(metadata));
				if (nb == 0)	return false;
			}

			if(output->write(v_data.data(), v_data.size()) != v_data.size())
				return false;

			f_offset += v_data.size();

			v_streams[stream_id].total_size += f_offset - vv_parts[stream_id][part_id].offset;
			v_streams[stream_id].data_size += v_data.size();

			return true;
		}

		// *******************************************************************************************
		bool flush_out_buffers_imp()
		{
			for (auto& x : m_buffer)
				for (auto& y : x.second)
					if (!add_part_impl(x.first, y.first.data(), y.first.size(), y.second))
						return false;

			m_buffer.clear();

			return true;
		}

		// *******************************************************************************************
		bool open_check()
		{
			if (archive_opened)
				reset_streams();

			if (!output->opened())
			{
				set_err_code(ec_file_open);
				return false;
			}

			archive_opened = true;

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// Must be called at the beginning of each open_*()
		bool prepare_open(const params_t& _params)
		{
			forget_err_codes();

			if (!_params.verify())
			{
				set_err_code(ec_archive_params);
				return false;
			}

			return true;
		}

	public:
		// *******************************************************************************************
		archive_output() : archive_common()
		{}

		// *******************************************************************************************
		bool open_memory(std::vector<uint8_t>& data, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			output = std::make_unique<refresh::io::output_memory>(data);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_stdout_unbuffered(const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			output = std::make_unique<refresh::io::output_stdout>();
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_stdout_buffered(const size_t buffer_size = 1 << 20, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			output = std::make_unique<refresh::io::output_stdout_buffered>(buffer_size);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_file_unbuffered(const std::string& file_name, const bool reopen_mode, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			if(reopen_mode)
				output = std::make_unique<refresh::io::output_file_unbuffered_reopen>(file_name);
			else
				output = std::make_unique<refresh::io::output_file_unbuffered>(file_name);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_file_buffered(const std::string& file_name, const bool reopen_mode, const size_t buffer_size = 32 << 20, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			if (reopen_mode)
				output = std::make_unique<refresh::io::output_file_buffered_reopen>(file_name, buffer_size);
			else
				output = std::make_unique<refresh::io::output_file_buffered>(file_name, buffer_size);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_file_memory_mapped(const std::string& file_name, const bool reopen_mode, const size_t buffer_size = 32 << 20, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			if (reopen_mode)
				output = std::make_unique<refresh::io::output_file_memory_mapped_reopen>(file_name, buffer_size);
			else
				output = std::make_unique<refresh::io::output_file_memory_mapped>(file_name, buffer_size);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_file_low_level(const std::string& file_name, const size_t buffer_size = 32 << 20, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			output = std::make_unique<refresh::io::output_file_low_level>(file_name, buffer_size);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool open_file_low_level_threaded(const std::string& file_name, const size_t buffer_size = 32 << 20, const size_t queue_size = 8, const params_t& _params = params_t())
		{
			if (!prepare_open(_params))
				return false;

			output = std::make_unique<refresh::io::output_file_low_level_threaded>(file_name, buffer_size, queue_size);
			params = _params;

			return open_check();
		}

		// *******************************************************************************************
		bool close()
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (output)
			{
				archive_closed = archive_opened;

				if (!output->start_transaction())
				{
					set_err_code(ec_file_write);
					return false;
				}
				// Buffered parts are written inside the transaction (reopen-mode outputs have the file open only then)
				if (!flush_out_buffers_imp())
				{
					set_err_code(ec_file_write);
					return false;
				}
				if (!serialize())
				{
					set_err_code(ec_file_write);
					return false;
				}
				if (!output->stop_transaction())
				{
					set_err_code(ec_file_write);
					return false;
				}
				if (!output->close())
				{
					set_err_code(ec_file_close);
					return false;
				}

				clear_err_code();
				return true;
			}
			else
			{
				set_err_code(ec_file_open);
				return false;
			}
		}

		// *******************************************************************************************
		int register_stream(const std::string& stream_name)
		{
			std::lock_guard<std::mutex> lck(mtx);

			return register_stream_impl(stream_name);
		}

		// *******************************************************************************************
		int register_stream_unsafe(const std::string& stream_name)
		{
			return register_stream_impl(stream_name);
		}

		// *******************************************************************************************
		int register_stream(const std::size_t stream_num)
		{
			std::lock_guard<std::mutex> lck(mtx);

			return register_stream_impl(stream_num);
		}

		// *******************************************************************************************
		int register_stream_unsafe(const std::size_t stream_num)
		{
			return register_stream_impl(stream_num);
		}

		// *******************************************************************************************
		std::vector<int> register_streams(const std::vector<std::string>& stream_names)
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<int> ret;

			ret.reserve(stream_names.size());

			for (const auto& sn : stream_names)
				ret.emplace_back(register_stream_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		std::vector<int> register_streams_unsafe(const std::vector<std::string>& stream_names)
		{
			std::vector<int> ret;

			ret.reserve(stream_names.size());

			for (const auto& sn : stream_names)
				ret.emplace_back(register_stream_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		std::vector<int> register_streams(const std::vector<std::size_t>& stream_nums)
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<int> ret;

			ret.reserve(stream_nums.size());

			for (const auto sn : stream_nums)
				ret.emplace_back(register_stream_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		std::vector<int> register_streams_unsafe(const std::vector<std::size_t>& stream_nums)
		{
			std::vector<int> ret;

			ret.reserve(stream_nums.size());

			for (const auto& sn : stream_nums)
				ret.emplace_back(register_stream_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		bool add_part(const int stream_id, const std::vector<uint8_t>& v_data, const uint64_t metadata = 0)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!add_part_impl(stream_id, v_data.data(), v_data.size(), metadata))
			{
				set_err_code(ec_file_write);
				return false;
			}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		bool add_part(const int stream_id, const uint8_t* data, const size_t data_size, const uint64_t metadata = 0)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!add_part_impl(stream_id, data, data_size, metadata))
			{
				set_err_code(ec_file_write);
				return false;
			}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// Adds a single part that consists of all buffers, one after another (add_parts makes a separate part of each buffer)
		bool add_part(const int stream_id, const std::vector<const uint8_t*>& datas, const std::vector<size_t>& data_sizes, const uint64_t metadata = 0)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (datas.size() != data_sizes.size())
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!add_part_impl(stream_id, datas, data_sizes, metadata))
			{
				set_err_code(ec_file_write);
				return false;
			}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// metadatas can be empty!
		bool add_parts(const std::vector<int>& stream_ids, const std::vector<std::reference_wrapper<std::vector<uint8_t>>>& v_datas, const std::vector<uint64_t>& metadatas)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			auto n_items = stream_ids.size();

			if (v_datas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!metadatas.empty() && metadatas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			for (size_t i = 0; i < n_items; ++i)
				if (!add_part_impl(stream_ids[i], v_datas.at(i).get().data(), v_datas.at(i).get().size(), metadatas.empty() ? 0 : metadatas[i]))
				{
					set_err_code(ec_file_write);
					return false;
				}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// metadatas can be empty!
		bool add_parts(const std::vector<int>& stream_ids, const std::vector<uint8_t*>& datas, const std::vector<size_t> data_sizes, const std::vector<uint64_t>& metadatas)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			auto n_items = stream_ids.size();

			if (datas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (data_sizes.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!metadatas.empty() && metadatas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			for (size_t i = 0; i < n_items; ++i)
				if (!add_part_impl(stream_ids[i], datas[i], data_sizes[i], metadatas.empty() ? 0 : metadatas[i]))
				{
					set_err_code(ec_file_write);
					return false;
				}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		int add_part_prepare(const int stream_id)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return -1;

			return add_part_prepare_impl(stream_id);
		}

		// *******************************************************************************************
		std::vector<int> add_parts_prepare(const std::vector<int>& stream_ids)
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<int> ret;

			ret.reserve(stream_ids.size());

			for (const auto sid : stream_ids)
				ret.emplace_back(check_stream(sid) ? add_part_prepare_impl(sid) : -1);

			return ret;
		}

		// *******************************************************************************************
		bool add_part_complete(const int stream_id, const int part_id, const std::vector<uint8_t>& v_data, const uint64_t metadata = 0)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			if (!check_part(stream_id, part_id))
				return false;

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!add_part_complete_impl(stream_id, part_id, v_data, metadata))
			{
				set_err_code(ec_file_write);
				return false;
			}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		// metadatas can be empty
		bool add_parts_complete(const std::vector<int>& stream_ids, const std::vector<int>& part_ids, const std::vector<std::reference_wrapper<std::vector<uint8_t>>>& v_datas, const std::vector<uint64_t>& metadatas)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			auto n_items = stream_ids.size();

			if (part_ids.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (v_datas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!metadatas.empty() && metadatas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			for (size_t i = 0; i < n_items; ++i)
				if (!check_part(stream_ids[i], part_ids[i]))
					return false;

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			for (size_t i = 0; i < n_items; ++i)
				if (!add_part_complete_impl(stream_ids[i], part_ids[i], v_datas.at(i), metadatas.empty() ? 0 : metadatas[i]))
				{
					set_err_code(ec_file_write);
					return false;
				}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		bool add_part_buffered(const int stream_id, const std::vector<uint8_t>& v_data, const uint64_t metadata = 0)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return false;

			m_buffer[stream_id].emplace_back(v_data, metadata);

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		bool add_parts_buffered(const std::vector<int>& stream_ids, const std::vector<std::reference_wrapper<std::vector<uint8_t>>>& v_datas, const std::vector<uint64_t>& metadatas)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_streams(stream_ids))
				return false;

			auto n_items = stream_ids.size();

			if (v_datas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			if (!metadatas.empty() && metadatas.size() != n_items)
			{
				set_err_code(ec_wrong_part_desc);
				return false;
			}

			for (size_t i = 0; i < n_items; ++i)
				m_buffer[stream_ids[i]].emplace_back(v_datas.at(i), metadatas.empty() ? 0 : metadatas[i]);

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		bool flush_out_buffers()
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!output->start_transaction())
			{
				set_err_code(ec_file_open);
				return false;
			}

			if (!flush_out_buffers_imp())
			{
				set_err_code(ec_file_write);
				return false;
			}

			if (!output->stop_transaction())
			{
				set_err_code(ec_file_close);
				return false;
			}

			clear_err_code();
			return true;
		}

		// *******************************************************************************************
		void set_stream_metadata(const int stream_id, const uint64_t metadata)
		{
			std::lock_guard<std::mutex> lck(mtx);

			if (!check_stream(stream_id))
				return;

			clear_err_code();
			v_streams[stream_id].metadata = metadata;
		}
	};
}