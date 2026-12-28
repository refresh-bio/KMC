#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <vector>
#include <map>
#include <string>
#include <thread>
#include <mutex>
#include <functional>
#include <cinttypes>
#include <atomic>
#include <unordered_map>
#include <string_view>
#include <limits>
#include <type_traits>
#include <utility>

#include "../../common/lib/prefetch.h"

namespace refresh
{
	const uint32_t REFRESH_BUILD_ARCHIVE = 3;

	namespace archive_details
	{
		// Codes of the failed operations of one thread: for each archive the code of its last operation, only if it
		// failed. Usually empty. The oldest entry is lost if there are too many of them.
		// Must be an aggregate without initializers and with a trivial destructor: archives can be used (and destroyed)
		// also when the thread_local objects of the thread do not exist any more, e.g., static archives.
		struct thread_errors_t
		{
			static constexpr std::size_t max_size = 64;

			struct entry_t
			{
				uint64_t archive_id;
				uint64_t code;
			};

			std::size_t size;
			entry_t entries[max_size];			// from the oldest one

			uint64_t get(const uint64_t archive_id) const
			{
				for (std::size_t i = size; i > 0; --i)
					if (entries[i - 1].archive_id == archive_id)
						return entries[i - 1].code;

				return 0;
			}

			void remove(const uint64_t archive_id)
			{
				for (std::size_t i = 0; i < size; ++i)
					if (entries[i].archive_id == archive_id)
					{
						std::copy(entries + i + 1, entries + size, entries + i);
						--size;
						return;
					}
			}

			void add(const uint64_t archive_id, const uint64_t code)
			{
				remove(archive_id);

				if (size == max_size)
				{
					std::copy(entries + 1, entries + size, entries);
					--size;
				}

				entries[size++] = entry_t{ archive_id, code };
			}
		};

		static_assert(std::is_trivially_destructible_v<thread_errors_t>);
	}

	class archive_input; //forward declaration for friendness
	class archive_output; //forward declaration for friendness
	class archive_common
	{
	public:
		// Codes returned by err_status()
		static constexpr uint64_t ec_ok = 0;
		static constexpr uint64_t ec_file_open = 101;
		static constexpr uint64_t ec_file_close = 102;
		static constexpr uint64_t ec_file_write = 103;
		static constexpr uint64_t ec_file_read = 104;
		static constexpr uint64_t ec_archive_params = 105;
		static constexpr uint64_t ec_wrong_part_desc = 201;
		static constexpr uint64_t ec_unknown_stream = 301;
		static constexpr uint64_t ec_unknown_stream_part = 302;
		static constexpr uint64_t ec_excerpt_truncated = 303;		// not a failure: the part ended before the end of the excerpt

		struct part_t {
			size_t offset;
			size_t size;

			part_t() : offset(0), size(0)
			{};

			part_t(size_t _offset, size_t _size) : offset(_offset), size(_size)
			{};
		};

		struct stream_t {
			std::string stream_name;
			size_t cur_id;
			uint64_t metadata;
			size_t total_size;
			size_t data_size;
			std::vector<part_t> parts;
			size_t sub_part_id;
			size_t sub_part_offset;
			size_t sub_part_metadata_size;
			uint64_t sub_part_metadata;

			stream_t() :
				stream_name(""),
				cur_id(0),
				metadata(0),
				total_size(0),
				data_size(0),
				sub_part_id(0),
				sub_part_offset(0),
				sub_part_metadata_size(0),
				sub_part_metadata(0)
			{}

			stream_t(const std::string& stream_name, size_t cur_id, uint64_t metadata, size_t total_size, size_t data_size) :
				stream_name(stream_name),
				cur_id(cur_id),
				metadata(metadata),
				total_size(total_size),
				data_size(data_size),
				sub_part_id(0),
				sub_part_offset(0),
				sub_part_metadata_size(0),
				sub_part_metadata(0)
			{}

			stream_t(const stream_t&) = default;
			stream_t(stream_t&&) = default;

			stream_t& operator=(const stream_t&) = default;
			stream_t& operator=(stream_t&&) = default;
		};

		struct params_t
		{
			friend class archive_input;
			friend class archive_output;

			uint64_t archive_version = 1;
			bool parts_metadata_fixed_size = false;
			bool parts_metadata_empty = false;

			static const inline std::string str_archive_version = "archive_version";
			static const inline std::string str_parts_metadata_fixed_size = "parts_metadata_fixed_size";
			static const inline std::string str_parts_metadata_empty = "parts_metadata_empty";

		protected:
			// Internal method (only for archive* classes) to check if the parameters are consistent
			bool verify() const
			{
				if (archive_version == 1)
				{
					return (parts_metadata_empty == false) && (parts_metadata_fixed_size == false);
				}
				else if (archive_version == 2)
				{
					return true;
				}
				else return false;
			}
		} params;

	protected:
		// Internal stream description (64 B). The parts are kept by the derived classes: archive_input in one flat
		// array for all streams, archive_output in a vector per stream; the state of sequential sub-part reads is kept
		// by archive_input only for streams read in this way. stream_t (with parts) is built only by list_streams().
		struct stream_info_t {
			std::string stream_name;
			size_t cur_id{};
			uint64_t metadata{};
			size_t total_size{};
			size_t data_size{};
		};

		std::map<int, std::vector<std::pair<std::vector<uint8_t>, uint64_t>>> m_buffer;
		std::vector<stream_info_t> v_streams;
		mutable std::unordered_map<std::string, size_t> rm_streams;

		// Lazy stream map (input): names accepted by lazy_filter are not put into rm_streams when the archive is
		// opened; the map is completed on the first lookup that misses (or by build_stream_index()).
		std::function<bool(const std::string&)> lazy_filter;
		mutable std::atomic<bool> lazy_pending{ false };
		size_t lazy_count{};			// number of streams skipped by lazy_filter

		// Index of the lazy streams: open addressing (linear probing) table of stream ids (positions in v_streams),
		// names are compared with v_streams[id].stream_name. No nodes and no copies of names, so it is built and
		// released much faster than rm_streams for millions of streams (AGC: one stream per group).
		static constexpr uint32_t lazy_empty = std::numeric_limits<uint32_t>::max();
		mutable std::vector<uint32_t> lazy_table;
		mutable size_t lazy_mask{};
		
		const std::size_t empty_stream_id = static_cast<size_t>(-1);

		// Names "@<num>" with larger numbers are handled as ordinary names (vn_streams would be too large)
		static constexpr std::size_t max_indexed_stream_num = 1ull << 28;
		std::vector<std::size_t> vn_streams;

		std::mutex mtx;

	private:
		// Error codes are separate for each thread and each archive: err_status() gives the result of the last operation
		// of the calling thread. Archives are recognized by numbers that are never used again (unlike addresses).
		static inline std::atomic<uint64_t> next_archive_id{ 0 };
		static inline thread_local archive_details::thread_errors_t thread_errors;

		std::atomic<uint64_t> archive_id{ next_archive_id.fetch_add(1, std::memory_order_relaxed) };

	protected:
		// *******************************************************************************************
		void set_err_code(const uint64_t code)
		{
			if (code == ec_ok)
				clear_err_code();
			else
				thread_errors.add(archive_id.load(std::memory_order_relaxed), code);
		}

		// *******************************************************************************************
		// Usually checks only that there are no errors of this thread
		void clear_err_code()
		{
			if (thread_errors.size)
				thread_errors.remove(archive_id.load(std::memory_order_relaxed));
		}

		// *******************************************************************************************
		// Must be called at the beginning of each open_*(): codes of the previous archive are forgotten in all threads
		void forget_err_codes()
		{
			clear_err_code();
			archive_id.store(next_archive_id.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
		}

		// *******************************************************************************************
		// Ids given by the user, e.g., -1 returned by get_stream_id() for an unknown name
		bool check_stream(const int stream_id)
		{
			if (stream_id >= 0 && static_cast<size_t>(stream_id) < v_streams.size())
				return true;

			set_err_code(ec_unknown_stream);
			return false;
		}

		// *******************************************************************************************
		bool check_streams(const std::vector<int>& stream_ids)
		{
			for (const int stream_id : stream_ids)
				if (!check_stream(stream_id))
					return false;

			return true;
		}

		// *******************************************************************************************
		std::string prepare_num_stream_name(const std::size_t num) const
		{
			return "@" + std::to_string(num);
		}

		// *******************************************************************************************
		// Numbered streams have names "@<num>" (decimal, no leading zeros); other names starting with '@' are ordinary
		bool is_num_stream_name(const std::string &name) const
		{
			return get_num_from_stream_name(name) != empty_stream_id;
		}

		// *******************************************************************************************
		std::size_t get_num_from_stream_name(const std::string& stream_name) const
		{
			if (stream_name.size() < 2 || stream_name[0] != '@')
				return empty_stream_id;

			if (stream_name[1] == '0' && stream_name.size() > 2)
				return empty_stream_id;

			std::size_t num = 0;

			for (std::size_t i = 1; i < stream_name.size(); ++i)
			{
				const char c = stream_name[i];
				if (c < '0' || c > '9')
					return empty_stream_id;

				num = num * 10 + static_cast<std::size_t>(c - '0');
				if (num >= max_indexed_stream_num)
					return empty_stream_id;
			}

			return num;
		}

		// *******************************************************************************************
		static size_t lazy_hash(const std::string& name)
		{
			return std::hash<std::string_view>()(std::string_view(name));
		}

		// *******************************************************************************************
		// Builds the index of the streams skipped by lazy_filter (caller must have exclusive access)
		void build_lazy_index_impl() const
		{
			if (!lazy_pending.load(std::memory_order_acquire))
				return;

			if (v_streams.size() >= lazy_empty)
			{
				// Ids do not fit in the table: index the lazy streams in rm_streams
				rm_streams.reserve(2 * (rm_streams.size() + lazy_count));
				for (size_t i = 0; i < v_streams.size(); ++i)
				{
					const auto& name = v_streams[i].stream_name;
					if (!is_num_stream_name(name) && lazy_filter && lazy_filter(name))
						rm_streams[name] = i;
				}

				lazy_pending.store(false, std::memory_order_release);
				return;
			}

			size_t cap = 16;
			while (cap < 2 * lazy_count)
				cap *= 2;

			lazy_table.assign(cap, lazy_empty);
			lazy_mask = cap - 1;

			// Streams are inserted from the last one, so for a duplicated name the probe finds the stream with the
			// largest id first (as rm_streams[name] = i in id order). Hashes are computed in chunks to prefetch
			// table cells ahead of the insertions.
			constexpr size_t chunk = 1 << 16;
			constexpr size_t pf_dist = 16;
			std::vector<std::pair<size_t, uint32_t>> v_hashes;
			v_hashes.reserve(chunk);

			size_t i = v_streams.size();
			while (i > 0)
			{
				v_hashes.clear();
				for (; i > 0 && v_hashes.size() < chunk; --i)
				{
					const auto& name = v_streams[i - 1].stream_name;
					if (!is_num_stream_name(name) && lazy_filter && lazy_filter(name))
						v_hashes.emplace_back(lazy_hash(name) & lazy_mask, (uint32_t)(i - 1));
				}

				for (size_t j = 0; j < v_hashes.size(); ++j)
				{
					if (j + pf_dist < v_hashes.size())
						prefetch_t0(lazy_table.data() + v_hashes[j + pf_dist].first);

					size_t pos = v_hashes[j].first;
					while (lazy_table[pos] != lazy_empty)
						pos = (pos + 1) & lazy_mask;
					lazy_table[pos] = v_hashes[j].second;
				}
			}

			lazy_pending.store(false, std::memory_order_release);
		}

		// *******************************************************************************************
		int find_lazy_impl(const std::string& stream_name) const
		{
			if (lazy_table.empty())
				return -1;

			for (size_t pos = lazy_hash(stream_name) & lazy_mask; lazy_table[pos] != lazy_empty; pos = (pos + 1) & lazy_mask)
				if (v_streams[lazy_table[pos]].stream_name == stream_name)
					return (int)lazy_table[pos];

			return -1;
		}

		// *******************************************************************************************
		int get_stream_id_impl(const std::string& stream_name) const
		{
			const std::size_t num = get_num_from_stream_name(stream_name);
			if (num != empty_stream_id)
				return get_stream_id_impl(num);

			auto p = rm_streams.find(stream_name);
			if (p != rm_streams.end())
				return (int)p->second;

			if (lazy_pending.load(std::memory_order_acquire))
			{
				if (!lazy_filter || !lazy_filter(stream_name))
					return -1;			// not a lazy name (and not in rm_streams)

				build_lazy_index_impl();

				p = rm_streams.find(stream_name);
				if (p != rm_streams.end())
					return (int)p->second;
			}

			return find_lazy_impl(stream_name);
		}

		// *******************************************************************************************
		int get_stream_id_impl(const std::size_t stream_num) const
		{
			if(stream_num < vn_streams.size())
				return (int)vn_streams[stream_num];

			if (stream_num >= max_indexed_stream_num)
				return get_stream_id_impl(prepare_num_stream_name(stream_num));

			return -1;
		}

	public:
		archive_common()
		{
			rm_streams.max_load_factor(1.0);
		}

		// *******************************************************************************************
		~archive_common()
		{
			clear_err_code();		// codes in other threads stay, but nobody will use this archive_id again
		}

		// *******************************************************************************************
		int get_stream_id(const std::string& stream_name) 
		{
			std::lock_guard<std::mutex> lck(mtx);

			return get_stream_id_impl(stream_name);
		}

		// *******************************************************************************************
		int get_stream_id_unsafe(const std::string& stream_name) 
		{
			return get_stream_id_impl(stream_name);
		}

		// *******************************************************************************************
		std::vector<int> get_stream_ids(const std::vector<std::string>& stream_names) 
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<int> ret;

			ret.reserve(stream_names.size());

			for (const auto& sn : stream_names)
				ret.emplace_back(get_stream_id_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		std::vector<int> get_stream_ids_unsafe(const std::vector<std::string>& stream_names) 
		{
			std::vector<int> ret;

			ret.reserve(stream_names.size());

			for (const auto& sn : stream_names)
				ret.emplace_back(get_stream_id_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		int get_stream_id(const std::size_t& stream_num) 
		{
			std::lock_guard<std::mutex> lck(mtx);

			return get_stream_id_impl(stream_num);
		}

		// *******************************************************************************************
		int get_stream_id_unsafe(const std::size_t& stream_num) 
		{
			return get_stream_id_impl(stream_num);
		}

		// *******************************************************************************************
		std::vector<int> get_stream_ids(const std::vector<std::size_t>& stream_nums) 
		{
			std::lock_guard<std::mutex> lck(mtx);

			std::vector<int> ret;

			ret.reserve(stream_nums.size());

			for (const auto sn : stream_nums)
				ret.emplace_back(get_stream_id_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		std::vector<int> get_stream_ids_unsafe(const std::vector<std::size_t>& stream_nums) 
		{
			std::vector<int> ret;

			ret.reserve(stream_nums.size());

			for (const auto sn : stream_nums)
				ret.emplace_back(get_stream_id_impl(sn));

			return ret;
		}

		// *******************************************************************************************
		size_t get_no_streams() 
		{
			std::lock_guard<std::mutex> lck(mtx);

			return v_streams.size();
		}

		// *******************************************************************************************
		size_t get_no_streams_unsafe() 
		{
			return v_streams.size();
		}

		// *******************************************************************************************
		// Result of the last operation of the calling thread on this archive (operations of other threads do not matter)
		uint64_t err_status()	const
		{
			return thread_errors.get(archive_id.load(std::memory_order_relaxed));
		}

		// *******************************************************************************************
		std::string err_message(const uint64_t code) const
		{
			switch (code)
			{
			case ec_ok:	return "";
			case ec_archive_params: return "archive params inconsistent";
			case ec_file_open: return "cannot open file";
			case ec_file_close: return "cannot close file";
			case ec_file_write: return "cannot write";
			case ec_file_read: return "cannot read";
			case ec_wrong_part_desc: return "wrong size of parameters";
			case ec_unknown_stream: return "unknown stream id";
			case ec_unknown_stream_part: return "unknown stream part id";
			case ec_excerpt_truncated: return "excerpt truncated at the end of the part";
			}

			return "unknown error";
		}
	};
}