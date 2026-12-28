#ifndef BIN_READERS_H_
#define BIN_READERS_H_
#include "utils.h"
#include "stream_names.h"
#include "bin_metadata.h"

#include <cstring>
#include <memory>
#include <vector>
#include <string>
#include <numeric>
#include <refresh/common/lib/prefetch.h>

namespace kmcdb
{
	namespace detail
	{
		//records [first_rec, end_rec) of data, given as record numbers (e.g. LUT entries) and not as pointers: getting the
		//numbers back from pointers needs a division by the record size, known only at run time, and that division
		//(between the LUT read and the first record read of each lookup) takes noticeable time
		template<unsigned SIZE, typename VALUE_T>
		bool check_kmer_binary_search(const CKmer<SIZE>& suffix, const uint8_t* data, uint64_t first_rec, uint64_t end_rec, VALUE_T* values, uint64_t num_values, const std::array<uint64_t, values_size<VALUE_T>()>& num_bytes_single_value, int32_t suffix_len, uint64_t single_suf_elem_bytes) noexcept
		{
			int32_t pos_a = static_cast<int32_t>(SIZE * 8 - 1);
			int32_t pos_a_end = pos_a - static_cast<int32_t>((suffix_len + 3) / 4) + 1;

			std::ptrdiff_t begin_idx = static_cast<std::ptrdiff_t>(first_rec);
			std::ptrdiff_t end_idx = static_cast<std::ptrdiff_t>(end_rec) - 1;

			//suffix - the k-mer at ptr: < 0, 0 or > 0; if they are equal, ptr is moved to the values of the record
			auto compare = [&](const uint8_t*& ptr) -> int
			{
				for (int32_t pos = pos_a; pos >= pos_a_end; --pos)
				{
					const int diff = static_cast<int>(suffix.get_byte(pos)) - static_cast<int>(*ptr++);
					if (diff)
						return diff;
				}
				return 0;
			};

			//The last records are checked one after another: they are in a few cache lines in order, and the branches of a
			//binary search cannot be predicted.
			constexpr std::ptrdiff_t linear_recs = 32;
			while (end_idx - begin_idx >= linear_recs)
			{
				const std::ptrdiff_t mid_idx = (begin_idx + end_idx) / 2;
				const uint8_t* ptr = data + mid_idx * single_suf_elem_bytes;
				const int res = compare(ptr);
				if (res == 0)
				{
					detail::LoadValues(values, num_values, ptr, num_bytes_single_value);
					return true;
				}
				if (res > 0)
					begin_idx = mid_idx + 1;
				else
					end_idx = mid_idx - 1;
			}
			for (; begin_idx <= end_idx; ++begin_idx)
			{
				const uint8_t* ptr = data + begin_idx * single_suf_elem_bytes;
				const int res = compare(ptr);
				if (res == 0)
				{
					detail::LoadValues(values, num_values, ptr, num_bytes_single_value);
					return true;
				}
				if (res < 0) //the records are sorted: the k-mer is not there
					break;
			}
			detail::SetZeros(values, num_values);
			return false;
		}

		//mkokot_TODO: in general regarding disk based, this is rather experimental, I'm not sure maybe I should be openning archive in a different way/mode for performance
		template<unsigned SIZE, typename VALUE_T>
		bool check_kmer_binary_search_disk(const CKmer<SIZE>& suffix, uint64_t begin, uint64_t end, archive_input_t* archive, int stream_id, VALUE_T* values, uint64_t num_values, const std::array<uint64_t, values_size<VALUE_T>()>& num_bytes_single_value, int32_t suffix_len, uint64_t single_suf_elem_bytes)
		{
			//uint64_t begin = 0;
			//uint64_t end = total_kmers * single_suf_elem_bytes;
			if (begin == end)
			{
				detail::SetZeros(values, num_values);
				return false;
			}
			end -= single_suf_elem_bytes;
			int32_t pos_a = static_cast<int32_t>(SIZE * 8 - 1);
			int32_t pos_a_end = pos_a - static_cast<int32_t>((suffix_len + 3) / 4) + 1;

			std::ptrdiff_t begin_idx = 0;
			std::ptrdiff_t end_idx = (end - begin) / single_suf_elem_bytes;

			while (begin_idx <= end_idx)
			{
				std::ptrdiff_t mid_idx = (begin_idx + end_idx) / 2;
				thread_local std::vector<uint8_t> data;
				data.clear();
				//mkokot_TODO: actually, if nto enough is read, it may be in the next part (I think it should not because I think we guarantee to always store full records in a single part)
				//but if this ever first maybe we should just change this to read in the loop
				if (not archive->get_excerpt(stream_id, single_suf_elem_bytes, begin + mid_idx * single_suf_elem_bytes, data))
					throw std::runtime_error("Cannot read k-mers from disk (archive::get_excerpt returned false)");
				//const uint8_t* ptr = begin + mid_idx * single_suf_elem_bytes;
				const uint8_t* ptr = data.data();
				int32_t pos = pos_a;

				uint8_t byte{};
				uint8_t x{};
				while (pos >= pos_a_end)
				{
					byte = suffix.get_byte(pos--);
					x = *ptr++;
					if (byte != x)
						break;
				}
				if (byte == x)
				{
					assert(pos + 1 == pos_a_end);
					detail::LoadValues(values, num_values, ptr, num_bytes_single_value);
					return true;
				}
				if (byte > x)
					begin_idx = mid_idx + 1;
				else
					end_idx = mid_idx - 1;
			}
			detail::SetZeros(values, num_values);
			return false;
		}

		//the whole stream (of expected_size bytes) into data. With get_sub_part_concurrent: it reads without the mutex of the archive
		//(get_sub_part and get_part hold it), so many threads load bins at the same time.
		inline void load_stream(archive_input_t* archive, int stream_id, const std::string& stream_name, uint8_t* data, uint64_t expected_size)
		{
			uint64_t loaded = 0;
			while (loaded < expected_size)
			{
				int part_id, sub_part_id;
				size_t size{};
				uint64_t metadata;
				if (!archive->get_sub_part_concurrent(stream_id, expected_size - loaded, part_id, sub_part_id, data + loaded, size, metadata))
					throw std::runtime_error("Cannot read stream " + stream_name + ": " + std::to_string(loaded) + " of " + std::to_string(expected_size) + " bytes read");
				loaded += size;
			}
		}

		//moves the records of [first_rec, end_rec) for which keep(values) is true, in order, to record n_kept and the next ones
		//(n_kept <= first_rec), returns the new n_kept. Runs of kept records are moved at once.
		template<typename VALUE_T>
		uint64_t keep_records(uint8_t* data, uint64_t first_rec, uint64_t end_rec, uint64_t n_kept, uint64_t num_bytes_kmer, uint64_t num_values,
			const std::array<uint64_t, values_size<VALUE_T>()>& num_bytes_single_value, uint64_t single_elem_bytes, std::vector<VALUE_T>& values, const auto& keep)
		{
			auto move_run = [&](uint64_t begin, uint64_t end) {
				if (begin != n_kept && begin != end)
					std::memmove(data + n_kept * single_elem_bytes, data + begin * single_elem_bytes, (end - begin) * single_elem_bytes);
				n_kept += end - begin;
			};
			uint64_t run_begin = first_rec;
			for (uint64_t i = first_rec; i < end_rec; ++i)
			{
				const uint8_t* ptr = data + i * single_elem_bytes + num_bytes_kmer;
				detail::LoadValues(values.data(), num_values, ptr, num_bytes_single_value);
				if (!keep(static_cast<const VALUE_T*>(values.data())))
				{
					move_run(run_begin, i);
					run_begin = i + 1;
				}
			}
			move_run(run_begin, end_rec);
			return n_kept;
		}

		//data with its first new_size of old_size bytes, the rest of the memory is freed
		inline void shrink_data(std::unique_ptr<uint8_t[]>& data, uint64_t old_size, uint64_t new_size)
		{
			if (new_size == old_size)
				return;
			auto smaller = std::make_unique_for_overwrite<uint8_t[]>(new_size);
			std::memcpy(smaller.get(), data.get(), new_size);
			data = std::move(smaller);
		}

		template<typename VALUE_T>
		class BinReaderBase
		{
		protected:
			uint64_t bin_id;
			archive_input_t* archive;

			uint64_t kmer_len;
			uint64_t num_values;

			std::array<uint64_t, detail::values_size<VALUE_T>()> num_bytes_single_value;

			BinMetadata bin_metadata{};
		public:
			using ValueType = VALUE_T;
			BinReaderBase(uint64_t bin_id,
				archive_input_t* archive,
				uint64_t kmer_len,
				uint64_t num_values,
				const std::vector<uint64_t>& num_bytes_single_value) :
				bin_id(bin_id),
				archive(archive),
				kmer_len(kmer_len),
				num_values(num_values),
				num_bytes_single_value(detail::vec_to_array<uint64_t, detail::values_size<VALUE_T>()>(num_bytes_single_value))
			{
				const int metadata_stream_id = archive->get_stream_id(stream_names::BinMetadata(bin_id));
				if (metadata_stream_id == -1)
					throw std::runtime_error("Cannot find " + stream_names::BinMetadata(bin_id) + " stream");

				std::vector<uint8_t> serialized_bin_metadata;
				uint64_t tmp;
				//mkokot_TODO: w takich miejscach gdzie mi archive moze zwrocic false, wypadaloby pobrac tez kod bledu i komunikat bledu i dokleic do komunikatu wyjatku
				archive->rewind(metadata_stream_id); // needed if we have a single MetadataReader object and use it to create readers multiple times
				if (!archive->get_part(metadata_stream_id, serialized_bin_metadata, tmp))
					throw std::runtime_error("Stream " + stream_names::BinMetadata(bin_id) + " is empty");

				bin_metadata.load(serialized_bin_metadata);

				if (archive->get_part(metadata_stream_id, serialized_bin_metadata, tmp))
					throw std::runtime_error("Unexpected data in stream" + stream_names::BinMetadata(bin_id));
			}

			const BinMetadata& GetBinMetadata() const
			{
				return this->bin_metadata;
			}
		};

		template<typename VALUE_T>
		class BinReaderSortedPlainBase : public BinReaderBase<VALUE_T>
		{
		protected:

			int stream_id;
			uint64_t bytes_for_kmer;
			uint64_t single_elem_bytes;

		public:
			BinReaderSortedPlainBase(const BinReaderSortedPlainBase&) = delete;
			BinReaderSortedPlainBase(BinReaderSortedPlainBase&&) = delete;
			const BinReaderSortedPlainBase& operator=(const BinReaderSortedPlainBase&) = delete;
			const BinReaderSortedPlainBase& operator=(BinReaderSortedPlainBase&&) = delete;
			~BinReaderSortedPlainBase() = default;

			BinReaderSortedPlainBase(uint64_t bin_id,
				archive_input_t* archive,
				uint64_t kmer_len,
				uint64_t num_values,
				const std::vector<uint64_t>& num_bytes_single_value) :
				detail::BinReaderBase<VALUE_T>(bin_id, archive, kmer_len, num_values, num_bytes_single_value),
				stream_id(archive->get_stream_id(stream_names::Bin(bin_id))),
				bytes_for_kmer((kmer_len + 3) / 4),
				single_elem_bytes(bytes_for_kmer + std::accumulate(num_bytes_single_value.begin(), num_bytes_single_value.end(), 0ull) * num_values)
			{
				if (stream_id == -1)
					throw std::runtime_error("Cannot find " + stream_names::Bin(bin_id) + " stream");
			}
		};

		template<typename VALUE_T>
		class BinReaderSortedWithLUTBase : public BinReaderBase<VALUE_T>
		{
		protected:
			int stream_id_suf;
			int stream_id_LUT;

			uint64_t lut_prefix_len;
			uint64_t bytes_for_kmer_suffix;
			uint64_t single_suf_elem_bytes;

		public:
			BinReaderSortedWithLUTBase(uint64_t bin_id,
				archive_input_t* archive,
				uint64_t kmer_len,
				uint64_t num_values,
				uint64_t lut_prefix_len,
				const std::vector<uint64_t>& num_bytes_single_value) :
				detail::BinReaderBase<VALUE_T>(bin_id, archive, kmer_len, num_values, num_bytes_single_value),
				stream_id_suf(archive->get_stream_id(stream_names::BinSufData(bin_id))),
				stream_id_LUT(archive->get_stream_id(stream_names::BinLut(bin_id))),
				lut_prefix_len(lut_prefix_len),
				bytes_for_kmer_suffix((kmer_len - lut_prefix_len + 3) / 4),
				single_suf_elem_bytes(bytes_for_kmer_suffix + std::accumulate(num_bytes_single_value.begin(), num_bytes_single_value.end(), 0ull) * num_values)
			{
				//mkokot_TODO: there is some code duplication here -> refactor
				if (stream_id_suf == -1)
					throw std::runtime_error("Cannot find " + stream_names::BinSufData(bin_id) + " stream");

				if (stream_id_LUT == -1)
					throw std::runtime_error("Cannot find " + stream_names::BinLut(bin_id) + " stream");
			}
		};
	}

	template<typename VALUE_T>
	class BinReaderSortedPlainForListing : public detail::BinReaderSortedPlainBase<VALUE_T>
	{
		struct current_pack_t
		{
			std::vector<uint8_t> data{};
			size_t read_pos{};
			void free_mem()
			{
				read_pos = 0;
				data.clear();
				data.shrink_to_fit();
			}
		};
		current_pack_t current_pack{};

		size_t max_single_read_size;

		//such that each part contains full records
		//mkokot_TODO: this is code repetition -> fix it!
		static size_t adjust_max_part_size(size_t val, size_t single_elem_bytes)
		{
			if (val < single_elem_bytes)
				return single_elem_bytes;

			if (single_elem_bytes == 0)
				return val;

			return val / single_elem_bytes * single_elem_bytes;
		}

		using detail::BinReaderSortedPlainBase<VALUE_T>::archive;
		using detail::BinReaderSortedPlainBase<VALUE_T>::stream_id;
		using detail::BinReaderSortedPlainBase<VALUE_T>::single_elem_bytes;
		using detail::BinReaderSortedPlainBase<VALUE_T>::kmer_len;
		using detail::BinReaderSortedPlainBase<VALUE_T>::num_values;
		using detail::BinReaderSortedPlainBase<VALUE_T>::num_bytes_single_value;
	public:
		BinReaderSortedPlainForListing(uint64_t bin_id,
			archive_input_t* archive,
			uint64_t kmer_len,
			uint64_t num_values,
			const std::vector<uint64_t>& num_bytes_single_value,
			size_t max_single_read_size) :
			detail::BinReaderSortedPlainBase<VALUE_T>(bin_id, archive, kmer_len, num_values, num_bytes_single_value),
			max_single_read_size(adjust_max_part_size(max_single_read_size, single_elem_bytes))
		{

		}

		template<unsigned SIZE>
		bool NextKmer(CKmer<SIZE>& kmer, VALUE_T* values)
		{
			if (current_pack.data.size() == current_pack.read_pos)
			{
				int part_id;
				int sub_part_id;
				uint64_t meta;
				if (!archive->get_sub_part_concurrent(stream_id, max_single_read_size, part_id, sub_part_id, current_pack.data, meta))
				{
					current_pack.free_mem();
					return false;
				}
				current_pack.read_pos = 0;
			}
			const uint8_t* ptr = current_pack.data.data() + current_pack.read_pos;
			kmer.load(ptr, kmer_len);
			current_pack.read_pos += ptr - (current_pack.data.data() + current_pack.read_pos);

			detail::LoadValues(values, num_values, current_pack.data, current_pack.read_pos, this->num_bytes_single_value);

			return true;
		}
	};
	//mkokot_TODO: tak swoja droga to moze w ogole nie ma sensu w zapisie binarnym robic podzialu na lut i suffix tylko zrobic zawsze ta kompresje z l. wspolnych symboli z nastepnym k-merem
	//nie wiem czy to bedzie lepsze czy nie, ale mialoby ta zalete ze czasem i tak nie jestesmy w stanie okreslic jaki lut jest optymalny przy zapisie bo nie wiemy z gory ile bedzie zapisanych k-merow
	//natomiast ten podzial na lut dla random access to spoko mozna by zrobic bo wtedy wiemy ile jest k-merow, a i tak musimy dane odczytac i zdeserializowac
	//dobra na razie robie tak, ze po prostu bedzie binary searchem w surowej pamieci to robione

	//This is for sorted representation
	template<typename VALUE_T>
	class BinReaderSortedPlainForRandomAccess : public detail::BinReaderSortedPlainBase<VALUE_T>
	{
		std::unique_ptr<uint8_t[]> flat_data;
	public:
		BinReaderSortedPlainForRandomAccess(uint64_t bin_id,
			archive_input_t* archive,
			uint64_t kmer_len,
			uint64_t num_values,
			const std::vector<uint64_t>& num_bytes_single_value) :
			detail::BinReaderSortedPlainBase<VALUE_T>(bin_id, archive, kmer_len, num_values, num_bytes_single_value),
			flat_data(std::make_unique_for_overwrite<uint8_t[]>(this->bin_metadata.total_kmers* this->single_elem_bytes))
		{
			if (!flat_data)
				throw std::runtime_error("Cannot allocate memory for bin random access");
			detail::load_stream(archive, this->stream_id, stream_names::Bin(bin_id), flat_data.get(), this->bin_metadata.total_kmers * this->single_elem_bytes);
		}

		//only k-mers for which keep(const VALUE_T* values) is true stay in memory, CheckKmer does not find the others. Not const:
		//before the lookups.
		void KeepOnly(const auto& keep)
		{
			std::vector<VALUE_T> values(this->num_values);
			uint64_t& total_kmers = this->bin_metadata.total_kmers;
			const uint64_t n_kept = detail::keep_records(flat_data.get(), 0, total_kmers, 0, this->bytes_for_kmer, this->num_values,
				this->num_bytes_single_value, this->single_elem_bytes, values, keep);
			detail::shrink_data(flat_data, total_kmers * this->single_elem_bytes, n_kept * this->single_elem_bytes);
			total_kmers = n_kept;
		}

		template<unsigned SIZE>
		bool CheckKmer(const CKmer<SIZE>& kmer, VALUE_T* values) const noexcept
		{
			return detail::check_kmer_binary_search(kmer, flat_data.get(), 0, this->bin_metadata.total_kmers, values, this->num_values, this->num_bytes_single_value, static_cast<int32_t>(this->kmer_len), this->single_elem_bytes);
		}
	};

	//This is for sorted representation, works similar as BinReaderSortedPlainForRandomAccess, but instead of loading into memory it reads from disk, so it is more memory efficient, but slower
	template<typename VALUE_T>
	class BinReaderSortedPlainForDiskBasedRandomAccess : public detail::BinReaderSortedPlainBase<VALUE_T>
	{
	public:
		BinReaderSortedPlainForDiskBasedRandomAccess(uint64_t bin_id,
			archive_input_t* archive,
			uint64_t kmer_len,
			uint64_t num_values,
			const std::vector<uint64_t>& num_bytes_single_value) :
			detail::BinReaderSortedPlainBase<VALUE_T>(bin_id, archive, kmer_len, num_values, num_bytes_single_value)
		{

		}

		template<unsigned SIZE>
		bool CheckKmer(const CKmer<SIZE>& kmer, VALUE_T* values) const
		{
			return detail::check_kmer_binary_search_disk(kmer, 0, this->bin_metadata.total_kmers * this->single_elem_bytes, this->archive, this->stream_id, values, this->num_values, this->num_bytes_single_value, static_cast<int32_t>(this->kmer_len), this->single_elem_bytes);
		}
	};

	template<typename VALUE_T>
	class BinReaderSortedWithLUTForListing : public detail::BinReaderSortedWithLUTBase<VALUE_T>
	{
		uint64_t current_prefix{};
		uint64_t already_readed_kmers{};
		struct current_pack_lut_t
		{
			std::vector<uint64_t> data{};
			size_t read_pos{};
			void resize(size_t new_size)
			{
				data.resize(new_size);
			}
			void free_mem()
			{
				read_pos = 0;
				data.clear();
				data.shrink_to_fit();
			}
		};
		current_pack_lut_t current_pack_lut{};
		struct current_pack_suf_t
		{
			std::vector<uint8_t> data{};
			size_t read_pos{};
			void free_mem()
			{
				read_pos = 0;
				data.clear();
				data.shrink_to_fit();
			}
		};
		current_pack_suf_t current_pack_suf{};

		size_t max_single_read_size_suf;
		size_t max_single_read_size_lut;

		//Initialisation allocates memory (lut vector)
		//It was initially inside ctor.
		//but the problem is that if we have a lot of samples as separate kmcdb and bins
		//each one allocates this memory
		//Example use case was, liver dataset, first 1M (reads or lines I don't remember)
		//But each sample used 10 times, so in total 160 samples
		//And we were merging it in mkmc
		//as a result there were num_bins * num_samples * 1MiB = ~82GiB RAM
		//We were also not releasing the memory after last succesfull NextKmer
		bool is_initialised = false;

		//such that each part contains full records
		//mkokot_TODO: this is code repetition -> fix it!
		static size_t adjust_max_part_size(size_t val, size_t single_elem_bytes)
		{
			if (val < single_elem_bytes)
				return single_elem_bytes;

			if (single_elem_bytes == 0)
				return val;

			return val / single_elem_bytes * single_elem_bytes;
		}

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bin_id;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::archive;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::stream_id_suf;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::stream_id_LUT;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::kmer_len;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::num_values;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::lut_prefix_len;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bytes_for_kmer_suffix;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::num_bytes_single_value;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::single_suf_elem_bytes;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bin_metadata;

		bool read_lut_pack()
		{
			int part_id;
			int sub_part_id;
			uint64_t meta;
			assert(max_single_read_size_lut % sizeof(uint64_t) == 0);
			current_pack_lut.resize(max_single_read_size_lut / sizeof(uint64_t));

			uint8_t* ptr = reinterpret_cast<uint8_t*>(current_pack_lut.data.data());
			size_t readed{};
			if (!archive->get_sub_part_concurrent(stream_id_LUT, max_single_read_size_lut, part_id, sub_part_id, ptr, readed, meta))
				return false;

			assert(readed % sizeof(uint64_t) == 0);
			assert(readed <= max_single_read_size_lut);

			current_pack_lut.resize(readed / sizeof(uint64_t));

			if constexpr (std::endian::native == std::endian::little)
				;
			else if constexpr (std::endian::native == std::endian::big)
				for (uint64_t& lut_elem : current_pack_lut.data)
					lut_elem = refresh::serialization::bswap_uint64(lut_elem);
			else
				static_assert(!sizeof(VALUE_T), "Unknown endian");

			return true;
		}

		template<unsigned SIZE>
		bool next_kmer_impl(CKmer<SIZE>& kmer, VALUE_T* values)
		{
			if (already_readed_kmers == bin_metadata.total_kmers)
				return false;
			while (true)
			{
				if (already_readed_kmers < current_pack_lut.data[current_pack_lut.read_pos])
					break;
				++current_pack_lut.read_pos;
				++current_prefix;
				if (current_pack_lut.data.size() == current_pack_lut.read_pos)
				{
					//not the end of the bin (checked above), so the LUT cannot be read
					if (!read_lut_pack())
						throw std::runtime_error("Cannot read LUT of bin " + std::to_string(bin_id));
					current_pack_lut.read_pos = 0;
				}
			}

			if (current_pack_suf.data.size() == current_pack_suf.read_pos && single_suf_elem_bytes != 0)
			{
				int part_id;
				int sub_part_id;
				uint64_t meta;
				if (!archive->get_sub_part_concurrent(stream_id_suf, max_single_read_size_suf, part_id, sub_part_id, current_pack_suf.data, meta))
					throw std::runtime_error("Cannot read k-mers of bin " + std::to_string(bin_id)); //not the end of the bin (checked above)

				current_pack_suf.read_pos = 0;
			}

			const uint8_t* ptr = current_pack_suf.data.data() + current_pack_suf.read_pos;
			kmer.load(ptr, kmer_len - lut_prefix_len);
			current_pack_suf.read_pos += ptr - (current_pack_suf.data.data() + current_pack_suf.read_pos);
			kmer.SHR(static_cast<uint32_t>(lut_prefix_len));

			kmer.set_prefix(current_prefix, static_cast<uint32_t>(lut_prefix_len));
			detail::LoadValues(values, num_values, current_pack_suf.data, current_pack_suf.read_pos, this->num_bytes_single_value);

			++already_readed_kmers;
			return true;
		}
	public:
		BinReaderSortedWithLUTForListing(uint64_t bin_id,
			archive_input_t* archive,
			uint64_t kmer_len,
			uint64_t num_values,
			uint64_t lut_prefix_len,
			const std::vector<uint64_t>& num_bytes_single_value,
			size_t max_single_read_size) :
			detail::BinReaderSortedWithLUTBase<VALUE_T>(
				bin_id,
				archive,
				kmer_len,
				num_values,
				lut_prefix_len,
				num_bytes_single_value),
			max_single_read_size_suf(adjust_max_part_size(max_single_read_size, single_suf_elem_bytes)),
			max_single_read_size_lut(adjust_max_part_size(max_single_read_size, 2 * sizeof(uint64_t))) //we need at least two uint64_t, if subpart returns less it will not work (although could be possibly implemented calling subpart many times)
		{

		}

		template<unsigned SIZE>
		bool NextKmer(CKmer<SIZE>& kmer, VALUE_T* values)
		{
			if (!is_initialised)
			{
				//read first lut part
				if (!read_lut_pack())
					throw std::runtime_error("Cannot read LUT from stream " +
						stream_names::BinMetadata(bin_id));

				//LUT begins with zero
				++current_pack_lut.read_pos;
				is_initialised = true;
			}

			if (next_kmer_impl(kmer, values))
				return true;

			//free memory if there is no more data
			current_pack_lut.free_mem();
			current_pack_suf.free_mem();
			return false;
		}
	};

	template<typename VALUE_T>
	class BinReaderSortedWithLUTForRandomAccess : public detail::BinReaderSortedWithLUTBase<VALUE_T>
	{
		std::unique_ptr<uint8_t[]> flat_data;
		std::unique_ptr<uint64_t[]> LUT;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::archive;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::stream_id_suf;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::stream_id_LUT;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::kmer_len;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::num_values;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::lut_prefix_len;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bytes_for_kmer_suffix;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::num_bytes_single_value;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::single_suf_elem_bytes;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bin_metadata;
	public:
		BinReaderSortedWithLUTForRandomAccess(uint64_t bin_id,
			archive_input_t* archive,
			uint64_t kmer_len,
			uint64_t num_values,
			uint64_t lut_prefix_len,
			const std::vector<uint64_t>& num_bytes_single_value) :
			detail::BinReaderSortedWithLUTBase<VALUE_T>(
				bin_id,
				archive,
				kmer_len,
				num_values,
				lut_prefix_len,
				num_bytes_single_value),
			flat_data(std::make_unique_for_overwrite<uint8_t[]>(
				this->bin_metadata.total_kmers* this->single_suf_elem_bytes)),
			LUT(std::make_unique_for_overwrite<uint64_t[]>(
				(1ull << (2 * lut_prefix_len)) + 1))
		{
			//mkokot_TODO: te sprawdzenia bez sensu bo make_unique rzuci bad alloc!!!!
			if (!flat_data)
				throw std::runtime_error("Cannot allocate memory for bin random access (suffix)");

			if (!LUT)
				throw std::runtime_error("Cannot allocate memory for bin random access (LUT)");

			detail::load_stream(archive, stream_id_suf, stream_names::BinSufData(bin_id), flat_data.get(), bin_metadata.total_kmers * single_suf_elem_bytes);

			//load LUT
			size_t lut_elems = (1ull << (2 * lut_prefix_len)) + 1; //+1 guard

			detail::load_stream(archive, stream_id_LUT, stream_names::BinLut(bin_id), reinterpret_cast<uint8_t*>(LUT.get()), lut_elems * sizeof(uint64_t));

			if constexpr (std::endian::native == std::endian::little)
				;
			else if constexpr (std::endian::native == std::endian::big)
				for (size_t i = 0; i < lut_elems; ++i)
					LUT[i] = refresh::serialization::bswap_uint64(LUT[i]);
			else
				static_assert(!sizeof(VALUE_T), "Unknown endian");
		}

		//only k-mers for which keep(const VALUE_T* values) is true stay in memory, CheckKmer does not find the others. Not const:
		//before the lookups.
		void KeepOnly(const auto& keep)
		{
			std::vector<VALUE_T> values(num_values);
			const uint64_t n_prefixes = 1ull << (2 * lut_prefix_len);
			uint64_t n_kept = 0;
			uint64_t first_rec = LUT[0];
			for (uint64_t prefix = 0; prefix < n_prefixes; ++prefix)
			{
				const uint64_t end_rec = LUT[prefix + 1];
				LUT[prefix] = n_kept;
				n_kept = detail::keep_records(flat_data.get(), first_rec, end_rec, n_kept, bytes_for_kmer_suffix, num_values,
					num_bytes_single_value, single_suf_elem_bytes, values, keep);
				first_rec = end_rec;
			}
			LUT[n_prefixes] = n_kept;
			detail::shrink_data(flat_data, bin_metadata.total_kmers * single_suf_elem_bytes, n_kept * single_suf_elem_bytes);
			bin_metadata.total_kmers = n_kept;
		}

		//Prefetch for CheckKmer of kmer, in two steps (each some lookups ahead of CheckKmer, the LUT entry first, then the
		//records: the second step reads the LUT entry). A caller looking up many k-mers overlaps their
		//memory latencies so.
		template<unsigned SIZE>
		void PrefetchLUT(const CKmer<SIZE>& kmer) const noexcept
		{
			const uint64_t prefix = lut_prefix_len ? kmer.extract_prefix(static_cast<uint32_t>(lut_prefix_len)) : 0;
			refresh::prefetch_t0(LUT.get() + prefix);
		}

		//the cache lines of the records of the LUT entry of kmer (at most 4: the middle and quarters of a longer range)
		template<unsigned SIZE>
		void PrefetchRecords(const CKmer<SIZE>& kmer) const noexcept
		{
			const uint64_t prefix = lut_prefix_len ? kmer.extract_prefix(static_cast<uint32_t>(lut_prefix_len)) : 0;
			const uint8_t* begin = flat_data.get() + single_suf_elem_bytes * LUT[prefix];
			const uint8_t* end = flat_data.get() + single_suf_elem_bytes * LUT[prefix + 1];
			constexpr std::ptrdiff_t line = 64;
			if (end - begin <= 4 * line)
			{
				for (const uint8_t* p = begin; p < end; p += line)
					refresh::prefetch_t0(p);
				if (begin < end)
					refresh::prefetch_t0(end - 1); //the last line, if the range is not aligned
			}
			else
			{
				const std::ptrdiff_t quarter = (end - begin) / 4;
				refresh::prefetch_t0(begin + 2 * quarter);
				refresh::prefetch_t0(begin + quarter);
				refresh::prefetch_t0(begin + 3 * quarter);
			}
		}

		template<unsigned SIZE>
		bool CheckKmer(const CKmer<SIZE>& kmer, VALUE_T* values) const noexcept
		{
			uint64_t prefix = 0;
			if (lut_prefix_len)
				prefix = kmer.extract_prefix(static_cast<uint32_t>(lut_prefix_len));

			assert(prefix <= ((1ull << (2 * lut_prefix_len)) + 1));

			//whole k-mer is in lut
			if (this->kmer_len == this->lut_prefix_len)
			{
				if (LUT[prefix] == LUT[prefix + 1])
				{
					detail::SetZeros(values, this->num_values);
					return false;
				}
				//found
				const uint8_t* ptr = flat_data.get() + single_suf_elem_bytes * LUT[prefix];
				detail::LoadValues(values, this->num_values, ptr, this->num_bytes_single_value);
				return true;
			}

			CKmer<SIZE> suffix = kmer;
			suffix.SHL(static_cast<uint32_t>(lut_prefix_len));

			return detail::check_kmer_binary_search(suffix, flat_data.get(), LUT[prefix], LUT[prefix + 1], values, this->num_values, this->num_bytes_single_value, static_cast<int32_t>(kmer_len - lut_prefix_len), single_suf_elem_bytes);
		}
	};


	template<typename VALUE_T>
	class BinReaderSortedWithLUTForDiskBasedRandomAccess : public detail::BinReaderSortedWithLUTBase<VALUE_T>
	{
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::archive;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::stream_id_suf;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::stream_id_LUT;

		using detail::BinReaderSortedWithLUTBase<VALUE_T>::kmer_len;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::num_values;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::lut_prefix_len;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bytes_for_kmer_suffix;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::num_bytes_single_value;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::single_suf_elem_bytes;
		using detail::BinReaderSortedWithLUTBase<VALUE_T>::bin_metadata;

		uint64_t get_lut_elem(uint64_t prefix) const
		{
			assert(prefix <= ((1ull << (2 * lut_prefix_len)) + 1));

			uint64_t res;
			size_t loaded_size;
			//mkokot_TODO: actually, if nto enough is read, it may be in the next part (I think it should not because I think we guarantee to always store full records in a single part)
			//but if this ever first maybe we should just change this to read in the loop
			if (not archive->get_excerpt(stream_id_LUT, sizeof(res), sizeof(uint64_t) * prefix, reinterpret_cast<uint8_t*>(&res), loaded_size))
				throw std::runtime_error("Cannot read LUT record from disk (archive::get_excerpt returned false)");

			if constexpr (std::endian::native == std::endian::little)
				;
			else if constexpr (std::endian::native == std::endian::big)
				res = refresh::serialization::bswap_uint64(res);
			else
				static_assert(!sizeof(VALUE_T), "Unknown endian");

			return res;
		}
	public:
		BinReaderSortedWithLUTForDiskBasedRandomAccess(uint64_t bin_id,
			archive_input_t* archive,
			uint64_t kmer_len,
			uint64_t num_values,
			uint64_t lut_prefix_len,
			const std::vector<uint64_t>& num_bytes_single_value) :
			detail::BinReaderSortedWithLUTBase<VALUE_T>(
				bin_id,
				archive,
				kmer_len,
				num_values,
				lut_prefix_len,
				num_bytes_single_value)
		{

		}

		template<unsigned SIZE>
		bool CheckKmer(const CKmer<SIZE>& kmer, VALUE_T* values) const
		{
			uint64_t prefix = 0;
			if (lut_prefix_len)
				prefix = kmer.extract_prefix(static_cast<uint32_t>(lut_prefix_len));

			assert(prefix <= ((1ull << (2 * lut_prefix_len)) + 1));

			auto lut_start = get_lut_elem(prefix);
			auto lut_end = get_lut_elem(prefix + 1);

			//whole k-mer is in lut
			if (this->kmer_len == this->lut_prefix_len)
			{
				if (lut_start == lut_end)
				{
					detail::SetZeros(values, this->num_values);
					return false;
				}
				//found
				thread_local std::vector<uint8_t> data;
				data.clear();

				if (single_suf_elem_bytes) // is there even anything to read? maybe we just have k-mers fully stored in LUT and no values
					if (not archive->get_excerpt(stream_id_suf, single_suf_elem_bytes, lut_start * single_suf_elem_bytes, data))
						throw std::runtime_error("Cannot read counts from disk (archive::get_excerpt returned false)");
				const uint8_t* ptr = data.data();
				detail::LoadValues(values, this->num_values, ptr, this->num_bytes_single_value);
				return true;
			}

			auto start = single_suf_elem_bytes * lut_start;
			auto end = single_suf_elem_bytes * lut_end;

			CKmer<SIZE> suffix = kmer;
			suffix.SHL(static_cast<uint32_t>(lut_prefix_len));

			return detail::check_kmer_binary_search_disk(suffix, start, end, archive, stream_id_suf, values, this->num_values, this->num_bytes_single_value, static_cast<int32_t>(kmer_len - lut_prefix_len), single_suf_elem_bytes);
		}
	};
}
#endif // ! BIN_READERS_H_
