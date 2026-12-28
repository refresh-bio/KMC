#ifndef READERS_H_
#define READERS_H_

#include "utils.h"
#include "stream_names.h"
#include "metadata.h"
#include "bin_readers.h"
#include "mmer.h"
#include "kmer_to_bin_id.h"
#include "metadata_reader.h"
#include <array>

namespace kmcdb
{
	namespace detail
	{
		inline archive_input_t* get_archive_from_metadata_reader(MetadataReader& metadata_reader)
		{
			return &metadata_reader.archive;
		}
		inline Metadata& get_metadata_from_metadata_reader(MetadataReader& metadata_reader)
		{
			return metadata_reader.metadata;
		}

		class HistoryReader
		{
			archive_input_t* archive;
			int stream_id;
		public:
			HistoryReader(MetadataReader& metadata_reader) :
			archive(detail::get_archive_from_metadata_reader(metadata_reader)),
			stream_id(archive->get_stream_id(stream_names::HISTORY))
			{
				if (stream_id == -1)
					throw std::runtime_error("Cannot find " + stream_names::HISTORY + " stream");
			}

			size_t GetNumHistoryItems() const
			{
				return archive->get_no_parts(stream_id);
			}

			bool Ith(HistoryItem& history_item, int i)
			{
				std::vector<uint8_t> serialized;
				uint64_t meta;
				if (!archive->get_part(stream_id, i, serialized, meta))
					return false;
				history_item.load(serialized);
				return true;
			}

			bool Next(HistoryItem& history_item)
			{
				std::vector<uint8_t> serialized;
				uint64_t meta;
				if (!archive->get_part(stream_id, serialized, meta))
					return false;

				history_item.load(serialized);
				return true;
			}

			bool Last(HistoryItem& history_item)
			{
				return Ith(history_item, static_cast<int>(GetNumHistoryItems()) - 1);
			}

			//all items, the last one is the run that made this database (see HistoryItem)
			std::vector<HistoryItem> All()
			{
				std::vector<HistoryItem> res(GetNumHistoryItems());
				for (size_t i = 0; i < res.size(); ++i)
				{
					if (!Ith(res[i], static_cast<int>(i)))
						throw std::runtime_error("Cannot read the history of the database");
					for (const auto& input : res[i].inputs)
						if (input.item != HistoryItem::Input::NoItem && input.item >= i)
							throw std::runtime_error("Wrong history item in the database");
				}
				return res;
			}

			void Reset()
			{
				archive->rewind(stream_id);
			}

		};

		template<typename VALUE_T>
		class ReaderBase
		{
		protected:
			const Metadata& metadata;
			archive_input_t* archive;
		public:
			ReaderBase(MetadataReader& metadata_reader) :
				metadata(get_metadata_from_metadata_reader(metadata_reader)),
				archive(get_archive_from_metadata_reader(metadata_reader))
			{
				//mkokot_TODO: different exception type?
				if (!AreSame<VALUE_T>(metadata.value_types))
					throw std::runtime_error("Wrong template instantiation for " + detail::to_string(metadata.value_types));

				detail::IterateValues(VALUE_T{}, [this]<typename T>(auto idx, T& /*val*/)
				{
					(void)idx; //suppress warning unused (idx is used in assert, so not always depending on NDEBUG)
					if constexpr (!std::is_integral_v<T>)
						assert(metadata.config.num_bytes_single_value[idx] == sizeof(T));
				});
			}

			void GetSampleNames(std::vector<std::string>& sample_names) const
			{
				sample_names.clear();
				const auto names_sample_stream_id = archive->get_stream_id(stream_names::SAMPLE_NAMES);
				//meaning it was not stored in the archive
				if (names_sample_stream_id == -1)
					return;

				archive->rewind(names_sample_stream_id);
				std::vector<uint8_t> serialized;
				uint64_t meta;
				if (!archive->get_part(names_sample_stream_id, serialized, meta))
					throw std::runtime_error("Stream " + stream_names::SAMPLE_NAMES + " is empty");

				sample_names.reserve(metadata.config.num_samples);

				size_t pos{};
				for (size_t i = 0 ; i < metadata.config.num_samples ; ++i)
				{
					sample_names.emplace_back();
					refresh::serialization::load_string(sample_names.back(), serialized, pos);
				}

				if (archive->get_part(names_sample_stream_id, serialized, meta))
					throw std::runtime_error("Unexpected data in stream" + stream_names::SAMPLE_NAMES);
			}

			std::vector<std::string> GetSampleNames() const
			{
				std::vector<std::string> res;
				GetSampleNames(res);
				return res;
			}
		};

		template<typename VALUE_T>
		class ReaderSortedPlainBase : public ReaderBase<VALUE_T>
		{
		protected:
			using ReaderBase<VALUE_T>::metadata;
			using ReaderBase<VALUE_T>::archive;
		public:
			ReaderSortedPlainBase(MetadataReader& metadata_reader) :
				ReaderBase<VALUE_T>(metadata_reader)
			{
				if (metadata.kmers_representation != detail::KmersRepresentation::SortedPlain)
					throw std::runtime_error("This k-mer representation (" + detail::to_string(metadata.kmers_representation) + ") is not supported by ReaderSortedPlainBase");
			}
		};

		template<typename VALUE_T>
		class ReaderSortedWithLUTBase : public ReaderBase<VALUE_T>
		{
		protected:
			using ReaderBase<VALUE_T>::metadata;
			using ReaderBase<VALUE_T>::archive;
		public:
			ReaderSortedWithLUTBase(MetadataReader& metadata_reader) :
				ReaderBase<VALUE_T>(metadata_reader)
			{
				if (metadata.kmers_representation != detail::KmersRepresentation::SortedWithLUT)
					throw std::runtime_error("This k-mer representation (" + detail::to_string(metadata.kmers_representation) + ") is not supported by ReaderSortedWithLUTBase");
			}
		};
	}


	template<typename VALUE_T>
	class ReaderSortedPlainForListing : public detail::ReaderSortedPlainBase<VALUE_T>
	{
		using detail::ReaderBase<VALUE_T>::metadata;
		using detail::ReaderBase<VALUE_T>::archive;
		std::vector<std::unique_ptr<BinReaderSortedPlainForListing<VALUE_T>>> bins{}; //mkokot_TODO: maybe template base class on a bin type, and move "bins" member to base?
	public:
		ReaderSortedPlainForListing(MetadataReader& metadata_reader,
			size_t max_single_read_size = 1ull << 20) : //mkokot_TODO: is this a good default?
			detail::ReaderSortedPlainBase<VALUE_T>(metadata_reader)
		{
			//mkokot_TODO: in each reader for listing it may be small issue that I create all the bins
			//the problem is that it allocates memory for internal buffer
			//when we only want to iterate bins, but in sequential order (or even in parallel we probably will not read all at once)
			//so it should work such that it allocates memory at first read (at bin level) and deallocates after the last read
			//probably this will result in having all in memory only if we want final in sorted order
			//maybe the issue is only to deallocate after last read, i.e. when NextKmer returns false
			bins.reserve(metadata.config.signature_config.num_bins);
			for (uint64_t i = 0; i < metadata.config.signature_config.num_bins; ++i)
				bins.emplace_back(std::make_unique<BinReaderSortedPlainForListing<VALUE_T>>(
					i,
					archive,
					metadata.config.signature_config.kmer_len,
					metadata.config.num_samples,
					metadata.config.num_bytes_single_value,
					max_single_read_size));
		}

		BinReaderSortedPlainForListing<VALUE_T>* GetBin(uint32_t id)
		{
			return bins[id].get();
		}
	};

	namespace detail
	{
		//for_each_bin of the random access readers when none is given
		struct OneAfterAnother
		{
			void operator()(uint64_t n, const auto& task) const
			{
				for (uint64_t i = 0; i < n; ++i)
					task(i);
			}
		};

		template<typename VALUE_T, typename BIN_T>
		class ReaderSortedPlainForRandomAccessCommon : public ReaderSortedPlainBase<VALUE_T>
		{
			using detail::ReaderBase<VALUE_T>::metadata;
			using detail::ReaderBase<VALUE_T>::archive;
			const SignatureToBin signature_to_bin;
			std::vector<std::unique_ptr<BIN_T>> bins{};
		public:
			ReaderSortedPlainForRandomAccessCommon(MetadataReader& metadata_reader) :
				ReaderSortedPlainForRandomAccessCommon(metadata_reader, OneAfterAnother{}, [](BIN_T&) {})
			{
			}
			//see MakeRandomAccessReader
			ReaderSortedPlainForRandomAccessCommon(MetadataReader& metadata_reader, const auto& for_each_bin, const auto& prepare_bin) :
				detail::ReaderSortedPlainBase<VALUE_T>(metadata_reader),
				signature_to_bin(metadata.config.signature_config)
			{
				bins.resize(metadata.config.signature_config.num_bins);
				for_each_bin(bins.size(), [&](uint64_t i) {
					bins[i] = std::make_unique<BIN_T>(
						i,
						archive,
						metadata.config.signature_config.kmer_len,
						metadata.config.num_samples,
						metadata.config.num_bytes_single_value);
					prepare_bin(*bins[i]);
				});
			}

			// mkokot_TODO: this may be not needed, but there should be a method to search
			// for the whole database, but bin id determination is not ready yet
			BIN_T* GetBin(uint32_t id)
			{
				return bins[id].get();
			}

			template<unsigned SIZE>
			bool CheckKmer(const CKmer<SIZE>& kmer, VALUE_T* values) const
			{
				//auto s = std::chrono::high_resolution_clock::now();
				auto bin_id = get_bin_id(kmer, metadata.config.signature_config, signature_to_bin);

				return bins[bin_id]->CheckKmer(kmer, values);
			}
		};
	}

	template<typename VALUE_T>
	using ReaderSortedPlainForRandomAccess = detail::ReaderSortedPlainForRandomAccessCommon<VALUE_T, BinReaderSortedPlainForRandomAccess<VALUE_T>>;

	template<typename VALUE_T>
	using ReaderSortedPlainnForDiskBasedRandomAccess = detail::ReaderSortedPlainForRandomAccessCommon<VALUE_T, BinReaderSortedPlainForDiskBasedRandomAccess<VALUE_T>>;

	template<typename VALUE_T>
	class ReaderSortedWithLUTForListing : public detail::ReaderSortedWithLUTBase<VALUE_T>
	{
		using detail::ReaderBase<VALUE_T>::metadata;
		using detail::ReaderBase<VALUE_T>::archive;
		std::vector<std::unique_ptr<BinReaderSortedWithLUTForListing<VALUE_T>>> bins{};
	public:
		ReaderSortedWithLUTForListing(MetadataReader& metadata_reader,
			size_t max_single_read_size = 1ull << 20) : //mkokot_TODO: is this a good default?
			detail::ReaderSortedWithLUTBase<VALUE_T>(metadata_reader)
		{
			bins.reserve(metadata.config.signature_config.num_bins);
			for (uint64_t i = 0; i < metadata.config.signature_config.num_bins; ++i)
				bins.emplace_back(std::make_unique<BinReaderSortedWithLUTForListing<VALUE_T>>(
					i,
					archive,
					metadata.config.signature_config.kmer_len,
					metadata.config.num_samples,
					std::get<ConfigSortedWithLUT>(metadata.representation_config).lut_prefix_len,
					metadata.config.num_bytes_single_value,
					max_single_read_size));
		}
		BinReaderSortedWithLUTForListing<VALUE_T>* GetBin(uint32_t id)
		{
			return bins[id].get();
		}
	};

	namespace detail
	{
		template<typename VALUE_T, typename BIN_T>
		class ReaderSortedWithLUTForRandomAccessCommon : public detail::ReaderSortedWithLUTBase<VALUE_T>
		{
			using detail::ReaderBase<VALUE_T>::metadata;
			using detail::ReaderBase<VALUE_T>::archive;
			const SignatureToBin signature_to_bin;
			std::vector<std::unique_ptr<BIN_T>> bins{};
		public:
			ReaderSortedWithLUTForRandomAccessCommon(MetadataReader& metadata_reader) :
				ReaderSortedWithLUTForRandomAccessCommon(metadata_reader, OneAfterAnother{}, [](BIN_T&) {})
			{
			}
			//see MakeRandomAccessReader
			ReaderSortedWithLUTForRandomAccessCommon(MetadataReader& metadata_reader, const auto& for_each_bin, const auto& prepare_bin) :
				detail::ReaderSortedWithLUTBase<VALUE_T>(metadata_reader),
				signature_to_bin(metadata.config.signature_config)
			{
				bins.resize(metadata.config.signature_config.num_bins);
				for_each_bin(bins.size(), [&](uint64_t i) {
					bins[i] = std::make_unique<BIN_T>(
						i,
						archive,
						metadata.config.signature_config.kmer_len,
						metadata.config.num_samples,
						std::get<ConfigSortedWithLUT>(metadata.representation_config).lut_prefix_len,
						metadata.config.num_bytes_single_value);
					prepare_bin(*bins[i]);
				});
			}

			BIN_T* GetBin(uint32_t id)
			{
				return bins[id].get();
			}

			template<unsigned SIZE>
			bool CheckKmer(const CKmer<SIZE>& kmer, VALUE_T* values) const
			{
				auto bin_id = get_bin_id(kmer, metadata.config.signature_config, signature_to_bin);

				return bins[bin_id]->CheckKmer(kmer, values);
			}
		};
	}

	template<typename VALUE_T>
	using ReaderSortedWithLUTForRandomAccess = detail::ReaderSortedWithLUTForRandomAccessCommon<VALUE_T, BinReaderSortedWithLUTForRandomAccess<VALUE_T>>;

	template<typename VALUE_T>
	using ReaderSortedWithLUTForDiskBasedRandomAccess = detail::ReaderSortedWithLUTForRandomAccessCommon<VALUE_T, BinReaderSortedWithLUTForDiskBasedRandomAccess<VALUE_T>>;

	void DispatchValueType(MetadataReader& metadata_reader, const auto& callback)
	{
		const auto& value_types = detail::get_metadata_from_metadata_reader(metadata_reader).value_types;
		if (value_types.empty())
		{
			callback.template operator() <std::tuple<>> ();
			return;
		}
		if (value_types.size() > 1)
			throw std::runtime_error("Error: DispatchValueType works only for a single value, not for tuples"); //of course this may be extended

		enum class Value_Type : uint64_t { Double, Float, Uint64, Uint32, Uint16, Uint8 };
		switch (value_types[0])
		{
		case detail::Value_Type::Double:
			callback.template operator()<double>();
			break;

		case detail::Value_Type::Float:
			callback.template operator()<float>();
			break;
		case detail::Value_Type::Uint64:
			callback.template operator()<uint64_t>();
			break;
		case detail::Value_Type::Uint32:
			callback.template operator()<uint32_t>();
			break;
		case detail::Value_Type::Uint16:
			callback.template operator()<uint16_t>();
			break;
		case detail::Value_Type::Uint8:
			callback.template operator()<uint8_t>();
			break;
		}
	}
	template<typename VALUE_T>
	void MakeListeningReader(MetadataReader& metadata_reader, const auto& callback)
	{
		switch (detail::get_metadata_from_metadata_reader(metadata_reader).kmers_representation)
		{
			case detail::KmersRepresentation::SortedPlain:
			{
				ReaderSortedPlainForListing<VALUE_T> reader{ metadata_reader };
				callback(reader);
				break;
			}

			case detail::KmersRepresentation::SortedWithLUT:
			{
				ReaderSortedWithLUTForListing<VALUE_T> reader{ metadata_reader };
				callback(reader);
				break;
			}
		}
	}

	//reader with all bins loaded into memory (CheckKmer is const and can be called from many threads).
	//for_each_bin(n, task) must call task(i) for all i < n, it may do it from many threads; prepare_bin(bin) is called for each
	//bin after it is loaded, e.g. bin.KeepOnly, so only as many whole bins are in memory as there are threads.
	template<typename VALUE_T>
	void MakeRandomAccessReader(MetadataReader& metadata_reader, const auto& callback, const auto& for_each_bin, const auto& prepare_bin)
	{
		switch (detail::get_metadata_from_metadata_reader(metadata_reader).kmers_representation)
		{
			case detail::KmersRepresentation::SortedPlain:
			{
				ReaderSortedPlainForRandomAccess<VALUE_T> reader(metadata_reader, for_each_bin, prepare_bin);
				callback(reader);
				break;
			}

			case detail::KmersRepresentation::SortedWithLUT:
			{
				ReaderSortedWithLUTForRandomAccess<VALUE_T> reader(metadata_reader, for_each_bin, prepare_bin);
				callback(reader);
				break;
			}
		}
	}

	template<typename VALUE_T>
	void MakeRandomAccessReader(MetadataReader& metadata_reader, const auto& callback)
	{
		MakeRandomAccessReader<VALUE_T>(metadata_reader, callback, detail::OneAfterAnother{}, [](auto&) {});
	}

	template<typename VALUE_T>
	void MakeDiskBasedRandomAccessReader(MetadataReader& metadata_reader, const auto& callback)
	{
		switch (detail::get_metadata_from_metadata_reader(metadata_reader).kmers_representation)
		{
			case detail::KmersRepresentation::SortedPlain:
			{
				ReaderSortedPlainnForDiskBasedRandomAccess<VALUE_T> reader{ metadata_reader };
				callback(reader);
				break;
			}

			case detail::KmersRepresentation::SortedWithLUT:
			{
				ReaderSortedWithLUTForDiskBasedRandomAccess<VALUE_T> reader{ metadata_reader };
				callback(reader);
				break;
			}
		}
	}

	template<typename VALUE_T>
	void GetListeningReaderType(MetadataReader& metadata_reader, const auto& callback)
	{
		switch (detail::get_metadata_from_metadata_reader(metadata_reader).kmers_representation)
		{
			case detail::KmersRepresentation::SortedPlain:
			{
				callback.template operator()<ReaderSortedPlainForListing<VALUE_T>>();
				break;
			}

			case detail::KmersRepresentation::SortedWithLUT:
			{
				callback.template operator()<ReaderSortedWithLUTForListing<VALUE_T>>();
				break;
			}
		}
	}

	template<unsigned MAX_KMER_LEN>
	void DispatchForListening(MetadataReader& metadata_reader, const auto& callback)
	{
		kmcdb::DispatchValueType(metadata_reader, [&]<typename VALUE_T>() {
			kmcdb::DispatchKmerSize<MAX_KMER_LEN>(metadata_reader.GetConfig().signature_config.kmer_len, [&](auto SIZE) {
				kmcdb::MakeListeningReader<VALUE_T>(metadata_reader, [&](auto& reader)
				{
					callback.template operator() <VALUE_T>(SIZE, reader);
				});
			});
		});
	}
}

#endif// ! READERS_H_
