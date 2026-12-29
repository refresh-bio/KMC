#ifndef WRITERS_H_
#define WRITERS_H_
#include "bin_writers.h"
#include "counts_histogram.h"
#include "capture_ostream.h"
#include "capture_sys_hw_cmd.h"
#include <iostream>
#include <map>

//mkokot_TODO: poniewaz generalnie te klasy nie wszystko kontroluja
//moze warto by bylo dodac taki wariant ktory dziala dla dlugosci k-mera = 0
//wtedy nie przechowujemy k-merow tylko cokolwiek chcemy
//np jakies sumaryczne dan
//albo jakbysmy na przyklad mieli jedna baze z k-merami i danymi, a potem dla tych samych k-merow chcieli jakies inne dane
//to oczywisce zrzuca na uzytkownika koniecznosc zachowania odpowiedniej kolejnosci
//no ale tak samo ma jak np. robi dwa wektory w ktorych odpowiadajace w jakis sposob elemetny maja byc na tych samych pozycjach
//w wariantach odczytu random access moze byc warto dodac metody GetIth, ktore zwroca i-ty k-mer w binie
//w wariantach odczytu listing moze byc warto dodac metode Skip, albo ogolniejsza, SetToIth
//ktora by ustawiala na i-ty k-mer i iterowanie by lecialo od tego wlasnie ustawienia
//to by mozna bylo zastosowac jakby sie chcialo np. losowo samplowac k-mery zeby nie bylo koniecznosci iterowania po wszystkich
namespace kmcdb
{
	namespace detail
	{
		class HistoryWriter
		{
			archive_output_t* archive;
			int stream_id;
			HistoryItem cur_item;

			std::unique_ptr<detail::CaptureOstream> capture_std_cout;
			std::unique_ptr<detail::CaptureOstream> capture_std_cerr;

			bool is_finished = false;
		private:
			static uint64_t get_cur_time()
			{
				return std::chrono::duration_cast<std::chrono::milliseconds>(
					std::chrono::system_clock::now().time_since_epoch()).count();
			}

			//returns true on success, i.e. the state of capturing was changed
			bool capture_ostream_impl(
				bool do_capture,
				std::unique_ptr<detail::CaptureOstream>& inst,
				std::ostream& stream,
				std::string& capture_to)
			{
				if (do_capture)
				{
					//if is already capturing do noting
					if (inst)
						return false;
					inst = std::make_unique<detail::CaptureOstream>(stream, capture_to);
					return true;
				}

				//if was not capturing do nothing
				if (!inst)
					return false;

				//by releasing the pointer we stop capturing
				inst.reset();
				return true;
			}

			void capture_command_line_system_and_hw_info()
			{
				cur_item.command_line = detail::get_command_line_args();

				const OSInfo os_info;
				const CPUInfo cpu_info;

				JsonObject os, cpu, ram, system_info;
				os.Add("Name", os_info.GetName()).Add("Kernel", os_info.GetKernel()).Add("Version", os_info.GetVersion())
					.Add("LittleEndian", static_cast<bool>(os_info.IsLittleEndian()));
				cpu.Add("ModelName", cpu_info.GetModelName()).Add("Vendor", cpu_info.GetVendor()).Add("Architecture", cpu_info.GetArchitecture())
					.Add("NumSockets", cpu_info.GetNumSockets()).Add("NumPhysicalCores", cpu_info.GetNumPhysicalCores())
					.Add("NumLogicalCores", cpu_info.GetNumLogicalCores());
				ram.Add("Total[B]", detail::getRAMPhysicalTotal());
				system_info.Add("OS", os).Add("CPU", cpu).Add("RAM", ram);
				cur_item.system_info = system_info.str();
			}

			//stores the items of a database that are not stored yet, returns the index of its last one (the database itself)
			uint64_t copy_history(const std::string& input_path, std::map<std::vector<uint8_t>, uint64_t>& stored)
			{
				MetadataReader input_metadata_reader(input_path, false);
				const auto input_archive = get_archive_from_metadata_reader(input_metadata_reader);
				const auto input_stream_id = input_archive->get_stream_id(stream_names::HISTORY);
				if (input_stream_id == -1)
					return HistoryItem::Input::NoItem;

				std::vector<uint64_t> new_ids; //of the items of the input
				std::vector<uint8_t> serialized;
				uint64_t meta;
				while (input_archive->get_part(input_stream_id, serialized, meta))
				{
					HistoryItem item;
					item.load(serialized);
					for (auto& input : item.inputs)
						if (input.item != HistoryItem::Input::NoItem)
							input.item = new_ids.at(input.item);
					serialized.clear();
					item.serialize(serialized);

					const auto [it, is_new] = stored.try_emplace(serialized, stored.size());
					if (is_new && !archive->add_part(stream_id, serialized))
						throw std::runtime_error("Error rewriting history from " + input_path);
					new_ids.push_back(it->second);
				}
				return new_ids.empty() ? HistoryItem::Input::NoItem : new_ids.back();
			}

		public:
			//path - of the database being written
			//created_from - optional paths of the databases from which the current one is being created; their histories are copied
			HistoryWriter(archive_output_t* archive, const std::string& path, const std::vector<std::string>& created_from):
				archive(archive),
				stream_id(archive->register_stream(stream_names::HISTORY))
			{
				if (stream_id == -1)
					throw std::runtime_error("Cannot create stream " + stream_names::HISTORY);

				cur_item.open_time = get_cur_time();
				cur_item.output = path;

				//mkokot_TODO: by default false, because there are issues if for example multiple threads creates multiple kmcdbs at once and each is capturing
				//maybe we can fix this somehow, but for now lets keep it turned off
				CaptureStdCout(false);
				CaptureStdCerr(false);

				//the same item may come from many inputs (the same database given twice, or used to make many of them): stored once.
				//Without this the history of a database made many times from itself would double each time
				std::map<std::vector<uint8_t>, uint64_t> stored;
				for (const auto& input_path : created_from)
					cur_item.inputs.push_back({ input_path, copy_history(input_path, stored) });
			}

			void Finish()
			{
				assert(!is_finished);
				is_finished = true;

				capture_std_cout.reset();
				capture_std_cerr.reset();

				capture_command_line_system_and_hw_info();
				cur_item.mem_peak_bytes = getPeakRSS();
				cur_item.close_time = get_cur_time();

				std::vector<uint8_t> serialized;
				//previous items were serialized/copied from prev archive in ctor
				cur_item.serialize(serialized);

				if (!archive->add_part(stream_id, serialized))
					throw std::runtime_error("Error saving history item");
			}

			bool CaptureStdCout(bool do_capture)
			{
				return capture_ostream_impl(do_capture, capture_std_cout, std::cout,  cur_item.std_cout);
			}
			bool CaptureStdCerr(bool do_capture)
			{
				return capture_ostream_impl(do_capture, capture_std_cerr, std::cerr, cur_item.std_cerr);
			}

			HistoryItem& GetHistoryItem()
			{
				return cur_item;
			}
			~HistoryWriter()
			{
				if (is_finished)
					return;
				try
				{
					Finish();
				}
				catch (...)
				{
				}
			}
		};
	}

	template<typename VALUE_T, typename BIN_T>
	class WriterBase
	{
	private:
		const std::string& path;
		bool is_closed = false;
		
	protected:
		archive_output_t archive;
		//after archive, so destroyed before it: if Close failed, the destructors of bins that are not closed yet still write
		std::vector<std::unique_ptr<BIN_T>> bins{};

		detail::Metadata metadata;

	private:
		detail::HistoryWriter history_writer;

		archive_output_t* open_archive()
		{
			archive_output_t::params_t archive_params;
			//kmcdb does not use the metadata of parts (they are always 0). Without them a part (or a piece of it) is one read of the file,
			//with them a second, small read is needed first
			archive_params.archive_version = 2;
			archive_params.parts_metadata_empty = true;
			//mkokot_TODO: rozwazyc czy wyeksponowac mozliwosc wyboru:
			//  -  czy buforowane czy niebuforowane
			//  -  czy z reopen czy bez
			//if (!archive.open_file_unbuffered(path, false, archive_params))
			//if (!archive.open_file_low_level(path))
			//32 MiB and 8: the defaults of the archive (size of a buffer and number of buffers waiting for the writing thread)
			if (!archive.open_file_low_level_threaded(path, 32 << 20, 8, archive_params))
				throw std::runtime_error("Cannot open file " + path);

			return &archive;
		}
	protected:

		//created_from - optional paths to databases from which the current one is being created (for the history)
		//sample_names - not obligatory but possible, if given must be of appropriate size
		template<typename REPRESENTATION_CONFIG_T>
		WriterBase(const Config& config,
			const std::string& path,
			detail::KmersRepresentation kmers_representation,
			const REPRESENTATION_CONFIG_T& representation_config,
			const std::vector<std::string>& created_from,
			const std::vector<std::string>& sample_names
			):
			path(path),
			metadata(config, detail::ToValueTypes<VALUE_T>(), kmers_representation, representation_config),
			history_writer(open_archive(), path, created_from)
		{
			detail::IterateValues(VALUE_T{}, [&]<typename T>(auto idx, T& /*val*/)
			{
				if constexpr (!std::is_integral_v<T>)
				{
					if (sizeof(T) != config.num_bytes_single_value[idx])
						throw std::runtime_error("For float/double VALUE_T num_bytes_single_value must be sizeof(VALUE_T)");
				}
			});

			//store sample names
			if (!sample_names.empty())
			{
				if (config.num_samples != sample_names.size())
					throw std::runtime_error("Error: wrong number of sample names, should be 0 or " + std::to_string(config.num_samples) + ", but is " + std::to_string(sample_names.size()));

				const auto sample_names_stream_id = archive.register_stream(stream_names::SAMPLE_NAMES);

				if (sample_names_stream_id == -1)
					throw std::runtime_error("Cannot create stream " + stream_names::SAMPLE_NAMES);

				std::vector<uint8_t> serialized;
				for (const auto& sample_name : sample_names)
					refresh::serialization::serialize_string_with_len(sample_name, serialized);

				if (!archive.add_part(sample_names_stream_id, serialized))
					throw std::runtime_error("Error saving stream names");
			}

		}

	public:

		bool CaptureStdCout(bool do_capture)
		{
			return history_writer.CaptureStdCout(do_capture);
		}

		bool CaptureStdCerr(bool do_capture)
		{
			return history_writer.CaptureStdCerr(do_capture);
		}

		void AppendAdditionalInfo(const std::string& info)
		{
			history_writer.GetHistoryItem().info += info;
		}

		//for the history; program: name and version, config_json: a JSON object with the parameters of the run (see JsonObject);
		//before Close
		void SetRunInfo(const std::string& program, const std::string& config_json)
		{
			history_writer.GetHistoryItem().program = program;
			history_writer.GetHistoryItem().config = config_json;
		}

		BIN_T* GetBin(uint32_t id)
		{
			return bins[id].get();
		}

		//may be called only once, and before close
		//sample_names must be of a valid size
		void SetSampleNames(const std::vector<std::string>& sample_names)
		{
			assert(sample_names.size() == metadata.config.num_samples);
			assert(!is_closed);

		}


		//histograms of one kind: one for each sample (see counts_histogram.h); once for each kind, before Close
		void SetCountsHistograms(const std::vector<CountsHistogram>& histograms)
		{
			if (is_closed)
				throw std::runtime_error("SetCountsHistograms after Close");
			if (histograms.empty())
				return;
			const CountsHistogramKind kind = histograms.front().kind;
			for (const auto& histogram : histograms)
				if (histogram.kind != kind)
					throw std::runtime_error("SetCountsHistograms: histograms of different kinds");
			const std::string& stream_name = stream_names::counts_histogram(kind);
			if (archive.get_stream_id(stream_name) != -1)
				throw std::runtime_error("SetCountsHistograms called twice for the " + to_string(kind) + " histograms");
			const int histogram_stream_id = archive.register_stream(stream_name);
			if (histogram_stream_id == -1)
				throw std::runtime_error("Cannot create stream " + stream_name);
			for (const auto& histogram : histograms)
				if (!archive.add_part(histogram_stream_id, detail::serialize_counts_histogram(histogram)))
					throw std::runtime_error("Cannot store the histogram of counts");
		}

		//the limits of counts of all samples (see CountLimits in counts_histogram.h); once, before Close
		void SetCountLimits(const std::vector<CountLimits>& limits)
		{
			if (is_closed)
				throw std::runtime_error("SetCountLimits after Close");
			const auto& config = metadata.config;
			if (limits.size() != (config.values_layout == ValuesLayout::SamplesBitmask ? config.num_bitmask_samples : config.num_samples))
				throw std::runtime_error("SetCountLimits: wrong number of samples: " + std::to_string(limits.size()));
			if (archive.get_stream_id(stream_names::COUNT_LIMITS) != -1)
				throw std::runtime_error("SetCountLimits called twice");
			const int limits_stream_id = archive.register_stream(stream_names::COUNT_LIMITS);
			if (limits_stream_id == -1)
				throw std::runtime_error("Cannot create stream " + stream_names::COUNT_LIMITS);
			if (!archive.add_part(limits_stream_id, detail::serialize_count_limits(limits)))
				throw std::runtime_error("Cannot store the limits of counts");
		}

		//dtor will also close, but the possible exceptions will be silenced
		//having this method the caller may catch the exception and handle it
		void Close()
		{
			if (is_closed)
				return;
			is_closed = true;

			history_writer.Finish();

			for (auto& bin : bins)
				bin->Close();

			std::vector<uint8_t> metadata_serialized;
			metadata.serialize(metadata_serialized);
			auto res = archive.add_part(archive.register_stream(stream_names::METADATA), metadata_serialized, 0);
			if (!res)
				throw std::runtime_error("Cannot store metadata");

			//writes the last buffers, so here a full disk may be noticed
			if (!archive.close())
				throw std::runtime_error("Cannot write file " + path);
		}
		~WriterBase() noexcept
		{
			try
			{
				Close();
			}
			catch (...)
			{
			}
		}
	};

	//just k-mer, no lut
	template<typename VALUE_T>
	class WriterSortedPlain : public WriterBase<VALUE_T, BinWriterSortedPlain<VALUE_T>>
	{
		using BIN_T = BinWriterSortedPlain<VALUE_T>;
		using WriterBase<VALUE_T, BIN_T>::archive;
		using WriterBase<VALUE_T, BIN_T>::bins;
	public:
		WriterSortedPlain(
			const Config& config,
			const ConfigSortedPlain& representation_config,
			const std::string& path,
			const std::vector<std::string>& created_from = {},
			const std::vector<std::string>& sample_names = {},
			size_t max_part_size = 1ull << 20) :

			WriterBase<VALUE_T, BIN_T>(
				config,
				path,
				detail::KmersRepresentation::SortedPlain,
				representation_config,
				created_from,
				sample_names)
		{
			bins.reserve(config.signature_config.num_bins);
			for (uint64_t i = 0; i < config.signature_config.num_bins; ++i)
				bins.emplace_back(std::make_unique<BinWriterSortedPlain<VALUE_T>>(
					i,
					&archive,
					config.signature_config.kmer_len,
					config.num_samples,
					config.num_bytes_single_value,
					max_part_size));

		}
	};

	template<typename VALUE_T>
	class WriterSortedWithLUTRaw : public WriterBase<VALUE_T, BinWriterSortedWithLUTRaw<VALUE_T>>
	{
		using BIN_T = BinWriterSortedWithLUTRaw<VALUE_T>;
		using WriterBase<VALUE_T, BIN_T>::archive;
		using WriterBase<VALUE_T, BIN_T>::bins;
		using WriterBase<VALUE_T, BIN_T>::metadata;
	public:
		WriterSortedWithLUTRaw(
			const Config& config,
			const ConfigSortedWithLUT& representation_config,
			const std::string& path,
			const std::vector<std::string>& created_from = {},
			const std::vector<std::string>& sample_names = {}
			) :
			WriterBase<VALUE_T, BIN_T>(
				config,
				path,
				detail::KmersRepresentation::SortedWithLUT,
				representation_config,
				created_from,
				sample_names)
		{
			bins.reserve(config.signature_config.num_bins);
			for (uint64_t i = 0; i < config.signature_config.num_bins; ++i)
				bins.emplace_back(std::make_unique<BinWriterSortedWithLUTRaw<VALUE_T>>(
					i,
					&archive,
					config.signature_config.kmer_len,
					config.num_samples,
					representation_config.lut_prefix_len,
					config.num_bytes_single_value));
		}

		void ChangeLutPrefixLen(uint64_t new_lut_prefix_len)
		{
			std::get<ConfigSortedWithLUT>(metadata.representation_config).lut_prefix_len = new_lut_prefix_len;
			for (auto& bin : bins)
				bin->ChangeLutPrefixLen(new_lut_prefix_len);
		}
	};

	template<typename VALUE_T>
	class WriterSortedWithLUT : public WriterBase<VALUE_T, BinWriterSortedWithLUT<VALUE_T>>
	{
		using BIN_T = BinWriterSortedWithLUT<VALUE_T>;
		using WriterBase<VALUE_T, BIN_T>::archive;
		using WriterBase<VALUE_T, BIN_T>::bins;
	public:
		WriterSortedWithLUT(
			const Config& config,
			const ConfigSortedWithLUT& representation_config,
			const std::string& path,
			const std::vector<std::string>& created_from = {},
			const std::vector<std::string>& sample_names = {},
			size_t max_part_size = 1ull << 23) :
			WriterBase<VALUE_T, BIN_T>(
				config,
				path,
				detail::KmersRepresentation::SortedWithLUT,
				representation_config,
				created_from,
				sample_names)
		{
			bins.reserve(config.signature_config.num_bins);
			for (uint64_t i = 0; i < config.signature_config.num_bins; ++i)
				bins.emplace_back(std::make_unique<BinWriterSortedWithLUT<VALUE_T>>(
					i,
					&archive,
					config.signature_config.kmer_len,
					config.num_samples,
					representation_config.lut_prefix_len,
					config.num_bytes_single_value, max_part_size));
		}
	};
}
#endif // ! WRITERS_H_
