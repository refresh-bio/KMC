#ifndef COUNTS_HISTOGRAM_H_
#define COUNTS_HISTOGRAM_H_

#include "utils.h"
#include "stream_names.h"
#include "metadata_reader.h"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace kmcdb
{
	//************************************************************************************************************
	// The histogram of counts of one sample: how many k-mers have a given count. Two kinds, which mean different things:
	// - Input: the counts of the k-mers in the input of kmc (all of them, also the k-mers that are not in the database
	//   because of -ci/-cx, and without the limit of counters -cs). It stays true for a database
	//   made from this one by an operation that keeps the input and the counts (e.g. reduce), not after e.g. a union;
	// - Content: the counts of the k-mers in the database (the counters as stored), e.g. of the output of an
	//   operation on databases, where the input histograms cannot be merged.
	//
	// Each kind is an optional stream (stream_names::INPUT_HISTOGRAM, CONTENT_HISTOGRAM) with one part per sample. A database
	// without it has no histogram of that kind: the readers do not guess one from the counters.
	//
	// A histogram may be exact only in a range of counts, [exact_from, at_least_from): it says nothing about counts below
	// exact_from (e.g. k-mers below -ci of a Content histogram), and the item with the count at_least_from, if given, has all
	// k-mers with at least that count (e.g. counters saturated at -cs, or counts limited by the program that counted
	// the k-mers).
	//************************************************************************************************************
	enum class CountsHistogramKind { Input, Content };

	inline std::string to_string(CountsHistogramKind kind)
	{
		return kind == CountsHistogramKind::Input ? "input" : "content";
	}

	struct CountsHistogram
	{
		CountsHistogramKind kind = CountsHistogramKind::Input;

		//(count, number of k-mers with this count), in increasing order of counts, only counts that occur
		std::vector<std::pair<uint64_t, uint64_t>> items;

		//the smallest count that is exact (at least 1): nothing is known about smaller ones, and no item has them
		uint64_t exact_from = 1;

		//0: all counts from exact_from on are exact. Otherwise counts are exact only below this value, and the item with this
		//value has all k-mers with at least that count; no item has a larger count.
		uint64_t at_least_from{};

		bool IsFull() const { return exact_from == 1 && at_least_from == 0; }
	};

	namespace stream_names
	{
		inline const std::string& counts_histogram(CountsHistogramKind kind)
		{
			return kind == CountsHistogramKind::Input ? INPUT_HISTOGRAM : CONTENT_HISTOGRAM;
		}
	}

	namespace detail
	{
		//the rules of CountsHistogram (kind is not checked: it is the stream)
		inline bool counts_histogram_is_valid(const CountsHistogram& histogram)
		{
			const auto& items = histogram.items;
			if (histogram.exact_from == 0 || (histogram.at_least_from && histogram.at_least_from < histogram.exact_from))
				return false;
			for (size_t i = 0; i < items.size(); ++i)
				if (items[i].first < histogram.exact_from || (i && items[i].first <= items[i - 1].first))
					return false;
			return histogram.at_least_from == 0 || items.empty() || items.back().first <= histogram.at_least_from;
		}

		//The numbers of k-mers with small counts are stored as a plain array (for counts exact_from, exact_from + 1, ...,
		//exact_from + plain_size - 1, also zeros), the others as pairs: dense small counts take less space without their
		//counts, sparse large ones would make the array huge; the split is where the whole takes the least space. All numbers
		//of k-mers take the same number of bytes (as many as the largest one needs), all counts of the pairs too.
		// uint64_t: exact_from, at_least_from, bytes of a number of k-mers, bytes of a count, plain_size, number of pairs
		// plain array, pairs (count, number of k-mers)
		inline std::vector<uint8_t> serialize_counts_histogram(const CountsHistogram& histogram)
		{
			if (!counts_histogram_is_valid(histogram))
				throw std::runtime_error("Histogram of counts: the counts must be increasing and in [exact_from, at_least_from]");
			const auto& items = histogram.items;
			const uint64_t first = histogram.exact_from;
			uint64_t max_n_kmers = 0;
			for (const auto& item : items)
				max_n_kmers = (std::max)(max_n_kmers, item.second);

			auto bytes_for = [](uint64_t x) { return (std::max<uint64_t>)(1, (std::bit_width(x) + 7) / 8); };
			const uint64_t n_kmers_bytes = bytes_for(max_n_kmers);
			const uint64_t count_bytes = bytes_for(items.empty() ? 0 : items.back().first);

			//the plain array up to the count of one of the items, or none: what takes the least space
			size_t n_plain_items = 0;
			uint64_t best_size = items.size() * (count_bytes + n_kmers_bytes);
			for (size_t i = 0; i < items.size() && items[i].first - first < best_size; ++i) //a longer array takes more than best_size
			{
				const uint64_t size = (items[i].first - first + 1) * n_kmers_bytes + (items.size() - i - 1) * (count_bytes + n_kmers_bytes);
				if (size <= best_size)
				{
					best_size = size;
					n_plain_items = i + 1;
				}
			}
			const uint64_t plain_size = n_plain_items ? items[n_plain_items - 1].first - first + 1 : 0;
			const uint64_t n_pairs = items.size() - n_plain_items;

			std::vector<uint8_t> res;
			for (const uint64_t x : { histogram.exact_from, histogram.at_least_from, n_kmers_bytes, count_bytes, plain_size, n_pairs })
				refresh::serialization::serialize_little_endian(x, res);
			const size_t header_size = res.size();
			res.resize(header_size + plain_size * n_kmers_bytes + n_pairs * (count_bytes + n_kmers_bytes)); //zeros
			for (size_t i = 0; i < n_plain_items; ++i)
			{
				uint8_t* ptr = res.data() + header_size + (items[i].first - first) * n_kmers_bytes;
				refresh::serialization::serialize_little_endian(items[i].second, ptr, n_kmers_bytes);
			}
			uint8_t* ptr = res.data() + header_size + plain_size * n_kmers_bytes;
			for (size_t i = n_plain_items; i < items.size(); ++i)
			{
				refresh::serialization::serialize_little_endian(items[i].first, ptr, count_bytes);
				refresh::serialization::serialize_little_endian(items[i].second, ptr, n_kmers_bytes);
			}
			return res;
		}

		inline CountsHistogram load_counts_histogram(const std::vector<uint8_t>& data, CountsHistogramKind kind)
		{
			const auto error = [kind] { return std::runtime_error("Histogram of counts: wrong data in stream " + stream_names::counts_histogram(kind)); };
			constexpr size_t header_size = 6 * sizeof(uint64_t);
			if (data.size() < header_size)
				throw error();

			CountsHistogram res;
			res.kind = kind;
			uint64_t n_kmers_bytes, count_bytes, plain_size, n_pairs;
			size_t pos{};
			for (uint64_t* x : { &res.exact_from, &res.at_least_from, &n_kmers_bytes, &count_bytes, &plain_size, &n_pairs })
				refresh::serialization::load_little_endian(*x, data, pos);

			const uint64_t size = data.size() - header_size;
			if (res.exact_from == 0 || n_kmers_bytes < 1 || n_kmers_bytes > 8 || count_bytes < 1 || count_bytes > 8 ||
				plain_size > size || n_pairs > size || //so the products and the sum below do not overflow
				plain_size * n_kmers_bytes + n_pairs * (count_bytes + n_kmers_bytes) != size ||
				res.exact_from > std::numeric_limits<uint64_t>::max() - plain_size)
				throw error();

			for (uint64_t i = 0; i < plain_size; ++i)
			{
				uint64_t n_kmers{};
				refresh::serialization::load_little_endian(n_kmers, data, pos, n_kmers_bytes);
				if (n_kmers)
					res.items.emplace_back(res.exact_from + i, n_kmers);
			}
			for (uint64_t i = 0; i < n_pairs; ++i)
			{
				uint64_t count{}, n_kmers{};
				refresh::serialization::load_little_endian(count, data, pos, count_bytes);
				refresh::serialization::load_little_endian(n_kmers, data, pos, n_kmers_bytes);
				if (count < res.exact_from + plain_size) //the pairs follow the plain array
					throw error();
				res.items.emplace_back(count, n_kmers);
			}
			//the same rules as when stored
			if (!counts_histogram_is_valid(res))
				throw error();
			return res;
		}
	}

	//the histograms of the given kind of all samples, empty if the database has no histogram of this kind
	inline std::vector<CountsHistogram> LoadCountsHistograms(MetadataReader& metadata_reader, CountsHistogramKind kind)
	{
		const std::string& stream_name = stream_names::counts_histogram(kind);
		auto* archive = detail::get_archive_from_metadata_reader(metadata_reader);
		const int stream_id = archive->get_stream_id(stream_name);
		std::vector<CountsHistogram> res;
		if (stream_id == -1)
			return res;
		const auto n_samples = archive->get_no_parts(stream_id);
		for (size_t i = 0; i < n_samples; ++i)
		{
			std::vector<uint8_t> data;
			uint64_t meta;
			if (!archive->get_part(stream_id, static_cast<int>(i), data, meta))
				throw std::runtime_error("Cannot read stream " + stream_name);
			res.push_back(detail::load_counts_histogram(data, kind));
		}
		return res;
	}

	//************************************************************************************************************
	// The limits kmc used for one sample (-ci, -cx, -cs): the database has the k-mers of the input with counts in
	// [cutoff_min, cutoff_max], and a counter larger than counter_max is stored as counter_max.
	// An optional stream (stream_names::COUNT_LIMITS) with the limits of all samples (with a samples bitmask: of the samples, not
	// of the words). Only for databases made by kmc: the result of an operation on databases does not have all k-mers of an
	// input with counts in a range (e.g. a union), so there the limits are not known.
	//************************************************************************************************************
	struct CountLimits
	{
		static constexpr uint64_t NoLimit = std::numeric_limits<uint64_t>::max();

		uint64_t cutoff_min = 1;
		uint64_t cutoff_max = NoLimit;
		uint64_t counter_max = NoLimit;

		bool operator==(const CountLimits&) const = default;
	};

	namespace detail
	{
		// uint64_t: number of values of a sample, number of samples; then the values of each sample: cutoff_min, cutoff_max, counter_max
		//The number of values is stored, so more of them may follow these three in the future: a reader skips those it does not know.
		constexpr uint64_t COUNT_LIMITS_N_VALUES = 3;

		inline std::vector<uint8_t> serialize_count_limits(const std::vector<CountLimits>& limits)
		{
			std::vector<uint8_t> res;
			refresh::serialization::serialize_little_endian(COUNT_LIMITS_N_VALUES, res);
			refresh::serialization::serialize_little_endian(static_cast<uint64_t>(limits.size()), res);
			for (const auto& x : limits)
				for (const uint64_t value : { x.cutoff_min, x.cutoff_max, x.counter_max })
					refresh::serialization::serialize_little_endian(value, res);
			return res;
		}

		inline std::vector<CountLimits> load_count_limits(const std::vector<uint8_t>& data)
		{
			const auto error = [] { return std::runtime_error("Limits of counts: wrong data in stream " + stream_names::COUNT_LIMITS); };
			constexpr size_t header_size = 2 * sizeof(uint64_t);
			if (data.size() < header_size)
				throw error();
			uint64_t n_values, n_samples;
			size_t pos{};
			refresh::serialization::load_little_endian(n_values, data, pos);
			refresh::serialization::load_little_endian(n_samples, data, pos);

			const uint64_t n_all_values = (data.size() - header_size) / sizeof(uint64_t);
			if ((data.size() - header_size) % sizeof(uint64_t) || n_values < COUNT_LIMITS_N_VALUES ||
				n_all_values % n_values || n_all_values / n_values != n_samples)
				throw error();

			std::vector<CountLimits> res(n_samples);
			for (auto& x : res)
			{
				for (uint64_t* value : { &x.cutoff_min, &x.cutoff_max, &x.counter_max })
					refresh::serialization::load_little_endian(*value, data, pos);
				pos += (n_values - COUNT_LIMITS_N_VALUES) * sizeof(uint64_t);
			}
			return res;
		}
	}

	//the limits of all samples, empty if the database does not have them
	inline std::vector<CountLimits> LoadCountLimits(MetadataReader& metadata_reader)
	{
		auto* archive = detail::get_archive_from_metadata_reader(metadata_reader);
		const int stream_id = archive->get_stream_id(stream_names::COUNT_LIMITS);
		if (stream_id == -1)
			return {};
		std::vector<uint8_t> data;
		uint64_t meta;
		if (!archive->get_part(stream_id, 0, data, meta))
			throw std::runtime_error("Cannot read stream " + stream_names::COUNT_LIMITS);
		return detail::load_count_limits(data);
	}

	//The Content histogram of a sample from its Input histogram and the limits: exactly what counting the stored counters gives.
	//Empty if it does not follow from them, because the input histogram is not exact in the needed range.
	inline std::optional<CountsHistogram> ContentHistogramFromInput(const CountsHistogram& input, const CountLimits& limits)
	{
		if (input.exact_from > (std::max<uint64_t>)(1, limits.cutoff_min))
			return std::nullopt;
		//the last item has all counts from at_least_from on: they must be all above cutoff_max, or all stored as counter_max
		if (input.at_least_from && input.at_least_from <= limits.cutoff_max &&
			!(limits.cutoff_max == CountLimits::NoLimit && input.at_least_from >= limits.cutoff_min && input.at_least_from >= limits.counter_max))
			return std::nullopt;

		CountsHistogram res;
		res.kind = CountsHistogramKind::Content;
		for (const auto& [count, n_kmers] : input.items)
		{
			if (count < limits.cutoff_min || count > limits.cutoff_max)
				continue;
			const uint64_t counter = (std::min)(count, limits.counter_max);
			if (!res.items.empty() && res.items.back().first == counter)
				res.items.back().second += n_kmers;
			else
				res.items.emplace_back(counter, n_kmers);
		}
		return res;
	}
}

#endif // ! COUNTS_HISTOGRAM_H_
