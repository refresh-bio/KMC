#ifndef SIGNATURE_TO_BIN_H_
#define SIGNATURE_TO_BIN_H_

//From an m-mer to the number of a bin: the only place where it is defined. All programs must agree,
//otherwise k-mers are looked for in wrong bins. A change of anything here changes the bins, so also the format of the database.

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

#include <refresh/hash_tables/lib/hash_functions.h>
#include <refresh/math/lib/div_mod.h>
#include "metadata.h"

namespace kmcdb
{
	//the hash of an m-mer (the smaller of it and its reverse complement); the signature of a k-mer is the smallest of them.
	using MmerHash = refresh::hash::MurMurSeeded<uint32_t>;

	//The bin of a signature: signature % num_bins, without a division (fast_div_mod is exact for all 32-bit signatures).
	//Its constant depends on the number of bins and needs a division, so make the object once, not for each signature
	class SignatureToBin
	{
		refresh::math::fast_div_mod<uint32_t> num_bins;

		//checked before fast_div_mod is made: it divides by the number of bins
		static uint32_t checked_num_bins(uint64_t num_bins, SignatureToBinMapping mapping)
		{
			if (mapping != SignatureToBinMapping::Modulo)
				throw std::runtime_error("this mapping of signatures to bins is not supported: " + detail::to_string(mapping));
			if (num_bins == 0 || num_bins > std::numeric_limits<uint32_t>::max())
				throw std::runtime_error("wrong number of bins: " + std::to_string(num_bins));
			return static_cast<uint32_t>(num_bins);
		}

	public:
		SignatureToBin(uint64_t num_bins, SignatureToBinMapping mapping) :
			num_bins(checked_num_bins(num_bins, mapping))
		{
		}

		explicit SignatureToBin(const SignatureConfig& config) :
			SignatureToBin(config.num_bins, config.signature_to_bin_mapping)
		{
		}

		uint32_t operator()(uint32_t signature) const
		{
			return num_bins.mod(signature);
		}
	};
}

#endif
