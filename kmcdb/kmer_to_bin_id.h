#ifndef KMER_TO_BIN_ID_H_
#define KMER_TO_BIN_ID_H_

#include "mmer.h"
#include "kmer.h"
#include "metadata.h"
#include "signature_to_bin.h"
#include <cstdint>
#include <utility>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <cassert>
#include <type_traits>
#include <limits>
#include <refresh/hash_tables/lib/hash_functions.h>

namespace kmcdb
{
	namespace detail
	{
		//mkokot_TODO: na razie sobie to tak pisze, ale pewnie trzeba bedzie to gdzies przeneisc
		template<unsigned SIZE, typename MMER_T>
		uint64_t get_signature(const CKmer<SIZE>& kmer, uint64_t kmer_len, uint64_t mmer_len)
		{
			MMER_T min_mmer(static_cast<uint32_t>(mmer_len));
			MMER_T cur_mmer(static_cast<uint32_t>(mmer_len));

		
			//auto pos = static_cast<uint32_t>(2 * kmer_len - 2);
			auto pos = SIZE * 64 - 2;
			for (uint32_t i = 0; i < mmer_len; ++i, pos -= 2)
				cur_mmer.insert(kmer.get_2bits(pos));

			MMER_T min_mmr(cur_mmer);
			for (uint64_t i = mmer_len; i < kmer_len; ++i, pos -=2)
			{
				cur_mmer.insert(kmer.get_2bits(pos));

				if (cur_mmer < min_mmr)
					min_mmr = cur_mmer;
			}
			return min_mmr.get();
		}

		//mkokot_TODO: move to base class
		template<unsigned SIZE>
		uint64_t get_signature(
			SignatureSelectionScheme signature_selection_scheme,
			const CKmer<SIZE>& kmer,
			uint64_t kmer_len,
			uint64_t signature_len
		)
		{
			switch (signature_selection_scheme)
			{
				//mkokot_TODO: I think kmcdb should be source of truth regarding what is mmer, and how we hash (which murmur we use, or if murmur at all)
				//mkokot_TODO: AND this is very important for consistency
				//I probably should move it here to kmcdb and kmcdb should provide mmer class (if even needed, because maybe not)
				//and how we assign to bins
			case SignatureSelectionScheme::HashMinimizer:
				return detail::get_signature<SIZE, MmerHashMinimizer<MmerHash>>(kmer,
					kmer_len, signature_len);
			}
			throw std::runtime_error("signature_selection_scheme not covered by switch statement");
		}
	}

	//signature_to_bin: made from the same config
	template<unsigned SIZE>
	uint32_t get_bin_id(const CKmer<SIZE>& kmer, const SignatureConfig& config, const SignatureToBin& signature_to_bin)
	{
		if (config.num_bins == 1) //no signature: signature_len may be 0 (SignatureConfig::UsesSignature)
			return 0;
		return signature_to_bin(static_cast<uint32_t>(
			detail::get_signature(config.signature_selection_scheme, kmer, config.kmer_len, config.signature_len)));
	}
}

#endif
