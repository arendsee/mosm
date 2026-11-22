#pragma once

#include "bio/bio-cpp/bio.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#ifndef MOSM_FASTA_PIECE_BYTES
#define MOSM_FASTA_PIECE_BYTES (std::size_t{1} << 20)
#endif

// Pieces end only at entry boundaries, so each piece is valid text on its
// own and an entry longer than the target is one piece.
inline std::vector<std::string> toFastaEntries(const std::vector<BioNamedSeq>& reads) {
    constexpr std::size_t target = MOSM_FASTA_PIECE_BYTES;
    std::vector<std::string> pieces;

    std::size_t i = 0;
    while (i < reads.size()) {
        std::size_t total = 0;
        std::size_t j = i;
        while (j < reads.size() && total < target) {
            total += reads[j].ann.size() + reads[j].bases.size() + 3;  // '>' + 2 '\n'
            ++j;
        }

        std::string& out = pieces.emplace_back();
        out.reserve(total);
        for (; i < j; ++i) {
            const std::string&               header = reads[i].ann;
            const std::vector<std::uint8_t>& seq    = reads[i].bases;

            out.push_back('>');
            out.append(header);
            out.push_back('\n');
            out.append(reinterpret_cast<const char*>(seq.data()), seq.size());
            out.push_back('\n');
        }
    }

    return pieces;
}
