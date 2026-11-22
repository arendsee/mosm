#pragma once

#include "bio/bio-cpp/bio.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

inline std::string toFastaEntries(const std::vector<BioNamedSeq>& reads) {
    std::string out;

    std::size_t total = 0;
    for (const auto& r : reads) {
        total += r.ann.size() + r.bases.size() + 3;  // '>' + 2 '\n'
    }
    out.reserve(total);

    for (const auto& r : reads) {
        const std::string&               header = r.ann;
        const std::vector<std::uint8_t>& seq    = r.bases;

        out.push_back('>');
        out.append(header);
        out.push_back('\n');
        out.append(reinterpret_cast<const char*>(seq.data()), seq.size());
        out.push_back('\n');
    }

    return out;
}
