// Count exact, unambiguous human mature miRNAs in single-read small-RNA FASTQ.
// Build: c++ -O2 -std=c++17 count_mirna.cpp -lz -o count_mirna
#include <zlib.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct Feature { std::string name; uint64_t reads = 0, molecules = 0; };

bool read_line(gzFile file, std::string& line) {
    char buf[8192];
    if (!gzgets(file, buf, sizeof(buf))) {
        int status;
        const char* error = gzerror(file, &status);
        if (status != Z_OK && status != Z_STREAM_END) throw std::runtime_error(error);
        return false;
    }
    line.assign(buf);
    if (line.empty() || line.back() != '\n') throw std::runtime_error("Incomplete or oversized FASTQ line");
    line.pop_back();
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return true;
}

int run(const char* reference, const char* path, const std::string& protocol) {
    const bool umi = protocol == "qiaseq-umi";
    const bool truseq = protocol == "truseq-small-rna";
    if (!umi && !truseq && protocol != "archived-insert") throw std::runtime_error("Unknown library protocol");
    std::ifstream ref(reference);
    if (!ref) throw std::runtime_error("Could not open human mature sequence table");
    std::vector<Feature> features;
    std::unordered_map<std::string, int> index;
    std::string name, sequence;
    while (ref >> name >> sequence) {
        auto inserted = index.emplace(sequence, static_cast<int>(features.size()));
        if (!inserted.second) inserted.first->second = -1;
        features.push_back({name});
    }
    if (features.empty()) throw std::runtime_error("Empty reference");
    std::unordered_set<uint64_t> molecules;
    const std::string spacer = "AACTGTAGGCACCATCAAT";
    const std::string adapter = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC";
    const std::string seed = adapter.substr(0, 8);
    gzFile file = gzopen(path, "rb");
    if (!file) throw std::runtime_error("Could not open FASTQ");
    gzbuffer(file, 256 * 1024);
    std::string header, read, plus, quality;
    uint64_t total = 0, eligible = 0, ambiguous = 0, assigned = 0, dedup = 0;
    while (read_line(file, header)) {
        if (!read_line(file, read) || !read_line(file, plus) || !read_line(file, quality)
            || header.empty() || header[0] != '@' || plus.empty() || plus[0] != '+' || read.size() != quality.size())
            throw std::runtime_error("Invalid FASTQ record");
        ++total;
        uint64_t tag = 0;
        if (umi) {
            auto pos = read.find(spacer);
            if (pos == std::string::npos || read.size() < pos + spacer.size() + 12) continue;
            const auto offset = pos + spacer.size();
            bool valid = true;
            for (auto j = offset; j < offset + 12; ++j) {
                auto base = std::string_view("ACGT").find(read[j]);
                if (base == std::string_view::npos) { valid = false; break; }
                tag = (tag << 2) | base;
            }
            if (!valid) continue;
            read.resize(pos);
        } else if (truseq) {
            // Short fixed-cycle reads may end partway through the 3-prime adapter.
            // Accept only an exact match across its observable sequence (at least 8 bases).
            auto pos = read.find(seed);
            while (pos != std::string::npos) {
                const auto overlap = std::min(adapter.size(), read.size() - pos);
                if (read.compare(pos, overlap, adapter, 0, overlap) == 0) break;
                pos = read.find(seed, pos + 1);
            }
            if (pos == std::string::npos) continue;
            read.resize(pos);
        }
        if (read.size() < 15 || read.find_first_not_of("ACGT") != std::string::npos) continue;
        ++eligible;
        auto hit = index.find(read);
        if (hit == index.end()) continue;
        if (hit->second < 0) { ++ambiguous; continue; }
        auto& target = features.at(hit->second);
        ++target.reads; ++assigned;
        if (!umi || molecules.insert((static_cast<uint64_t>(hit->second) << 24) | tag).second) {
            ++target.molecules; ++dedup;
        }
    }
    if (gzclose(file) != Z_OK) throw std::runtime_error("Damaged gzip stream");
    std::cout << "#qc\t" << total << '\t' << eligible << '\t' << ambiguous << '\t' << assigned << '\t' << dedup << '\n';
    for (const auto& f : features)
        if (f.reads) std::cout << f.name << '\t' << f.reads << '\t' << f.molecules << '\n';
    return 0;
}
int main(int argc, char** argv) {
    if (argc != 4) { std::cerr << "Usage: count_mirna human.tsv reads.fastq.gz protocol\n"; return 2; }
    try { return run(argv[1], argv[2], argv[3]); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
