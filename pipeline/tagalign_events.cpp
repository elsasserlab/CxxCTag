// Stream gzip BED read intervals to primary-chromosome endpoint files.
// Each uint32 event encodes 2*position + (end ? 1 : 0), native little endian.
#include <zlib.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>
#include <map>
#include <stdexcept>
int main(int argc, char** argv) {
  if (argc < 3) return 2;
  std::map<std::string, FILE*> files;
  std::map<std::string, std::vector<uint32_t>> buffers;
  for (int i = 1; i <= 24; ++i) {
    std::string c = i <= 22 ? "chr" + std::to_string(i) : i == 23 ? "chrX" : "chrY";
    files[c] = fopen((std::string(argv[1]) + "/" + c + ".events").c_str(), "wb");
    if (!files[c]) throw std::runtime_error("Cannot open event output");
  }
  unsigned long long count = 0, bases = 0;
  char line[65536], chrom[256]; unsigned start, end;
  for (int a = 2; a < argc; ++a) {
    gzFile in = gzopen(argv[a], "rb");
    if (!in) throw std::runtime_error("Cannot open gzip BED");
    while (gzgets(in, line, sizeof(line))) {
      if (sscanf(line, "%255s\t%u\t%u", chrom, &start, &end) != 3) throw std::runtime_error("Invalid BED");
      auto it = files.find(chrom);
      if (it == files.end()) continue;
      if (end <= start || end > 1000000000) throw std::runtime_error("Invalid interval");
      auto& b = buffers[chrom]; b.push_back(2*start); b.push_back(2*end+1);
      if (b.size() >= 100000) { fwrite(b.data(), sizeof(uint32_t), b.size(), it->second); b.clear(); }
      ++count; bases += end - start;
    }
    int error; gzerror(in, &error);
    if (error != Z_OK && error != Z_STREAM_END) throw std::runtime_error("gzip read failed");
    gzclose(in);
  }
  for (auto& it : files) {
    auto& b = buffers[it.first]; fwrite(b.data(), sizeof(uint32_t), b.size(), it.second); fclose(it.second);
  }
  printf("%llu\t%llu\n", count, bases);
}
