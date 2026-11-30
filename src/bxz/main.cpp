// SPDX-License-Identifier: 0BSD
#include <lzma.h>
#include <zlib.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <deque>
#include <fstream>
#include <future>
#include <getopt.h>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using std::string;
using std::runtime_error;

struct Options {
    std::vector<string> inputs;
    string output, dir;
    unsigned threads = 1;
    uint64_t batch = 0;
    bool fast = false;
};

static bool ends_with(const string &s, const string &suffix)
{
    return s.size() >= suffix.size()
        && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static uint64_t batch_bytes(string value)
{
    long double scale = 1e6L;
    if (ends_with(value, "G")) {
        scale = 1e9L;
        value.pop_back();
    } else if (ends_with(value, "M")) {
        value.pop_back();
    }
    size_t used;
    long double bytes = std::stold(value, &used) * scale;
    if (used != value.size() || !(bytes >= 1 && bytes < std::ldexp(1.L, 64)))
        throw runtime_error("invalid batch size");
    return static_cast<uint64_t>(std::round(bytes));
}

static Options options(int argc, char **argv)
{
    Options o;
    static const option opts[] = {
        {"threads", required_argument, nullptr, 'T'}, {"dir", required_argument, nullptr, 'd'},
        {"prefix", required_argument, nullptr, 'd'}, {"batch-size", required_argument, nullptr, 'b'},
        {"max-size", required_argument, nullptr, 'b'}, {"fast", no_argument, nullptr, 'f'},
        {"small", no_argument, nullptr, 's'}, {"help", no_argument, nullptr, 'h'}, {}
    };
    bool output_option = false;
    int c;
    while ((c = getopt_long(argc, argv, "T:d:i:o:9h", opts, nullptr)) != -1) {
        switch (c) {
        case 'T': {
            const char *end = optarg + strlen(optarg);
            auto parsed = std::from_chars(optarg, end, o.threads);
            const unsigned cap = static_cast<unsigned>(std::max(1L, sysconf(_SC_NPROCESSORS_ONLN) / 2));
            if (parsed.ec != std::errc() || parsed.ptr != end || o.threads > cap)
                throw runtime_error("invalid thread count (maximum " + std::to_string(cap) + ")");
            if (o.threads == 0) o.threads = cap;
            break;
        }
        case 'd': o.dir = optarg; break;
        case 'i': o.inputs.emplace_back(optarg); break;
        case 'o': o.output = optarg; output_option = true; break;
        case 'b': o.batch = batch_bytes(optarg); break;
        case 'f': o.fast = true; break;
        case 's': case '9': o.fast = false; break;
        case 'h':
            std::puts("bxz [--fast|--small] [-T N] [-d DIR] [--batch-size MB] LIST OUTPUT\n"
                      "bxz [options] -i INPUT OUTPUT | bxz [options] -o OUTPUT INPUT...");
            std::exit(0);
        default: throw runtime_error("invalid option (see --help)");
        }
    }
    if (output_option) {
        o.inputs.insert(o.inputs.end(), argv + optind, argv + argc);
    } else if (!o.inputs.empty() && argc - optind == 1) {
        o.output = argv[optind];
    } else if (o.inputs.empty() && argc - optind == 2) {
        std::ifstream list(argv[optind]);
        if (!list) throw runtime_error(string("cannot open list: ") + argv[optind]);
        string path;
        while (std::getline(list, path)) {
            if (ends_with(path, "\r")) path.pop_back();
            if (path.find_first_not_of(" \t") != string::npos) o.inputs.push_back(path);
        }
        if (list.bad()) throw runtime_error("error reading list");
        o.output = argv[optind + 1];
    } else throw runtime_error("expected LIST OUTPUT or direct inputs (see --help)");
    if (o.inputs.empty() || o.output.empty()) throw runtime_error("missing inputs or output");
    if (o.batch && o.output == "-") throw runtime_error("batching requires an output prefix");
    while (ends_with(o.dir, "/")) o.dir.pop_back();
    if ((!o.dir.empty() && o.dir.front() == '/') || ("/" + o.dir + "/").find("/../") != string::npos)
        throw runtime_error("archive directory must be a safe relative path");
    return o;
}

static std::vector<string> basenames(const Options &o)
{
    std::map<string, size_t> seen;
    std::vector<string> names;
    for (size_t i = 0; i < o.inputs.size(); ++i) {
        const auto &path = o.inputs[i];
        string base = path.substr(path.find_last_of('/') + 1);
        if (ends_with(base, ".gz")) base.resize(base.size() - 3);
        if (base.empty() || base == "." || base == "..") throw runtime_error("invalid member: " + path);
        auto inserted = seen.emplace(base, i);
        if (!inserted.second)
            throw runtime_error("duplicate member: " + o.inputs[inserted.first->second] + " and " + path);
        names.push_back(std::move(base));
    }
    return names;
}

static string normalized(const string &path)
{
    gzFile file = gzopen(path.c_str(), "rb"); // zlib also passes through plain FASTA.
    if (!file) throw runtime_error("cannot open " + path);
    std::unique_ptr<gzFile_s, decltype(&gzclose)> handle(file, gzclose);
    std::array<char, 65536> buffer;
    string raw;
    int n;
    while ((n = gzread(file, buffer.data(), buffer.size())) > 0)
        raw.append(buffer.data(), static_cast<size_t>(n));
    int err;
    gzerror(file, &err);
    if (n < 0 || (err != Z_OK && err != Z_STREAM_END)) throw runtime_error("read error: " + path);
    string out;
    out.reserve(raw.size());
    bool record = false;
    for (size_t pos = 0; pos < raw.size();) {
        const size_t nl = raw.find('\n', pos);
        size_t end = nl == string::npos ? raw.size() : nl;
        if (end > pos && raw[end - 1] == '\r') --end;
        if (end > pos) {
            if (raw[pos] == '>') {
                if (record) out.push_back('\n');
                out.append(raw, pos, end - pos);
                out.push_back('\n');
                record = true;
            } else {
                if (!record) throw runtime_error("sequence before first FASTA header: " + path);
                const size_t start = out.size();
                out.append(raw, pos, end - pos);
                for (size_t i = start; i < out.size(); ++i)
                    if (out[i] >= 'a' && out[i] <= 'z') out[i] -= 'a' - 'A';
            }
        }
        pos = nl == string::npos ? raw.size() : nl + 1;
    }
    if (record) out.push_back('\n');
    return out;
}

using Header = std::array<char, 512>;
static Header tar_header(const string &name, size_t bytes, char type)
{
    Header h{};
    auto split = name.size() > 100 ? name.find('/', name.size() - 101) : string::npos;
    if (name.size() > 100 && (split == string::npos || split > 155))
        throw runtime_error("path exceeds ustar fields: " + name);
    string leaf = split == string::npos ? name : name.substr(split + 1);
    std::memcpy(h.data(), leaf.data(), leaf.size());
    if (split != string::npos) std::memcpy(h.data() + 345, name.data(), split);
    if (bytes > 077777777777ULL) throw runtime_error("member exceeds ustar size");
    std::snprintf(h.data() + 100, 8, "%07o", 0644);
    std::snprintf(h.data() + 108, 8, "%07o", 0);
    std::snprintf(h.data() + 116, 8, "%07o", 0);
    std::snprintf(h.data() + 124, 12, "%011llo", static_cast<unsigned long long>(bytes));
    std::snprintf(h.data() + 136, 12, "%011o", 0);
    std::memset(h.data() + 148, ' ', 8);
    h[156] = type;
    std::memcpy(h.data() + 257, "ustar\00000", 8);
    unsigned sum = 0;
    for (char ch : h) sum += static_cast<unsigned char>(ch);
    std::snprintf(h.data() + 148, 7, "%06o", sum);
    return h;
}

class Archive {
    lzma_stream stream = LZMA_STREAM_INIT;
    FILE *file = nullptr;
    string dest, temporary;
    std::array<uint8_t, 65536> buffer;
    std::array<char, 1024> zeros{};

    void encode(const void *p, size_t n, lzma_action action = LZMA_RUN) {
        stream.next_in = static_cast<const uint8_t *>(p);
        stream.avail_in = n;
        do {
            stream.next_out = buffer.data();
            stream.avail_out = buffer.size();
            auto result = lzma_code(&stream, action);
            if (result != LZMA_OK && result != LZMA_STREAM_END) throw runtime_error("LZMA2 encoding failed");
            size_t size = buffer.size() - stream.avail_out;
            if (std::fwrite(buffer.data(), 1, size, file) != size) throw runtime_error("archive write failed");
            if (result == LZMA_STREAM_END) break;
        } while (stream.avail_in || action == LZMA_FINISH);
    }
    void member(const string &name, const string &data, char type) {
        auto h = tar_header(name, data.size(), type);
        encode(h.data(), h.size());
        if (!data.empty()) encode(data.data(), data.size());
        size_t pad = (512 - data.size() % 512) % 512;
        if (pad) encode(zeros.data(), pad);
    }
public:
    Archive(const string &path, bool fast) : dest(path) {
        if (path == "-") file = stdout;
        else {
            temporary = path + ".XXXXXX";
            int fd = mkstemp(temporary.data());
            if (fd < 0) throw runtime_error("cannot create output for " + path);
            file = fdopen(fd, "wb");
            if (!file) { close(fd); unlink(temporary.c_str()); throw runtime_error("cannot open archive output"); }
        }
        lzma_options_lzma options{};
        const bool invalid_preset = lzma_lzma_preset(&options, 9);
        options.mf = fast ? LZMA_MF_BXZ : LZMA_MF_BXZ_BT10;
        if (!fast) {
            options.pb = 0;
            options.lc = 4;
            options.nice_len = 192;
        }
        lzma_filter filters[] = {{LZMA_FILTER_LZMA2, &options}, {LZMA_VLI_UNKNOWN, nullptr}};
        if (invalid_preset || lzma_stream_encoder(&stream, filters, LZMA_CHECK_CRC64) != LZMA_OK) {
            if (file != stdout) { std::fclose(file); unlink(temporary.c_str()); }
            throw runtime_error("cannot initialize LZMA2 encoder");
        }
    }
    Archive(const Archive &) = delete;
    ~Archive() {
        lzma_end(&stream);
        if (file && file != stdout) std::fclose(file);
        if (!temporary.empty()) unlink(temporary.c_str());
    }
    uint64_t emitted() const { return stream.total_out; }
    void add(const string &name, const string &data) {
        if (name.size() > 100) {
            auto split = name.find('/', name.size() - 101);
            if (split == string::npos || split > 155) {
                const string value = " path=" + name + "\n";
                size_t size = value.size() + 1;
                while (size != value.size() + std::to_string(size).size())
                    size = value.size() + std::to_string(size).size();
                member("PaxHeader", std::to_string(size) + value, 'x');
                member("PaxMember", data, '0');
                return;
            }
        }
        member(name, data, '0');
    }
    void finish() {
        encode(zeros.data(), zeros.size(), LZMA_FINISH);
        if (file == stdout) {
            if (std::fflush(file)) throw runtime_error("stdout write failed");
        } else {
            auto *closing = file;
            file = nullptr;
            if (std::fclose(closing) || std::rename(temporary.c_str(), dest.c_str()))
                throw runtime_error("cannot finalize " + dest);
            temporary.clear();
        }
    }
};

static void compress(const Options &o)
{
    auto names = basenames(o);
    string prefix = o.output;
    if (o.batch && ends_with(prefix, ".tar.xz")) prefix.resize(prefix.size() - 7);
    unsigned batch = 0;
    string dir;
    std::unique_ptr<Archive> archive;
    std::deque<std::future<string>> queue;
    size_t next = 0;
    auto fill_queue = [&] {
        while (o.threads > 1 && next < names.size() && queue.size() < o.threads - 1)
            queue.push_back(std::async(std::launch::async, normalized, std::cref(o.inputs[next++])));
    };
    if (o.threads > 1) fill_queue();
    for (size_t i = 0; i < names.size(); ++i) {
        string data;
        if (o.threads == 1) data = normalized(o.inputs[i]);
        else {
            data = queue.front().get();
            queue.pop_front();
            fill_queue();
        }
        if (!archive) {
            dir = o.dir;
            string path = o.output;
            if (o.batch) {
                if (++batch > 9999) throw runtime_error("batch number exceeds four digits");
                char suffix[7];
                std::snprintf(suffix, sizeof(suffix), "__%04u", batch);
                path = prefix + suffix + ".tar.xz";
                if (!dir.empty()) dir += suffix;
            }
            archive = std::make_unique<Archive>(path, o.fast);
        }
        archive->add(dir.empty() ? names[i] : dir + "/" + names[i], data);
        if ((o.batch && archive->emitted() >= o.batch) || i + 1 == names.size()) {
            archive->finish();
            archive.reset();
        }
    }
}

int main(int argc, char **argv)
{
    try { compress(options(argc, argv)); }
    catch (const std::exception &e) { std::fprintf(stderr, "bxz: %s\n", e.what()); return 1; }
    return 0;
}
