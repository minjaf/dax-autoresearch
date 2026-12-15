#include <zlib.h>
#include <cctype>

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

static void die(const std::string& s) {
    std::fprintf(stderr, "error: %s\n", s.c_str());
    std::exit(1);
}

struct GzLine {
    gzFile f;
    char buf[1 << 16];

    explicit GzLine(const std::string& path) : f(gzopen(path.c_str(), "rb")) {
        if (!f) die("cannot open " + path);
    }
    ~GzLine() { if (f) gzclose(f); }

    bool next(std::string& out) {
        out.clear();
        for (;;) {
            char* p = gzgets(f, buf, sizeof(buf));
            if (!p) {
                int err = Z_OK;
                const char* msg = gzerror(f, &err);
                if (err != Z_OK && err != Z_STREAM_END) die(std::string("gzip read error: ") + (msg ? msg : ""));
                return !out.empty();
            }
            out.append(p);
            if (!out.empty() && out.back() == '\n') {
                out.pop_back();
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            }
            if (gzeof(f)) return true;
            if (out.size() > (1u << 24)) die("line too long");
        }
    }
    void finish() {
        std::string extra;
        if (next(extra)) die("unexpected trailing data");
        int err = Z_OK;
        const char* msg = gzerror(f, &err);
        if (err != Z_OK && err != Z_STREAM_END) die(std::string("gzip read error: ") + (msg ? msg : ""));
    }
};

static std::vector<std::string> split_tabs(const std::string& s) {
    std::vector<std::string> v;
    size_t a = 0;
    for (;;) {
        size_t b = s.find('\t', a);
        v.emplace_back(s.substr(a, b == std::string::npos ? b : b - a));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    return v;
}

static long long parse_int(const char*& p, const char* end) {
    while (p < end && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
    if (p == end) die("malformed integer");
    errno = 0;
    char* q = nullptr;
    long long x = std::strtoll(p, &q, 10);
    if (errno || q == p || q > end) die("malformed integer");
    p = q;
    return x;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::fprintf(stderr, "usage: %s STEM genes.txt\n", argv[0]);
        return 2;
    }
    const std::string stem = argv[1];
    const std::string gene_path = argv[2];

    std::vector<std::string> requested;
    {
        FILE* f = std::fopen(gene_path.c_str(), "rb");
        if (!f) die("cannot open " + gene_path);
        char* line = nullptr;
        size_t cap = 0;
        ssize_t n;
        while ((n = getline(&line, &cap, f)) != -1) {
            std::string s(line, (size_t)n);
            while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
            if (!s.empty()) requested.push_back(s);
        }
        std::free(line);
        std::fclose(f);
        if (requested.empty()) die("gene list is empty");
    }

    GzLine bars(stem + ".barcodes.tsv.gz");
    std::vector<std::string> barcodes;
    std::unordered_set<std::string> seen_barcodes;
    std::string line;
    while (bars.next(line)) {
        if (line.empty()) die("empty barcode");
        if (!seen_barcodes.insert(line).second) die("duplicate barcode: " + line);
        barcodes.push_back(line);
    }
    bars.finish();
    if (barcodes.empty()) die("no barcodes");

    GzLine feats(stem + ".features.tsv.gz");
    std::vector<std::string> symbols;
    std::vector<unsigned char> is_rna;
    while (feats.next(line)) {
        auto col = split_tabs(line);
        if (col.size() != 6) die("feature row must have six columns");
        symbols.push_back(col[1]);
        is_rna.push_back(col[2] == "Gene Expression");
    }
    feats.finish();
    if (symbols.empty()) die("no features");

    std::unordered_map<std::string, std::vector<size_t>> rows_by_symbol;
    for (size_t i = 0; i < symbols.size(); ++i)
        if (is_rna[i]) rows_by_symbol[symbols[i]].push_back(i);

    for (const auto& g : requested)
        if (!rows_by_symbol.count(g))
            std::fprintf(stderr, "warning: requested gene not found: %s\n", g.c_str());

    GzLine mm(stem + ".matrix.mtx.gz");
    if (!mm.next(line) || line.rfind("%%MatrixMarket matrix coordinate integer", 0) != 0)
        die("expected MatrixMarket integer coordinate header");
    do {
        if (!mm.next(line)) die("missing MatrixMarket dimensions");
    } while (line.empty() || line[0] == '%');

    const char* p = line.data();
    const char* end = p + line.size();
    long long nr = parse_int(p, end), nc = parse_int(p, end), nnz = parse_int(p, end);
    while (p < end && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
    if (p != end || nr < 0 || nc < 0 || nnz < 0 ||
        (size_t)nr != symbols.size() || (size_t)nc != barcodes.size())
        die("MatrixMarket dimensions do not match features/barcodes");

    std::vector<long long> umi(barcodes.size(), 0), n_gene(barcodes.size(), 0),
                           mito(barcodes.size(), 0), atac(barcodes.size(), 0);
    std::vector<long long> selected(requested.size() * barcodes.size(), 0);
    std::unordered_map<std::string, size_t> symbol_to_req;
    for (size_t i = 0; i < requested.size(); ++i) symbol_to_req.emplace(requested[i], i);

    for (long long k = 0; k < nnz; ++k) {
        if (!mm.next(line)) die("truncated MatrixMarket entries");
        p = line.data();
        end = p + line.size();
        long long r = parse_int(p, end), c = parse_int(p, end), v = parse_int(p, end);
        while (p < end && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        if (p != end || r < 1 || r > nr || c < 1 || c > nc || v < 0)
            die("malformed or out-of-bounds MatrixMarket entry");

        size_t ri = (size_t)(r - 1), ci = (size_t)(c - 1);
        if (is_rna[ri]) {
            umi[ci] += v;
            if (v > 0) ++n_gene[ci];
            if (symbols[ri].size() >= 3 &&
                std::tolower((unsigned char)symbols[ri][0]) == 'm' &&
                std::tolower((unsigned char)symbols[ri][1]) == 't' &&
                symbols[ri][2] == '-') mito[ci] += v;
            auto it = symbol_to_req.find(symbols[ri]);
            if (it != symbol_to_req.end())
                selected[it->second * barcodes.size() + ci] += v;
        } else {
            atac[ci] += v;
        }
    }
    mm.finish();

    std::printf("barcode\tumi\tgenes\tmito\tatac");
    for (const auto& g : requested) std::printf("\t%s", g.c_str());
    std::putchar('\n');
    for (size_t c = 0; c < barcodes.size(); ++c) {
        std::printf("%s\t%lld\t%lld\t%lld\t%lld", barcodes[c].c_str(),
                    umi[c], n_gene[c], mito[c], atac[c]);
        for (size_t g = 0; g < requested.size(); ++g)
            std::printf("\t%lld", selected[g * barcodes.size() + c]);
        std::putchar('\n');
    }
}
