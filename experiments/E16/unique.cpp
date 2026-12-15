// Exact gene-specific 31-mers. The filter is an accelerator. Every candidate is checked in full.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <zlib.h>
using namespace std;
using U = uint64_t;
constexpr int K=31;
constexpr U MASK=(U(1)<<(K*2))-1;
array<int,256> base;

struct Window {
    U f=0, r=0;
    int n=0;
    bool step(unsigned char c) {
        const int b=base[c];
        if (b<0){ f=r=0; n=0; return false; }
        f=((f<<2)|U(b))&MASK;
        r=(r>>2)|(U(3-b)<<60);
        return ++n>=K;
    }
};
struct Seed {
    string seq, gene, kind, chr;
    int pos=0, hits=0, id=-1;
    U forward=0;
    bool bad=false;
};
unordered_map<U,Seed> seeds;
vector<string> genes;
array<unsigned char,1<<20> mask;
U hash1(U w) {return (w*11400714819323198485ull)>>44;}
inline Seed *match(Window &w) {
    U key=min(w.f,w.r);
    if (!mask[hash1(key)]) return nullptr;
    auto it=seeds.find(key);
    return it==seeds.end()?nullptr:&it->second;
}

void load(const string& path) {
    ifstream in(path);
    Seed s;
    map<string,int> ids;
    while (in>>s.seq>>s.gene>>s.kind>>s.chr>>s.pos) {
        Window w;
        for (char c:s.seq) w.step(c);
        if (w.n!=K) throw runtime_error("bad seed length");
        if (!ids.count(s.gene)) {ids[s.gene]=genes.size(); genes.push_back(s.gene);}
        s.id=ids.at(s.gene);
        U key=min(w.f,w.r);
        s.forward=w.f;
        auto result=seeds.emplace(key,s);
        if (!result.second) result.first->second.bad=true;
        mask[hash1(key)]=1;
    }
    if (!in.eof() || seeds.empty()) throw runtime_error("invalid seed file");
}

void screen(const char *path, const unordered_map<string,string>* symbols=nullptr) {
    gzFile input=gzopen(path,"rb");
    if (!input) throw runtime_error("missing FASTA");
    gzbuffer(input,1<<20);
    char buf[65536];
    string id,gene;
    int p=0;
    Window w;
    while (gzgets(input,buf,sizeof(buf))) {
        if (*buf=='>') {
            id=string(buf+1,strcspn(buf+1,"| \t\r\n"));
            if (symbols) gene=symbols->at(id);
            p=0; w=Window{};
            continue;
        }
        for (char *c=buf;*c && *c!='\r' && *c!='\n';++c){
            ++p;
            if (!w.step(*c)) continue;
            Seed *s=match(w);
            if (!s) continue;
            if (symbols) {
                if (gene!=s->gene || w.f!=s->forward) s->bad=true;
            } else {
                ++s->hits;
                if (id!=s->chr || p-K+1!=s->pos) s->bad=true;
            }
        }
    }
    if (!gzeof(input) || gzclose(input)!=Z_OK) throw runtime_error("incomplete FASTA");
}

void build(const char* features, const char* tx, const char* genome) {
    ifstream f(features);
    unordered_map<string,string> symbols;
    string a,b,c,d;
    while (f>>a>>b>>c>>d) symbols[a]=c;
    if (!f.eof() || symbols.empty()) throw runtime_error("invalid transcript annotations");
    screen(tx,&symbols);
    screen(genome);
    map<string,int> stats;
    for (const auto& el:seeds){
        const Seed& s=el.second;
        if (s.bad || s.hits!=(s.kind=="E"?1:0)) continue;
        cout<<s.seq<<'\t'<<s.gene<<'\t'<<s.kind<<'\t'<<s.chr<<'\t'<<s.pos<<'\n';
        stats[s.gene+" "+s.kind]++;
    }
    for (const auto& x:stats) cerr<<x.first<<' '<<x.second<<'\n';
}

struct Reader {
    gzFile file;
    char header[512],seq[512],misc[512];
    Reader(const char *path) {
        file=gzopen(path,"rb");
        if (!file) throw runtime_error("missing mate");
        gzbuffer(file,1<<20);
    }
    bool next(int mate) {
        if (!gzgets(file,header,sizeof(header))) return false;
        size_t len=strlen(header);
        if (len<5 || header[0]!='@' || header[len-3]!='/' || header[len-2]!='0'+mate)
            throw runtime_error("invalid FASTQ name");
        header[len-3]=0;
        if (!gzgets(file,seq,sizeof(seq)) || strlen(seq)!=101 ||
            !gzgets(file,misc,sizeof(misc)) || misc[0]!='+' ||
            !gzgets(file,misc,sizeof(misc)) || strlen(misc)!=101)
            throw runtime_error("invalid FASTQ record");
        return true;
    }
    ~Reader(){gzclose(file);}
};

struct Hits {
    int id=-1;
    unsigned mates=0;
    bool junction=false,exon=false,conflict=false;
    void scan(const char *seq,int mate) {
        Window w;
        for (int j=0;j<100;++j) {
            if (!w.step(seq[j])) continue;
            const auto s=match(w);
            if (!s || s->bad || (mate==1?w.r:w.f)!=s->forward) continue;
            if (id!=-1 && id!=s->id) conflict=true;
            id=s->id;
            mates|=mate;
            if (s->kind=="J") junction=true;
            else exon=true;
        }
    }
};

struct Count { U any=0,both=0,junction=0,exon=0; };

void count_pairs(const char *r1, const char *r2, U limit) {
    Reader a(r1),b(r2);
    vector<array<Count,3>> counts(genes.size());
    array<U,3> depth{},conflicts{};
    U i=0;
    while (!limit || i<limit) {
        bool x=a.next(1), y=b.next(2);
        if (x!=y) throw runtime_error("unequal mates");
        if (!x) {
            if (!gzeof(a.file) || !gzeof(b.file) || (limit && i!=limit)) throw runtime_error("truncated mates");
            break;
        }
        if (strcmp(a.header,b.header)) throw runtime_error("unmatched names");
        int k=i<500000 ? 0 : (i<2000000 ? 1 : 2);
        ++depth[k]; ++i;
        Hits h;
        h.scan(a.seq,1); h.scan(b.seq,2);
        if (h.conflict) {++conflicts[k];continue;}
        if (h.id<0) continue;
        auto& row=counts[h.id][k];
        ++row.any;
        row.exon+=h.exon;
        row.both+=h.mates==3;
        row.junction+=h.junction;
    }
    cout<<"slice\tpairs\tconflicts\tgene\tany\texon\tboth\tjunction\n";
    for (int k=0;k<3;++k) if (depth[k]) {
        for (size_t j=0;j<genes.size();++j){
            auto& c=counts[j][k];
            cout<<k<<'\t'<<depth[k]<<'\t'<<conflicts[k]<<'\t'<<genes[j]<<'\t'
                <<c.any<<'\t'<<c.exon<<'\t'<<c.both<<'\t'<<c.junction<<'\n';
        }
    }
}
int main(int argc,char** argv) {
    if (argc!=6) {
        cerr<<"unique build candidates.tsv features.tsv M25.fa genome.fa.gz\n"
              "unique count unique.tsv R1.fq.gz R2.fq.gz max_pairs_or_0\n";
        return 2;
    }
    base.fill(-1);
    for (int j=0;j<4;j++) base["acgt"[j]]=base["ACGT"[j]]=j;
    try {
        load(argv[2]);
        if (string(argv[1])=="build") build(argv[3],argv[4],argv[5]);
        else if (string(argv[1])=="count") count_pairs(argv[3],argv[4],stoull(argv[5]));
        else throw runtime_error("unknown command");
    } catch(const exception& e) {cerr<<e.what()<<'\n';return 1;}
}
