// E24 extends E16 for intron and unprocessed exon/intron boundary evidence.
// Shared parser, genome-screened canonical 31-mer membership and mate validation.
#define main e16_main
#include "screen.cpp"
#undef main
#include <unordered_set>
struct Evidence {
    int id = -1;
    bool mixed = false;
    int direction = -1;
    int hits[256] = {};
    int intr_mates=0,exon_mates=0;
    // Only used for the single intron of plus-strand Nr0b1.
    int start[2]={0,0}, anchors[2]={0,0};
    bool bad_start=false;
    int in_first=0, in_last=0;
    void scan(const char* seq,int mate){
        Window w;
        for(int i=0;i<100;i++){
            if(!w.step(seq[i]))continue;
            auto s=match(w);
            if(!s||s->bad)continue;
            int ori = ((mate==1?w.r:w.f)==s->forward)?0:1;
            if(id>=0&&(s->id!=id||ori!=direction))mixed=true;
            id=s->id;
            direction=ori;
            char k=s->kind[0];
            ++hits[(int)k];
            if(k=='E')exon_mates|=mate;
            if(genes[id]=="Nr0b1"){
                if(k=='E'){
                    if (s->pos < 86192975) ++in_first; else ++in_last;
                }
                if(k=='I'||k=='E'||k=='L'||k=='R'){
                    // Genomic leftmost base (1-based) implied by this exact word.
                    int m=mate-1;
                    int pos=s->pos-((w.f==s->forward)?(i-30):(99-i));
                    if(start[m]&&pos!=start[m])bad_start=true;
                    start[m]=pos;
                    ++anchors[m];
                }
            }
            if(k=='I')intr_mates|=mate;
        }
    }
};
struct Counts {
    U any=0, E=0, J=0, I=0, L=0, R=0, A=0, B=0, F=0, EI=0, Q=0, P=0, M=0, mixed=0;
    unordered_set<string> distinct_pre,distinct_boundary,distinct_splice,positions;
    U positioned=0, start_bin[4]={0,0,0,0}, first=0,last=0;
    void add(const Evidence &h,const char* a,const char* b){
        const auto& x=h.hits;
        bool e=x['E']>0,j=x['J']>0,i=x['I']>=5,l=x['L']>=2,r=x['R']>=2;
        bool link=i && ((h.exon_mates&1&&h.intr_mates&2)||(h.exon_mates&2&&h.intr_mates&1));
        // Only unambiguous pre-mRNA calls count toward P and Q. Confirmatory Q needs
        // a boundary or an exonic mate. Intronic signal alone can be noncoding RNA.
        bool pre=(l||r||i)&&!j,confirm=(l||r||link)&&!j;
        any+=(e||j||pre);
        E+=e; J+=j; I+=i; L+=l; R+=r; A+=x['A']>=5; B+=x['B']>=5; F+=x['F']>=5;
        EI+=link; Q+=confirm; P+=pre; M+=(e||j)&&!pre; mixed+=(i||l||r)&&j;
        if(genes[h.id]=="Nr0b1"){
            if(!pre){ first+=h.in_first>=5; last+=h.in_last>=5; }
            int left=h.start[h.direction?0:1],right=h.start[h.direction?1:0];
            // Proper inward pairs with a short genomic insert and at least
            // five exact words per mate, all implying the same start per mate.
            if(pre && !h.bad_start && h.anchors[0]>=5 && h.anchors[1]>=5 &&
               left<=right && right-left<=900){
                ++positioned;
                positions.insert(to_string(left)+":"+to_string(right));
                int midpoint=(left+right+99)/2;
                int bin=min(3,max(0,(midpoint-86192975)*4/2376));
                ++start_bin[bin];
            }
        }
        if(pre||j){
            string key=string(a,100)+string(b,100);
            if(pre)distinct_pre.insert(key);
            if(l||r)distinct_boundary.insert(key);
            if(j)distinct_splice.insert(key);
        }
    }
};
int main(int argc,char** argv){
    if(argc!=5)return 2;
    base.fill(-1);for(int i=0;i<4;i++)base["acgt"[i]]=base["ACGT"[i]]=i;
    load(argv[1]);
    Reader a(argv[2]),b(argv[3]);
    U lim=stoull(argv[4]),depth=0,conflicts=0;
    vector<array<Counts,2>> result(genes.size());
    while(!lim||depth<lim){
        bool x=a.next(1),y=b.next(2);
        if(x!=y)throw runtime_error("incomplete mate pair");
        if(!x){
            if(!gzeof(a.file)||!gzeof(b.file)||lim)throw runtime_error("truncated input");
            break;
        }
        if(strcmp(a.header,b.header))throw runtime_error("unmatched name");
        ++depth;
        Evidence h;
        h.scan(a.seq,1);h.scan(b.seq,2);
        if(h.mixed){++conflicts;continue;}
        if(h.id<0)continue;
        result[h.id][h.direction].add(h,a.seq,b.seq);
    }
    cout<<"gene\tstrand\tpairs\tconflicts\tany\tE\tJ\tI\tL\tR\tA\tB\tF\tEI\tQ\tP\tM\tmixed\tuniq_pre\tuniq_boundary\tuniq_splice\tpositioned\tpositions\tquart1\tquart2\tquart3\tquart4\tfirst\tlast\n";
    for(size_t i=0;i<genes.size();i++)for(int j=0;j<2;j++){
        auto &c=result[i][j];
        cout<<genes[i]<<'\t'<<(j?"antisense":"sense")<<'\t'<<depth<<'\t'<<conflicts;
        for(auto v:{c.any,c.E,c.J,c.I,c.L,c.R,c.A,c.B,c.F,c.EI,c.Q,c.P,c.M,c.mixed})cout<<'\t'<<v;
        cout<<'\t'<<c.distinct_pre.size()<<'\t'<<c.distinct_boundary.size()<<'\t'<<c.distinct_splice.size();
        cout<<'\t'<<c.positioned<<'\t'<<c.positions.size();
        for(auto n:c.start_bin)cout<<'\t'<<n;
        cout<<'\t'<<c.first<<'\t'<<c.last<<'\n';
    }
    return 0;
}
