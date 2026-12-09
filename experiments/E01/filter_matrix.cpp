// Filter a column-ordered Matrix Market count matrix to selected cells. Output
// gene index, selected cell index and count as three little-endian uint32 values.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <string>
#include <sstream>
#include <vector>
#include <iostream>
int main(int argc,char** argv) {
    if(argc!=2)return 2;
    std::ifstream selected(argv[1]);
    std::string line; std::getline(selected,line);
    std::vector<int> mapping(1,-1);
    int rank=0;
    while(std::getline(selected,line)) {
        int col=std::stoi(line);
        if(col<1 || col<=static_cast<int>(mapping.size()-1)) return 3;
        mapping.resize(col+1,-1); mapping[col]=rank++;
    }
    if(!rank)return 3;
    char buf[1024];
    bool dimensions=false; long long rows_seen=0,expected=0;
    int rows=0,cols=0;
    while(std::fgets(buf,sizeof(buf),stdin)) {
        if(buf[0]=='%')continue;
        if(!dimensions) {
            if(std::sscanf(buf,"%d %d %lld",&rows,&cols,&expected)!=3||
                    cols<static_cast<int>(mapping.size()-1))return 4;
            dimensions=true; continue;
        }
        char *p=buf; const int gene=std::strtol(p,&p,10),cell=std::strtol(p,&p,10);
        ++rows_seen;
        if(cell<1 || cell>cols || gene<1 || gene>rows)return 5;
        if(cell>=static_cast<int>(mapping.size())||mapping[cell]<0)continue;
        uint32_t triplet[3]={static_cast<uint32_t>(gene-1),static_cast<uint32_t>(mapping[cell]),
                            static_cast<uint32_t>(std::strtol(p,&p,10))};
        if(!triplet[2] || std::fwrite(triplet,sizeof(triplet),1,stdout)!=1)return 6;
    }
    std::cerr<<"parsed "<<rows_seen<<" / "<<expected<<" expression triplets\n";
    return dimensions && rows_seen==expected ? 0 : 7;
}
