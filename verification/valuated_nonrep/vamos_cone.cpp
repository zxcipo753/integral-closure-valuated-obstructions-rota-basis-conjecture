// Simultaneous domination of each of five exceptional basis costs on U(4,8).
// The optional argument "witnesses" writes one representative and four
// column indices (base 4, one digit per row) per orbit to standard output.
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <vector>

using Quad=std::array<int,4>;
int binom[75][5]{};
int index_of(const Quad& x) {
    return binom[x[0]][1]+binom[x[1]+1][2]+binom[x[2]+2][3]+binom[x[3]+3][4];
}
int pop(int x) { return __builtin_popcount(static_cast<unsigned>(x)); }

class Search {
    const std::array<int,256>& exceptional;
    std::array<Quad,4> row{};
    std::array<int,5> remaining{};
public:
    Quad witness{};
    Search(const Quad& masks, const std::array<int,256>& heights): exceptional(heights) {
        for (int i=0;i<4;++i) {
            int k=0;
            for (int a=0;a<8;++a) if (masks[i]&(1<<a)) row[i][k++]=1<<a;
            if (exceptional[masks[i]]>=0) ++remaining[exceptional[masks[i]]];
        }
    }
    bool fill(int j,int used1,int used2,int used3) {
        if (j==4) return true;
        int head=row[0][j];
        for (int a=0;a<4;++a) {
            if ((used1&(1<<a)) || (head&row[1][a])) continue;
            int ab=head|row[1][a];
            for (int b=0;b<4;++b) {
                if ((used2&(1<<b)) || (ab&row[2][b])) continue;
                int abc=ab|row[2][b];
                for (int c=0;c<4;++c) {
                    if ((used3&(1<<c)) || (abc&row[3][c])) continue;
                    int h=exceptional[abc|row[3][c]];
                    if (h>=0 && !remaining[h]) continue;
                    if (h>=0) --remaining[h];
                    witness[j]=((j*4+a)*4+b)*4+c;
                    if (fill(j+1,used1|(1<<a),used2|(1<<b),used3|(1<<c))) return true;
                    if (h>=0) ++remaining[h];
                }
            }
        }
        return false;
    }
};

int main(int argc,char** argv) {
    bool output_witnesses=argc==2 && std::string(argv[1])=="witnesses";
    for (int i=0;i<75;++i) {
        binom[i][0]=1;
        for (int k=1;k<=4 && k<=i;++k)
            binom[i][k]=binom[i-1][k]+binom[i-1][k-1];
    }
    std::array<int,256> heights,ids{};
    heights.fill(-1);
    int h=0;
    for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
        if (i==2 && j==3) continue;
        heights[(3<<(2*i))|(3<<(2*j))]=h++;
    }
    std::vector<int> masks;
    for (int s=0;s<256;++s) if (pop(s)==4) {
        ids[s]=static_cast<int>(masks.size());
        masks.push_back(s);
    }
    std::vector<std::array<int,70>> maps;
    for (int leg_swap=0;leg_swap<4;++leg_swap) for (int flips=0;flips<16;++flips) {
        std::array<int,70> perm{};
        for (int i=0;i<70;++i) {
            int t=0;
            for (int e=0;e<8;++e) if (masks[i]&(1<<e)) {
                int leg=e/2;
                int dest=leg^((leg_swap>>(leg/2))&1);
                t|=1<<(2*dest+((e%2)^((flips>>leg)&1)));
            }
            if ((heights[masks[i]]>=0)!=(heights[t]>=0)) return 2;
            perm[i]=ids[t];
        }
        maps.push_back(perm);
    }
    std::vector<unsigned char> seen(binom[73][4],0);
    int representatives=0, failures=0, total=0;
    for (int a=0;a<70;++a) for (int b=a;b<70;++b)
    for (int c=b;c<70;++c) for (int d=c;d<70;++d) {
        ++total;
        Quad x{a,b,c,d};
        if (seen[index_of(x)]) continue;
        for (const auto &g:maps) {
            Quad y{g[a],g[b],g[c],g[d]};
            std::sort(y.begin(),y.end());
            seen[index_of(y)]=1;
        }
        ++representatives;
        Quad rows{masks[a],masks[b],masks[c],masks[d]};
        Search search(rows,heights);
        if (!search.fill(0,0,0,0)) {
            ++failures;
            std::cerr<<"uncovered";
            for (int s:rows) std::cerr<<' '<<s;
            std::cerr<<'\n';
        } else if (output_witnesses) {
            for (int s:rows) std::cout<<s<<' ';
            for (int col:search.witness) std::cout<<col<<' ';
            std::cout<<'\n';
        }
    }
    if (std::count(seen.begin(),seen.end(),1)!=total) return 3;
    std::cerr<<total<<" multisets, "<<representatives<<" representatives, "
             <<failures<<" failures\n";
    return failures!=0;
}
