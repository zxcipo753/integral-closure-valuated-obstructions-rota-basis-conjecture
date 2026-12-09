// Ordinary mode accepts counts for 1,2,3 occurrences from the distinguished
// triple. In "weighted" mode pass four counts for 0,1,2,3 instead.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using Five=std::array<int,5>;
int choose[132][6]{};
int pop(int x) {return __builtin_popcount(static_cast<unsigned>(x));}
int low(int x) {return x&-x;}
int combinadic(const Five& a) {
    int value=0;
    for (int i=0;i<5;++i) value+=choose[a[i]+i][i+1];
    return value;
}

struct Core {
    std::array<bool,512> basis{};
    std::array<int,512> category{};
    std::vector<int> masks;
    std::array<std::vector<int>,4> classes;
    std::vector<std::array<int,126>> group;
    explicit Core(bool weighted,bool grouped,bool mixed) {
        // Start with V8. Extend its dual by a point on the line {4,5},
        // then dualize. The independence computations below are literal ranks.
        std::set<int> bad;
        for(int a=0;a<4;++a) for(int b=a+1;b<4;++b)
            if(a!=2 || b!=3) bad.insert((3<<(2*a))|(3<<(2*b)));
        std::vector<int> dbases;
        for(int s=0;s<256;++s)
            if(pop(s)==4 && !bad.count(s)) dbases.push_back(255^s);
        std::array<int,256> dr{};
        for(int s=0;s<256;++s) for(int b:dbases) dr[s]=std::max(dr[s],pop(s&b));
        std::array<int,512> id{};
        id.fill(-1);
        const std::set<int> mixed_bad{31,47,79,143,271,307,451,229,234,316,460};
        for(int s=0;s<512;++s) if(pop(s)==5) {
            int t=511^s, a=t&255;
            int r=t&256 ? std::min(dr[a]+1,dr[a|48]) : dr[a];
            basis[s]=mixed ? !mixed_bad.count(s) : (r==4);
            category[s]=s;
            if(grouped && !basis[s]) {
                for(int circuit:{15,195,204}) {
                    if(mixed && circuit!=15) continue;
                    if((s&circuit)==circuit) category[s]=circuit;
                }
            }
            if(!basis[s] && !weighted) continue;
            id[s]=static_cast<int>(masks.size());
            masks.push_back(s);
            classes[pop(s&(48|256))].push_back(id[s]);
        }
        if(static_cast<int>(masks.size())!=(weighted ? 126 : mixed ? 115 : 109)) throw 1;
        auto add_map=[&](const std::array<int,9>& g) {
            std::array<int,126> p{};
            std::array<int,512> image{};
            image.fill(-1);
            for(int i=0;i<static_cast<int>(masks.size());++i) {
                int t=0;
                for(int e=0;e<9;++e) if(masks[i]&(1<<e)) t|=1<<g[e];
                if(id[t]<0 || basis[t]!=basis[masks[i]] || pop(t&304)!=pop(masks[i]&304)) throw 2;
                if(!basis[t]) {
                    int& target=image[category[masks[i]]];
                    if(target>=0 && target!=category[t]) throw 2;
                    target=category[t];
                }
                p[i]=id[t];
            }
            group.push_back(p);
        };
        if(mixed) {
            for(int v=0;v<4;++v) for(int flip=0;flip<2;++flip) {
                std::array<int,9> g{0,1,2,3,4,5,6,7,8};
                for(int i=0;i<4;++i) g[i]=i^v;
                if(flip) std::swap(g[6],g[7]);
                add_map(g);
            }
            return;
        }
        // All permutations of {4,5,8}, flips of the three other legs,
        // and the exchange of legs {0,1},{2,3}.
        std::array<int,3> triple{4,5,8};
        do {
            for(int flags=0;flags<16;++flags) {
                std::array<int,9> g{};
                for(int e: {0,1,2,3,6,7}) {
                    int leg=e/2, bit=leg==3 ? 2 : leg;
                    int dest=leg==3 ? 3 : leg^((flags>>3)&1);
                    g[e]=2*dest+((e%2)^((flags>>bit)&1));
                }
                g[4]=triple[0]; g[5]=triple[1]; g[8]=triple[2];
                add_map(g);
            }
        } while(std::next_permutation(triple.begin(),triple.end()));
    }
};

class Placement {
    const Core& core;
    Five initial;
    int high;
    std::array<unsigned char,512> allowance{};
    std::array<Five,5> picks{};
    int price(int s) const {
        int c=core.category[s];
        return high>0 && (c==15 || c==195 || c==204) ? 511 : c;
    }
    int extra(int s) const {
        if(high<0) return s==-high ? 510 : 0;
        return high>0 && core.category[s]==high ? 510 : 0;
    }
    bool column(int left,Five rows) {
        if(left==1) {
            int last=0;
            for(int r=0;r<5;++r) {last|=rows[r];picks[4][r]=rows[r];}
            return pop(last)==5 && (core.basis[last] || (allowance[price(last)] && allowance[extra(last)]));
        }
        int must=0;
        for(int bit=1;bit<512;bit<<=1) {
            int count=0;
            for(int r:rows) if(r&bit) ++count;
            if(count>left) return false;
            if(count==left) must|=bit;
        }
        auto assign=[&](auto&& self,int r,int set)->bool {
            if(pop(must&~set)>5-r) return false;
            if(r==5) {
                if(core.basis[set]) return column(left-1,rows);
                int index=price(set), second=extra(set);
                if(!allowance[index] || !allowance[second]) return false;
                --allowance[index];
                --allowance[second];
                bool ok=column(left-1,rows);
                ++allowance[index];
                ++allowance[second];
                return ok;
            }
            int options=r==0 ? low(rows[0]) : rows[r]&~set;
            for(;options;options^=low(options)) {
                int bit=low(options);
                rows[r]^=bit;
                picks[5-left][r]=bit;
                if(self(self,r+1,set|bit)) return true;
                rows[r]^=bit;
            }
            return false;
        };
        return assign(assign,0,0);
    }
public:
    Placement(const Core& c,Five rows,int distinguished=0) : core(c),initial(rows),high(distinguished) {
        allowance[0]=128; // inactive second bound
        for(int s:rows) if(!c.basis[s]) {
            ++allowance[price(s)];
            if(extra(s)) ++allowance[extra(s)];
        }
    }
    bool certified() {
        if(!column(5,initial)) return false;
        Five observed{};
        auto budget=allowance;
        for(auto &col:picks) {
            int support=0;
            for(int r=0;r<5;++r) {
                int x=col[r];
                if(pop(x)!=1 || (observed[r]&x)) throw 3;
                observed[r]|=x;
                support|=x;
            }
            if(pop(support)!=5) throw 4;
            if(!core.basis[support]) {
                int index=price(support), second=extra(support);
                if(!budget[index] || !budget[second]) throw 4;
                --budget[index];
                --budget[second];
            }
        }
        if(initial!=observed) throw 5;
        return true;
    }
    std::vector<int> overused_refinements() const {
        std::vector<int> excess;
        std::array<int,5> output{};
        for(int j=0;j<5;++j) for(int x:picks[j]) output[j]|=x;
        for(int s:{31,47,79,143,271}) {
            if(std::count(output.begin(),output.end(),s)>std::count(initial.begin(),initial.end(),s))
                excess.push_back(s);
        }
        return excess;
    }
};

int main(int argc,char** argv) {
    std::string mode=argc==6 ? argv[1] : "ordinary";
    bool cones=mode=="cones";
    bool full=mode=="mixedfull";
    bool mixed=mode=="mixed" || mode=="mixedweights" || full;
    bool grouped=cones || mode=="grouped" || mode=="mixedweights" || full;
    bool weighted=grouped || mode=="weighted";
    bool four_counts=weighted || mixed;
    if (argc!=4 && !four_counts) return 1;
    int counts[4]{};
    for(int h=four_counts ? 0 : 1;h<4;++h) counts[h]=std::stoi(argv[four_counts ? h+2 : h]);
    if(*std::min_element(counts,counts+4)<0 || counts[0]+counts[1]+counts[2]+counts[3]!=5) return 1;
    for(int i=0;i<132;++i) {
        choose[i][0]=1;
        for(int j=1;j<=5 && j<=i;++j)
            choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
    }
    Core core(weighted,grouped,mixed);
    Five pattern{},ids{};
    int j=0;
    for(int h=0;h<=3;++h) for(int a=0;a<counts[h];++a) pattern[j++]=h;
    std::vector<std::uint64_t> seen((choose[static_cast<int>(core.masks.size())+4][5]+63)/64);
    int total=0,reps=0,extra_witnesses=0;
    auto enumerate=[&](auto&& self,int row,int start)->void {
        if(row!=5) {
            const auto& items=core.classes[pattern[row]];
            for(int i=start;i<static_cast<int>(items.size());++i) {
                ids[row]=items[i];
                self(self,row+1,(row+1<5 && pattern[row+1]==pattern[row]) ? i : 0);
            }
            return;
        }
        ++total;
        Five sorted=ids;
        std::sort(sorted.begin(),sorted.end());
        int idx=combinadic(sorted);
        if((seen[idx/64]>>(idx%64))&1) return;
        ++reps;
        for(const auto& g:core.group) {
            Five y{};
            for(int i=0;i<5;++i) y[i]=g[ids[i]];
            std::sort(y.begin(),y.end());
            int t=combinadic(y);
            seen[t/64] |= std::uint64_t{1}<<(t%64);
        }
        Five rows{};
        for(int i=0;i<5;++i) rows[i]=core.masks[ids[i]];
        for(int high:{0,15,195,204}) {
            if(cones!=(high!=0)) continue;
            Placement witness(core,rows,high);
            if(!witness.certified()) {
                std::cerr<<"failed";
                for(int s:rows) std::cerr<<' '<<s;
                std::cerr<<" high "<<high<<'\n';
                std::exit(6);
            }
            if(full) for(int s:witness.overused_refinements()) {
                if(!Placement(core,rows,-s).certified()) {
                    std::cerr<<"failed refinement "<<s;
                    for(int row:rows) std::cerr<<' '<<row;
                    std::cerr<<'\n';
                    std::exit(8);
                }
                ++extra_witnesses;
            }
        }
    };
    enumerate(enumerate,0,0);
    long long orbit_members=0, expected=1;
    for(auto word:seen) orbit_members+=__builtin_popcountll(word);
    for(int h=0;h<=3;++h)
        if(counts[h]) expected*=choose[static_cast<int>(core.classes[h].size())+counts[h]-1][counts[h]];
    if(orbit_members!=total || total!=expected) return 7;
    if(four_counts) std::cout<<counts[0]<<' ';
    std::cout<<counts[1]<<' '<<counts[2]<<' '<<counts[3]<<' '<<total<<' '<<reps;
    if(full) std::cout<<' '<<extra_witnesses;
    std::cout<<'\n';
}
