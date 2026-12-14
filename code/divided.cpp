// Count distinct 3-divided binary words without enumerating words.
// A node represents a residual Boolean function of the unassigned bits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <charconv>
#include <string_view>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <vector>

using U = std::uint64_t;
using Id = std::uint32_t;
using Wide = __uint128_t;
struct Node { Id bit, low, high, next; };
struct Cache { Id a,b,out; };

static U hash_pair(Id a, Id b) {
    U h = (U(a)<<32) | b;
    h ^= h>>30; h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h>>27; h *= 0x94d049bb133111ebULL;
    return h ^ (h>>31);
}
struct BDD {
    Id n;
    bool repeat=false;
    std::vector<Node> nodes;
    std::vector<Id> table;
    std::vector<Cache> cache;
    explicit BDD(Id length) : n(length), nodes{{n,0,0,0},{n,1,1,0}},
        table(1024),cache(1u<<std::min(21u, n/2+4)) {}
    size_t slot(Id i, Id l, Id h) const {
        return (hash_pair(l,h) + i*0x9e3779b9u) & (table.size()-1);
    }
    void reindex() {
        std::fill(table.begin(),table.end(),0);
        for (Id x=2;x<nodes.size();x++) {
            auto &a = nodes[x];
            auto p = slot(a.bit,a.low,a.high);
            a.next=table[p]; table[p]=x;
        }
    }
    Id make(Id i,Id l,Id h) {
        if(l==h) return l;
        if(nodes.size()>2*table.size()) { table.resize(2*table.size()); reindex(); }
        auto p=slot(i,l,h);
        for(Id x=table[p]; x; x=nodes[x].next) {
            auto a=nodes[x];
            if(a.bit==i && a.low==l && a.high==h) return x;
        }
        if(nodes.size()>=UINT32_MAX) throw std::overflow_error("too many nodes");
        Id x=Id(nodes.size());
        nodes.push_back({i,l,h,table[p]}); table[p]=x;
        return x;
    }
    // For one fixed X, all valid Y form an upper interval [bound, 2^b).
    Id tail(Id off,Id b,U bound) {
        if(!bound) return 1;
        if(bound==(U(1)<<b)) return 0;
        U mid=U(1)<<(b-1);
        if(bound<mid) return make(off,tail(off+1,b-1,bound),1);
        return make(off,0,tail(off+1,b-1,bound-mid));
    }
    // Subdivide the range of X only while its endpoint thresholds differ.
    Id compare(Id off,Id a,Id b,U prefix=0,Id depth=0) {
        auto bound=[&](U x) {
            if(repeat) {
                // Read b digits of the infinite periodic expansion of X.
                U word=x, span=a;
                while(span<b) { word=(word<<a)|x; span+=a; }
                U part=word>>(span-b);
                Id shift=b%a;
                U rot=((x<<shift)&((U(1)<<a)-1)) | (x>>(a-shift));
                return part+U(rot>=x);
            }
            return U(Wide(x)*((U(1)<<b)-1)/((U(1)<<a)-1))+1;
        };
        U lo=bound(prefix<<(a-depth));
        U hi=bound(((prefix+1)<<(a-depth))-1);
        if(lo==hi) return tail(off+a,b,lo);
        Id left=compare(off,a,b,2*prefix,depth+1);
        Id right=compare(off,a,b,2*prefix+1,depth+1);
        return make(off+depth,left,right);
    }
    // Ordered Apply with a direct-mapped memo table. A collision costs time only.
    template<bool is_or> Id apply(Id x,Id y) {
        if(x>y) std::swap(x,y);
        if(x==y) return x;
        if(x==0) return is_or ? y : 0;
        if(x==1) return is_or ? 1 : y;
        size_t p=(hash_pair(x,y) & (cache.size()-2)) + unsigned(is_or);
        const auto c=cache[p];
        if(c.a==x && c.b==y) return c.out;
        auto a=nodes[x], b=nodes[y];
        Id i=std::min(a.bit,b.bit);
        Id l=apply<is_or>(a.bit==i?a.low:x,b.bit==i?b.low:y);
        Id h=apply<is_or>(a.bit==i?a.high:x,b.bit==i?b.high:y);
        Id z=make(i,l,h);
        cache[p]={x,y,z};
        return z;
    }
    // Alternate construction. Compare XY with YX, beginning at the last
    // bit and wrapping the remaining comparison in a first-difference test.
    Id lex(Id off,Id a,Id b) {
        Id t=0;
        for (Id j=a+b; j-->0;) {
            Id u=off+j, v=off+(j+a)%(a+b);
            Id zero=make(u,1,0), one=make(v,0,1);
            Id less=apply<false>(zero,one);
            Id le=apply<true>(zero,one);
            t=apply<true>(less,apply<false>(le,t));
        }
        return t;
    }
    // Compact after a batch of cuts. Child IDs always precede their parents.
    Id compact(Id root) {
        std::vector<Id> map(nodes.size());
        map[root]=map[1]=1;
        for(Id x=Id(nodes.size());x-->2;) if(map[x]) {
            map[nodes[x].low]=map[nodes[x].high]=1;
        }
        map[0]=0;
        Id next=2;
        for(Id x=2;x<nodes.size();x++) if(map[x]) {
            auto a=nodes[x];
            nodes[next]={a.bit,map[a.low],map[a.high],0};
            map[x]=next++;
        }
        nodes.resize(next); reindex();
        std::fill(cache.begin(),cache.end(),Cache{});
        return map[root];
    }
    // Forward propagation counts prefixes reaching each node.
    U forward(Id root) const {
        std::vector<U> arrivals(nodes.size());
        arrivals[root]=U(1)<<nodes[root].bit;
        for(Id x=Id(nodes.size());x-->2;) {
            auto a=nodes[x];
            for(Id y : {a.low,a.high})
                arrivals[y] += arrivals[x]<<(nodes[y].bit-a.bit-1);
        }
        if(arrivals[0]+arrivals[1]!=(U(1)<<n)) throw std::logic_error("mass imbalance");
        return arrivals[1];
    }
    U count(Id root) const {
        std::vector<U> subtotal(nodes.size());
        subtotal[1]=1;
        for(Id x=2;x<nodes.size();x++) {
            const auto a=nodes[x];
            for(Id y : {a.low,a.high})
                subtotal[x] += subtotal[y]<<(nodes[y].bit-a.bit-1);
        }
        return subtotal[root]<<nodes[root].bit;
    }
};
int main(int argc,char **argv) {
    bool lexMode=argc==3 && std::string_view(argv[2])=="--lex";
    bool repeatMode=argc==3 && std::string_view(argv[2])=="--repeat";
    if(argc!=2 && !lexMode && !repeatMode) { std::cerr<<"usage: divided LENGTH [--lex|--repeat]\n"; return 2; }
    int size=0;
    std::string_view input(argv[1]);
    auto parsed=std::from_chars(input.data(),input.data()+input.size(),size);
    if(parsed.ec!=std::errc{} || parsed.ptr!=input.data()+input.size() || size<1 || size>63)
        return 2;
    Id n=Id(size);
    BDD bdd(n);
    bdd.repeat=repeatMode;
    std::vector<std::array<Id,4>> cuts;
    for(Id a=1;a+1<n;a++) for(Id b=1;a+b<n;b++) {
        Id c=n-a-b;
        cuts.push_back({std::min(b,std::max(a,c)),a,b,c});
    }
    std::sort(cuts.begin(),cuts.end());
    if(repeatMode) std::sort(cuts.begin(),cuts.end(),[](auto u,auto v) {
        return std::tie(u[0],u[2],u[3])<std::tie(v[0],v[2],v[3]);
    });
    if(lexMode) std::reverse(cuts.begin(),cuts.end());
    Id root=0;
    size_t limit=4000000;
    for(auto [cost,a,b,c]:cuts) {
        Id l=lexMode ? bdd.lex(0,a,b) : bdd.compare(0,a,b);
        Id r=lexMode ? bdd.lex(a,b,c) : bdd.compare(a,b,c);
        root=bdd.apply<true>(root,bdd.apply<false>(l,r));
        if(bdd.nodes.size() > limit) {
            root=bdd.compact(root);
            limit=bdd.nodes.size()+4000000;
        }
    }
    root=bdd.compact(root);
    U total=bdd.count(root);
    if(bdd.forward(root)!=total) throw std::logic_error("count disagreement");
    std::cout<<n<<" "<<total<<" "<<bdd.nodes.size()-2<<"\n";
}
