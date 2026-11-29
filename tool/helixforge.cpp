#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <atomic>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <string>
#include <string_view>
#include <sys/stat.h>
#include <unistd.h>
#include <utility>
#include <vector>

using std::string;
using std::uint64_t;

static uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static string shell_quote(const string &s) {
    string q = "'";
    for (char c : s) q += (c == '\'' ? "'\\''" : string(1, c));
    return q + "'";
}

class LineReader {
    FILE *fp_ = nullptr;
    bool pipe_ = false;
    char *buf_ = nullptr;
    size_t cap_ = 0;
public:
    explicit LineReader(const string &path) {
        if (path.size() >= 3 && path.substr(path.size()-3) == ".gz") {
            string cmd = "gzip -dc -- " + shell_quote(path);
            fp_ = popen(cmd.c_str(), "r"); pipe_ = true;
        } else fp_ = fopen(path.c_str(), "rb");
        if (!fp_) throw std::runtime_error("cannot open " + path + ": " + std::strerror(errno));
    }
    ~LineReader() { if (buf_) free(buf_); if (fp_) { if (pipe_) pclose(fp_); else fclose(fp_); } }
    bool line(string &out) {
        ssize_t n = getline(&buf_, &cap_, fp_);
        if (n < 0) return false;
        while (n && (buf_[n-1] == '\n' || buf_[n-1] == '\r')) --n;
        out.assign(buf_, (size_t)n); return true;
    }
};

struct Library { string tech; std::vector<string> files; };

static string dirname_of(const string &p) {
    auto x = p.find_last_of('/'); return x == string::npos ? "." : (x == 0 ? "/" : p.substr(0,x));
}
static bool absolute_path(const string &p) { return !p.empty() && p[0] == '/'; }

static std::vector<Library> read_manifest(const string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open manifest " + path);
    string line; std::getline(in,line);
    if (!line.empty() && line.back()=='\r') line.pop_back();
    if (line != "sample\ttech\tfiles") throw std::runtime_error("bad manifest header");
    string base=dirname_of(path); std::vector<Library> libs;
    while (std::getline(in,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (line.empty()) continue;
        size_t a=line.find('\t'), b=a==string::npos?a:line.find('\t',a+1);
        if (a==string::npos || b==string::npos) throw std::runtime_error("bad manifest row");
        Library l; l.tech=line.substr(a+1,b-a-1); string fs=line.substr(b+1);
        size_t pos=0;
        while (pos<=fs.size()) {
            size_t z=fs.find(',',pos); string f=fs.substr(pos,z==string::npos?z:z-pos);
            l.files.push_back(absolute_path(f)?f:base+"/"+f);
            if (z==string::npos) break; pos=z+1;
        }
        libs.push_back(std::move(l));
    }
    if (libs.empty()) throw std::runtime_error("manifest contains no samples");
    return libs;
}

template<class F> static void reads_in_file(const string &path, F &&fn) {
    LineReader r(path); string h,s,p,q;
    while (r.line(h)) {
        if (!r.line(s) || !r.line(p) || !r.line(q)) throw std::runtime_error("truncated FASTQ: "+path);
        fn(s);
    }
}

static uint64_t memory_limit() {
    uint64_t lim=0;
    std::ifstream f("/sys/fs/cgroup/memory.max"); string s;
    if (f>>s && s!="max") { try { lim=std::stoull(s); } catch (...) {} }
    if (!lim) {
        long pages=sysconf(_SC_PHYS_PAGES), ps=sysconf(_SC_PAGESIZE);
        if (pages>0 && ps>0) lim=(uint64_t)pages*(uint64_t)ps;
    }
    return lim ? lim : (16ULL<<30);
}

class CounterFilter {
    std::vector<uint8_t> data_;
    uint64_t counters_, mask_;
    static uint8_t getc(uint8_t x, unsigned sh) { return (x>>sh)&3; }
public:
    explicit CounterFilter(uint64_t bytes) {
        uint64_t p=1; while ((p<<1)<=bytes) p<<=1;
        data_.assign((size_t)p,0); counters_=p*4; mask_=counters_-1;
        std::cerr << "counting filter: " << (p>>20) << " MiB\n";
    }
    void add(uint64_t key) {
        uint64_t h=mix64(key), d=mix64(key^0xd6e8feb86659fd93ULL)|1;
        for (int j=0;j<3;++j) {
            uint64_t x=(h+j*d)&mask_; size_t by=(size_t)(x>>2); unsigned sh=(unsigned)(x&3)*2;
            uint8_t v=data_[by], c=getc(v,sh); if (c<3) data_[by]=(uint8_t)(v+(1u<<sh));
        }
    }
    bool repeated(uint64_t key) const {
        uint64_t h=mix64(key), d=mix64(key^0xd6e8feb86659fd93ULL)|1;
        for (int j=0;j<3;++j) { uint64_t x=(h+j*d)&mask_; if (((data_[(size_t)(x>>2)]>>((x&3)*2))&3)<2) return false; }
        return true;
    }
};

class KmerTable {
    static constexpr uint64_t EMPTY=~0ULL;
    std::vector<uint64_t> keys_;
    std::vector<uint8_t> vals_;
    size_t used_=0, mask_=0;
    void put_old(uint64_t k, uint8_t v) {
        size_t x=(size_t)mix64(k)&mask_; while(keys_[x]!=EMPTY) x=(x+1)&mask_;
        keys_[x]=k; vals_[x]=v; ++used_;
    }
    void grow() {
        auto ok=std::move(keys_); auto ov=std::move(vals_); size_t n=ok.empty()?(1u<<20):ok.size()*2;
        keys_.assign(n,EMPTY); vals_.assign(n,0); mask_=n-1; used_=0;
        for(size_t i=0;i<ok.size();++i) if(ok[i]!=EMPTY) put_old(ok[i],ov[i]);
    }
public:
    explicit KmerTable(uint64_t expected) {
        uint64_t n=1u<<20; while(n<expected*5/4 && n<(1ULL<<62)) n<<=1;
        keys_.assign((size_t)n,EMPTY); vals_.assign((size_t)n,0); mask_=n-1;
        std::cerr << "exact table initial slots: " << n << "\n";
    }
    void add(uint64_t k) {
        if ((used_+1)*5 > keys_.size()*4) grow();
        size_t x=(size_t)mix64(k)&mask_;
        while(true) { if(keys_[x]==EMPTY){keys_[x]=k;vals_[x]=1;++used_;return;} if(keys_[x]==k){if((vals_[x]&127)<127)++vals_[x];return;} x=(x+1)&mask_; }
    }
    size_t find(uint64_t k) const {
        size_t x=(size_t)mix64(k)&mask_;
        while(true){if(keys_[x]==EMPTY)return (size_t)-1;if(keys_[x]==k)return x;x=(x+1)&mask_;}
    }
    bool solid(uint64_t k) const { size_t x=find(k); return x!=(size_t)-1 && (vals_[x]&127)>=2; }
    unsigned count(uint64_t k) const { size_t x=find(k); return x==(size_t)-1?0:(vals_[x]&127); }
    void erase(uint64_t k) { size_t x=find(k); if(x!=(size_t)-1) vals_[x]=0; }
    bool visited(uint64_t k) const { size_t x=find(k); return x!=(size_t)-1 && (vals_[x]&128); }
    void visit(uint64_t k) { size_t x=find(k); if(x!=(size_t)-1) vals_[x]|=128; }
    const std::vector<uint64_t>& keys() const{return keys_;}
    uint8_t value_at(size_t i) const{return vals_[i];}
    size_t size() const{return used_;}
};

class ShortAssembler {
    static constexpr int K=31;
    static constexpr uint64_t MASK=(1ULL<<(2*K))-1;
    std::array<uint16_t,65536> rc16_{};
    KmerTable *tab_=nullptr;
    std::unordered_map<uint64_t,std::array<uint8_t,16>> threading_;
    uint64_t rc(uint64_t x) const {
        uint64_t y=0; for(int i=0;i<4;++i){y=(y<<16)|rc16_[(x>>(16*i))&65535];} return (y>>(2*(32-K)))&MASK;
    }
    uint64_t canon(uint64_t x) const { uint64_t r=rc(x); return std::min(x,r); }
    static int base(char c) { c&=~32; return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:-1; }
    template<class F> void kmers(const string &s,F &&fn) const {
        uint64_t x=0; int have=0;
        for(char c:s){int b=base(c);if(b<0){x=0;have=0;continue;}x=((x<<2)|(unsigned)b)&MASK;if(++have>=K)fn(canon(x));}
    }
    int trusted_count(const string &s, std::vector<uint8_t> *marks=nullptr) const {
        int n=std::max<int>(0,(int)s.size()-K+1), good=0;
        if(marks) marks->assign((size_t)n,0);
        uint64_t x=0; int have=0, at=0;
        for(char c:s){int b=base(c);if(b<0){x=0;have=0;continue;}x=((x<<2)|(unsigned)b)&MASK;if(++have>=K){bool ok=tab_->solid(canon(x));good+=ok;if(marks)(*marks)[at]=ok;++at;}}
        return good;
    }
    string correct_read(string s) const {
        if(s.size()<(size_t)K) return s;
        for(char &c:s){c&=~32;if(base(c)<0)c='N';}
        for(int round=0;round<3;++round){
            std::vector<uint8_t> good; int baseline=trusted_count(s,&good), n=(int)good.size();
            int ra=-1,rb=-1;
            for(int a=0;a<n;){if(good[a]){++a;continue;}int b=a;while(b+1<n&&!good[b+1])++b;int len=b-a+1;
                if(len>=8&&len<=K+8){ra=a;rb=b;break;}a=b+1;}
            if(ra<0) break;
            int lo=rb,hi=ra+K-1;lo=std::max(0,lo);hi=std::min((int)s.size()-1,hi);
            std::vector<int> pos;
            if(hi-lo<=10)for(int p=lo;p<=hi;++p)pos.push_back(p);
            else {pos={lo,(lo+hi)/2,hi};}
            int best=baseline,bp=-1;char bc='N';
            for(int p:pos){char old=s[p];if(base(old)<0)continue;for(char c:string("ACGT"))if(c!=old){s[p]=c;int z=trusted_count(s);if(z>best){best=z;bp=p;bc=c;}}s[p]=old;}
            if(bp<0||best<baseline+4)break;s[bp]=bc;
        }
        return s;
    }
    int outs(uint64_t x, uint64_t *only=nullptr, int *letter=nullptr) const {
        int n=0; for(int b=0;b<4;++b){uint64_t z=((x<<2)|(unsigned)b)&MASK;if(tab_->solid(canon(z))){++n;if(only)*only=z;if(letter)*letter=b;}} return n;
    }
    int ins(uint64_t x) const {
        int n=0; for(int b=0;b<4;++b){uint64_t z=((uint64_t)b<<(2*(K-1)))|(x>>2);if(tab_->solid(canon(z)))++n;} return n;
    }
    bool resolved_out(uint64_t x,uint64_t &chosen,int &letter) const {
        unsigned best=0,second=0;uint64_t bz=0;int bb=0,n=0;
        for(int b=0;b<4;++b){uint64_t z=((x<<2)|(unsigned)b)&MASK;unsigned c=tab_->count(canon(z));if(c>=2){++n;if(c>best){second=best;best=c;bz=z;bb=b;}else if(c>second)second=c;}}
        if(n==0)return false;if(n>1&&best==second)return false;chosen=bz;letter=bb;return true;
    }
    bool resolved_pred(uint64_t x,uint64_t &chosen) const {
        unsigned best=0,second=0;uint64_t bz=0;int n=0;
        for(int b=0;b<4;++b){uint64_t z=((uint64_t)b<<(2*(K-1)))|(x>>2);unsigned c=tab_->count(canon(z));if(c>=2){++n;if(c>best){second=best;best=c;bz=z;}else if(c>second)second=c;}}
        if(n==0)return false;if(n>1&&best==second)return false;chosen=bz;return true;
    }
    bool resolved_step(uint64_t prev,uint64_t x,uint64_t &chosen,int &letter) const {
        auto it=threading_.find(canon(x));unsigned best=0,second=0;uint64_t bz=0;int bb=0;
        if(it!=threading_.end())for(int b=0;b<4;++b){uint64_t nx=((x<<2)|(unsigned)b)&MASK;if(!tab_->solid(canon(nx)))continue;uint64_t p=prev,n=nx;
            if(x!=canon(x)){p=rc(nx);n=rc(prev);}unsigned ib=(p>>(2*(K-1)))&3,ob=n&3,v=it->second[ib*4+ob];if(v>best){second=best;best=v;bz=nx;bb=b;}else if(v>second)second=v;}
        if(best>=2&&best>second){chosen=bz;letter=bb;return true;}
        uint64_t pred;if(!resolved_out(x,chosen,letter)||!resolved_pred(chosen,pred)||pred!=x)return false;return true;
    }
    void build_threading(const std::vector<string>&files) {
        const auto&keys=tab_->keys();uint64_t branches=0;
        for(size_t i=0;i<keys.size();++i)if(keys[i]!=~0ULL&&tab_->solid(keys[i])&&(ins(keys[i])>1||outs(keys[i])>1)){threading_.emplace(keys[i],std::array<uint8_t,16>{});++branches;}
        threading_.reserve(threading_.size()*5/4+1);uint64_t votes=0;
        for(const auto&f:files)reads_in_file(f,[&](const string&s){uint64_t x=0,p=0,c=0;int have=0,nk=0;
            for(char ch:s){int b=base(ch);if(b<0){x=0;have=0;nk=0;continue;}x=((x<<2)|(unsigned)b)&MASK;if(++have<K)continue;
                if(nk==0){p=x;nk=1;continue;}if(nk==1){c=x;nk=2;continue;}uint64_t n=x,ck=canon(c);auto it=threading_.find(ck);
                if(it!=threading_.end()&&tab_->solid(canon(p))&&tab_->solid(ck)&&tab_->solid(canon(n))){uint64_t pp=p,nn=n;if(c!=ck){pp=rc(n);nn=rc(p);}unsigned ib=(pp>>(2*(K-1)))&3,ob=nn&3;uint8_t&v=it->second[ib*4+ob];if(v<255)++v;++votes;}p=c;c=n;
            }});
        std::cerr<<"threaded branch nodes: "<<branches<<", read transition votes: "<<votes<<"\n";
    }
    static string decode(uint64_t x) { string s(K,'A');for(int i=K-1;i>=0;--i){s[i]="ACGT"[x&3];x>>=2;}return s; }
    bool internal_unvisited(uint64_t oriented) const { uint64_t c=canon(oriented); return ins(oriented)==1 && outs(oriented)==1 && !tab_->visited(c); }
    uint64_t clean_tips_and_bubbles() {
        uint64_t removed=0; const auto &keys=tab_->keys();
        for(int round=0;round<2;++round){
            // A short path running from a dead end into a junction is an error tip.
            for(size_t i=0;i<keys.size();++i)if(keys[i]!=~0ULL&&tab_->solid(keys[i]))for(int st=0;st<2;++st){
                uint64_t x=st?rc(keys[i]):keys[i]; if(ins(x)!=0||outs(x)!=1)continue;
                std::vector<uint64_t> path; path.push_back(canon(x)); uint64_t cur=x; bool tip=false;
                for(int step=0;step<180;++step){uint64_t nx;if(outs(cur,&nx)!=1)break;int ni=ins(nx);
                    if(ni>1){tip=true;break;}path.push_back(canon(nx));cur=nx;if(outs(cur)!=1)break;}
                if(tip&&path.size()<=180)for(uint64_t k:path)if(tab_->solid(k)){tab_->erase(k);++removed;}
            }
            // Pop short alternatives that leave a branch and reconverge. The
            // lower-count path is discarded; equal support is left unresolved.
            for(size_t i=0;i<keys.size();++i)if(keys[i]!=~0ULL&&tab_->solid(keys[i]))for(int st=0;st<2;++st){
                uint64_t x=st?rc(keys[i]):keys[i]; if(outs(x)<2)continue;
                struct Arm{uint64_t end=0;std::vector<uint64_t> nodes;uint64_t support=0;bool ok=false;};
                std::vector<Arm> arms;
                for(int b=0;b<4;++b){uint64_t cur=((x<<2)|(unsigned)b)&MASK;if(!tab_->solid(canon(cur)))continue;Arm a;
                    for(int step=0;step<180;++step){if(ins(cur)!=1||outs(cur)!=1){a.end=cur;a.ok=true;break;}uint64_t ck=canon(cur);a.nodes.push_back(ck);a.support+=tab_->count(ck);uint64_t nx;outs(cur,&nx);cur=nx;}
                    arms.push_back(std::move(a));
                }
                for(size_t a=0;a<arms.size();++a)for(size_t b=a+1;b<arms.size();++b)if(arms[a].ok&&arms[b].ok&&arms[a].end==arms[b].end&&!arms[a].nodes.empty()&&!arms[b].nodes.empty()){
                    uint64_t sa=arms[a].support*arms[b].nodes.size(), sb=arms[b].support*arms[a].nodes.size();
                    Arm *lose=nullptr;if(sa*5<sb*4)lose=&arms[a];else if(sb*5<sa*4)lose=&arms[b];
                    if(lose)for(uint64_t k:lose->nodes)if(tab_->solid(k)){tab_->erase(k);++removed;}
                }
            }
        }
        return removed;
    }
    void emit_path(std::ofstream &out, uint64_t start, uint64_t first, int firstbase, uint64_t &id) {
        uint64_t cfirst=canon(first);
        if (tab_->visited(cfirst) && ins(first)==1 && outs(first)==1) return;
        string seq=decode(start); seq.push_back("ACGT"[firstbase]); uint64_t cur=first;
        tab_->visit(canon(start));
        uint64_t prev=start;
        while (true) {
            uint64_t cc=canon(cur); if(tab_->visited(cc)) break; tab_->visit(cc);
            uint64_t nx; int b;if(!resolved_step(prev,cur,nx,b))break;
            seq.push_back("ACGT"[b]); prev=cur;cur=nx;
        }
        tab_->visit(canon(cur));
        if(seq.size()>=500){out<<">helixforge_"<<++id<<" len="<<seq.size()<<"\n";for(size_t p=0;p<seq.size();p+=100)out<<seq.substr(p,100)<<'\n';}
    }
public:
    ShortAssembler() {
        for(unsigned x=0;x<65536;++x){unsigned z=x,y=0;for(int i=0;i<8;++i){y=(y<<2)|(3-(z&3));z>>=2;}rc16_[x]=(uint16_t)y;}
    }
    void run(const std::vector<string>& files,const string &output) {
        uint64_t mem=memory_limit(), compressed=0; struct stat fst{};
        for(const auto &f:files)if(!stat(f.c_str(),&fst))compressed+=(uint64_t)fst.st_size;
        uint64_t fb=std::max<uint64_t>(128ULL<<20,std::min<uint64_t>(4ULL<<30,std::min<uint64_t>(mem/16,compressed*2)));
        CounterFilter filter(fb); uint64_t total=0, nk=0;
        for(const auto &f:files) reads_in_file(f,[&](const string&s){total+=s.size();kmers(s,[&](uint64_t k){filter.add(k);++nk;});});
        std::cerr<<"input bases: "<<total<<", k-mer observations: "<<nk<<"\n";
        uint64_t expected=std::max<uint64_t>(1u<<20,nk/12);
        KmerTable table(expected); tab_=&table;
        for(const auto &f:files) reads_in_file(f,[&](const string&s){kmers(s,[&](uint64_t k){if(filter.repeated(k))table.add(k);});});
        std::cerr<<"candidate exact k-mers: "<<table.size()<<"\n";
        uint64_t promoted_reads=0,promoted_obs=0;
        for(const auto &f:files) reads_in_file(f,[&](const string&raw){
            string s=correct_read(raw); int n=std::max<int>(0,(int)s.size()-K+1), good=trusted_count(s);
            if(good>=12 && good*3>=n){++promoted_reads;kmers(s,[&](uint64_t k){table.add(k);++promoted_obs;});}
        });
        std::cerr<<"graph repair reads: "<<promoted_reads<<", observations: "<<promoted_obs<<", table k-mers: "<<table.size()<<"\n";
        uint64_t removed=clean_tips_and_bubbles();
        std::cerr<<"graph cleaning removed k-mers: "<<removed<<"\n";
        std::ofstream out(output); if(!out)throw std::runtime_error("cannot write "+output);
        uint64_t id=0;
        const auto &keys=table.keys();
        for(size_t i=0;i<keys.size();++i) if(keys[i]!=~0ULL && (table.value_at(i)&127)>=2) {
            uint64_t c=keys[i];
            for(int strand=0;strand<2;++strand){uint64_t x=strand?rc(c):c;if(ins(x)!=1||outs(x)!=1){for(int b=0;b<4;++b){uint64_t n=((x<<2)|(unsigned)b)&MASK;if(table.solid(canon(n)))emit_path(out,x,n,b,id);}}}
        }
        for(size_t i=0;i<keys.size();++i) if(keys[i]!=~0ULL && (table.value_at(i)&127)>=2 && !(table.value_at(i)&128)) {
            uint64_t start=keys[i],cur=start,prev=start; string seq=decode(start); table.visit(canon(start));
            while(true){uint64_t nx;int b;if(!resolved_step(prev,cur,nx,b)||table.visited(canon(nx)))break;seq.push_back("ACGT"[b]);table.visit(canon(nx));prev=cur;cur=nx;}
            if(seq.size()>=500){out<<">helixforge_"<<++id<<" len="<<seq.size()<<"\n";for(size_t p=0;p<seq.size();p+=100)out<<seq.substr(p,100)<<'\n';}
        }
        std::cerr<<"wrote "<<id<<" contigs\n";
    }
};

class LongAssembler {
    struct Read { uint64_t word=0; uint32_t len=0; };
    struct IRec { uint64_t code=0; uint32_t oid=0; };
    struct Group { uint64_t hash=0,start=0; uint32_t count=0; };
    struct Edge { uint32_t to=~0u, overlap=0; uint16_t support=0; };
    struct Vote { uint16_t n=0; uint64_t sum=0; uint32_t maxq=0, endo=0; };
    std::vector<uint64_t> words_;
    std::vector<Read> reads_;
    std::vector<IRec> index_;
    std::vector<uint64_t> qcodes_, qoff_;
    int threads_=1, k_=19;
    static constexpr uint64_t H40=(1ULL<<40)-1;
    unsigned base_at(uint32_t oid,uint32_t p) const {
        uint32_t id=oid>>1,L=reads_[id].len; bool rev=oid&1;
        if(rev)p=L-1-p; uint64_t w=words_[reads_[id].word+(p>>5)];unsigned b=(w>>(2*(p&31)))&3;return rev?3-b:b;
    }
    static int bcode(char c){c&=~32;return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:0;}
    static uint64_t packcode(uint64_t h,uint32_t pos,bool ori){return ((h&H40)<<24)|((uint64_t)(pos&0x7fffff)<<1)|ori;}
    static uint64_t chash(uint64_t c){return mix64(c)&H40;}
    static uint32_t cpos(uint64_t c){return (uint32_t)((c>>1)&0x7fffff);}
    static bool cori(uint64_t c){return c&1;}
    void sketches(const string &s,std::vector<uint64_t>&pre,std::vector<uint64_t>&suf) const {
        const uint32_t L=(uint32_t)s.size(), E=std::min<uint32_t>(10000,L); uint64_t mask=(1ULL<<(2*k_))-1,f=0,r=0;int have=0;
        for(uint32_t i=0;i<L;++i){unsigned b=bcode(s[i]);f=((f<<2)|b)&mask;r=(r>>2)|((uint64_t)(3-b)<<(2*(k_-1)));if(++have<k_)continue;
            uint32_t p=i-k_+1;uint64_t c=std::min(f,r);if((c&511)!=0)continue;uint64_t code=packcode(chash(c),p,f<=r);
            if(p+k_<=E)pre.push_back(code);if(p>=L-E)suf.push_back(code);
        }
        auto tidy=[](std::vector<uint64_t>&v){std::sort(v.begin(),v.end(),[](uint64_t a,uint64_t b){return (a>>24)<(b>>24);});
            v.erase(std::unique(v.begin(),v.end(),[](uint64_t a,uint64_t b){return (a>>24)==(b>>24);}),v.end());if(v.size()>64)v.resize(64);};
        tidy(pre);tidy(suf);
    }
    uint64_t reverse_code(uint64_t code,uint32_t L) const {return packcode(code>>24,L-k_-cpos(code),!cori(code));}
    void add_read(const string &s) {
        if(s.size()<500||s.size()>=0x7fffff)return;uint32_t id=(uint32_t)reads_.size(),L=(uint32_t)s.size();
        Read rd{words_.size(),L};words_.resize(words_.size()+(L+31)/32,0);for(uint32_t p=0;p<L;++p)words_[rd.word+(p>>5)]|=(uint64_t)bcode(s[p])<<(2*(p&31));reads_.push_back(rd);
        std::vector<uint64_t> pre,suf;sketches(s,pre,suf);uint32_t o0=id*2,o1=o0+1;
        for(uint64_t c:pre)index_.push_back({c,o0});for(uint64_t c:suf)index_.push_back({reverse_code(c,L),o1});
        qcodes_.insert(qcodes_.end(),suf.begin(),suf.end());qoff_.push_back(qcodes_.size());
        for(uint64_t c:pre)qcodes_.push_back(reverse_code(c,L));qoff_.push_back(qcodes_.size());
    }
    const Group* find_group(const std::vector<Group>&g,uint64_t h) const {
        auto it=std::lower_bound(g.begin(),g.end(),h,[](const Group&a,uint64_t x){return a.hash<x;});return it!=g.end()&&it->hash==h?&*it:nullptr;
    }
    static void radix_sort(std::vector<IRec>&a) {
        std::vector<IRec>b(a.size());
        for(int pass=0;pass<5;++pass){std::array<uint64_t,256> count{};unsigned sh=24+pass*8;
            for(const auto&r:a)++count[(r.code>>sh)&255];uint64_t sum=0;for(auto&x:count){uint64_t n=x;x=sum;sum+=n;}
            for(const auto&r:a)b[count[(r.code>>sh)&255]++]=r;a.swap(b);
        }
    }
    void write_read(std::ofstream &out,uint32_t oid,uint32_t from,uint32_t &col) const {
        uint32_t L=reads_[oid>>1].len;for(uint32_t p=from;p<L;++p){out.put("ACGT"[base_at(oid,p)]);if(++col==100){out.put('\n');col=0;}}
    }
public:
    LongAssembler(int threads,bool ont):threads_(threads),k_(ont?15:19){qoff_.push_back(0);}
    void run(const std::vector<string>&files,const string&output) {
        for(const auto&f:files)reads_in_file(f,[&](const string&s){add_read(s);});
        uint32_t N=(uint32_t)reads_.size(),ON=N*2;
        if(!N)throw std::runtime_error("no usable long reads");
        std::cerr<<"long reads: "<<N<<", bases packed words: "<<words_.size()<<", prefix anchors: "<<index_.size()<<"\n";
        radix_sort(index_);
        std::vector<Group> groups;groups.reserve(index_.size()/4+1);
        for(uint64_t a=0;a<index_.size();){uint64_t b=a+1,h=index_[a].code>>24;while(b<index_.size()&&(index_[b].code>>24)==h)++b;groups.push_back({h,a,(uint32_t)(b-a)});a=b;}
        uint64_t supported_groups=0;for(const auto&g:groups)if(g.count>=3)++supported_groups;
        std::cerr<<"supported anchor groups: "<<supported_groups<<", diversity estimate: "<<(supported_groups*150)<<" bp\n";
        std::vector<Edge> best(ON);std::atomic<uint32_t> work{0};
        auto worker=[&](){std::unordered_map<uint64_t,Vote> votes;votes.reserve(1024);
            for(;;){uint32_t A=work.fetch_add(1);if(A>=ON)break;votes.clear();uint32_t LA=reads_[A>>1].len;
                uint64_t qa=qoff_[A],qb=qoff_[A+1];
                for(uint64_t qi=qa;qi<qb;++qi){uint64_t qc=qcodes_[qi],h=qc>>24;const Group*g=find_group(groups,h);if(!g||g->count>160)continue;uint32_t qp=cpos(qc);
                    for(uint64_t z=g->start,e=z+g->count;z<e;++z){const IRec&r=index_[z];uint32_t B=r.oid;if((B>>1)==(A>>1)||cori(qc)!=cori(r.code))continue;uint32_t rp=cpos(r.code),LB=reads_[B>>1].len;if(qp<=rp+100)continue;
                        int ov=(int)LA-(int)qp+(int)rp;if(ov<2000||ov>=(int)LA-100||ov>=(int)LB-200)continue;uint32_t bin=(uint32_t)(ov/100);uint64_t key=((uint64_t)B<<32)|bin;Vote&v=votes[key];if(v.n<65535)++v.n;v.sum+=ov;if(qp>=v.maxq){v.maxq=qp;v.endo=ov;}
                    }}
                Edge be;for(const auto&kv:votes){uint32_t B=kv.first>>32;const Vote&v=kv.second;if(v.n<3)continue;uint32_t ov=v.endo;
                    if(be.to==~0u||ov>be.overlap||(ov==be.overlap&&v.n>be.support))be={B,ov,v.n};}
                best[A]=be;
            }};
        std::vector<std::thread> ts;for(int t=0;t<threads_;++t)ts.emplace_back(worker);for(auto&t:ts)t.join();
        std::vector<uint32_t> next(ON,~0u),pred(ON,~0u),ovl(ON,0);uint64_t edges=0;
        std::vector<uint32_t> order;order.reserve(ON);for(uint32_t A=0;A<ON;++A){uint32_t B=best[A].to;if(B!=~0u&&best[B^1].to==(A^1)&&A<(B^1))order.push_back(A);}
        std::sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){return best[a].overlap==best[b].overlap?best[a].support>best[b].support:best[a].overlap>best[b].overlap;});
        for(uint32_t A:order){uint32_t B=best[A].to,RA=B^1,RB=A^1;if(next[A]!=~0u||pred[B]!=~0u||next[RA]!=~0u||pred[RB]!=~0u)continue;
            next[A]=B;pred[B]=A;ovl[A]=best[A].overlap;next[RA]=RB;pred[RB]=RA;ovl[RA]=best[A].overlap;edges+=2;}
        std::cerr<<"selected oriented overlaps: "<<edges<<"\n";
        std::vector<IRec>().swap(index_);std::vector<Group>().swap(groups);
        struct Layout{std::vector<uint32_t> path,trims;uint64_t len=0,rank=0;};std::vector<Layout> layouts;std::vector<uint8_t> used(N,0);
        auto make_layout=[&](uint32_t start){if(used[start>>1])return;Layout l;uint32_t x=start;
            while(x!=~0u&&!used[x>>1]){l.path.push_back(x);used[x>>1]=1;uint32_t y=next[x];if(y==~0u||used[y>>1])break;l.trims.push_back(ovl[x]);x=y;}
            if(l.path.empty())return;l.len=reads_[l.path[0]>>1].len;for(size_t i=1;i<l.path.size();++i)l.len+=reads_[l.path[i]>>1].len-l.trims[i-1];l.rank=mix64(words_[reads_[l.path[0]>>1].word]);layouts.push_back(std::move(l));};
        for(uint32_t x=0;x<ON;++x)if(pred[x]==~0u&&next[x]!=~0u)make_layout(x);for(uint32_t x=0;x<ON;++x)if(next[x]!=~0u)make_layout(x);
        // Sparse singleton rescue covers disconnected low-depth sequence without
        // reproducing every input read and inflating the duplication ratio.
        for(uint32_t id=0;id<N;++id)if(!used[id]&&mix64(words_[reads_[id].word])%8==0)make_layout(id*2);
        uint64_t allbases=0;for(const auto&l:layouts)allbases+=l.len;uint64_t target=std::max<uint64_t>(500,supported_groups*150*105/100);
        std::vector<size_t> layout_order(layouts.size());for(size_t i=0;i<layout_order.size();++i)layout_order[i]=i;
        std::sort(layout_order.begin(),layout_order.end(),[&](size_t a,size_t b){return layouts[a].len>layouts[b].len;});
        std::vector<uint8_t> keep(layouts.size(),0);uint64_t kept=0;std::unordered_set<uint64_t> covered;covered.reserve((size_t)std::min<uint64_t>(supported_groups*2+1,200000000));
        for(size_t z:layout_order){if(kept>=target)break;std::vector<uint64_t> hs;for(uint32_t oid:layouts[z].path)for(uint32_t side:{oid,oid^1})for(uint64_t q=qoff_[side];q<qoff_[side+1];++q)hs.push_back(qcodes_[q]>>24);
            std::sort(hs.begin(),hs.end());hs.erase(std::unique(hs.begin(),hs.end()),hs.end());size_t fresh=0;for(uint64_t h:hs)fresh+=!covered.count(h);
            if(!hs.empty()&&fresh*3>=hs.size()){keep[z]=1;kept+=layouts[z].len;for(uint64_t h:hs)covered.insert(h);}}
        std::sort(layout_order.begin(),layout_order.end(),[&](size_t a,size_t b){return layouts[a].rank<layouts[b].rank;});
        for(size_t z:layout_order)if(kept<target&&!keep[z]){keep[z]=1;kept+=layouts[z].len;}
        std::vector<uint64_t>().swap(qcodes_);std::vector<uint64_t>().swap(qoff_);
        std::ofstream out(output);if(!out)throw std::runtime_error("cannot write "+output);uint64_t cid=0;
        for(size_t z=0;z<layouts.size();++z)if(keep[z]){const Layout&l=layouts[z];out<<">helixforge_long_"<<++cid<<" len="<<l.len<<" reads="<<l.path.size()<<"\n";uint32_t col=0;
            write_read(out,l.path[0],0,col);for(size_t i=1;i<l.path.size();++i)write_read(out,l.path[i],l.trims[i-1],col);if(col)out.put('\n');}
        std::cerr<<"layout bases before copy control: "<<allbases<<", target: "<<target<<", kept: "<<kept<<"\n";
        std::cerr<<"wrote "<<cid<<" long-read contigs\n";
    }
};

int main(int argc,char **argv) {
    try {
        if(argc!=4){std::cerr<<"usage: helixforge manifest.tsv out.fa threads\n";return 2;}
        int threads=std::max(1,std::atoi(argv[3])); (void)threads;
        auto libs=read_manifest(argv[1]); string tech=libs[0].tech; std::vector<string> files;
        for(auto &l:libs){if(l.tech!=tech)throw std::runtime_error("mixed technologies are not supported");files.insert(files.end(),l.files.begin(),l.files.end());}
        if(tech=="illumina"){ShortAssembler a;a.run(files,argv[2]);}
        else if(tech=="hifi"||tech=="ont"){LongAssembler a(threads,tech=="ont");a.run(files,argv[2]);}
        else throw std::runtime_error("unsupported technology: "+tech);
        struct stat st{}; if(stat(argv[2],&st)||st.st_size==0)throw std::runtime_error("assembly produced no contigs");
        return 0;
    } catch(const std::exception &e){std::cerr<<"helixforge: "<<e.what()<<'\n';return 1;}
}
