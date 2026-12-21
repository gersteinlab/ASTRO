// Optional native decoder. Only the isolated streaming worker calls run().
#include <Python.h>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

namespace {
using namespace std;
constexpr int limit = 3;
constexpr int shift = 2;
constexpr int tie_id = 255;
constexpr int absent = 1000000;
constexpr int alphabetOffset(int length) {
    int n = 0;
    for (int k = 0, block = 1; k < length; ++k, block *= 4) n += block;
    return n;
}

struct Hit {
    int cost = absent;
    int64_t id = 0;
    void add(int d, int64_t label) {
        if (d < cost) { cost = d; id = label; }
        else if (d == cost && label != id) id = -1;
    }
};

// Myers global edit distance. A non-ACGT query base counts as a mismatch.
struct Pattern {
    array<uint64_t,256> mask{};
    string reference;
    int size;
    explicit Pattern(const string &s) : reference(s),size(s.size()) {
        if (!size) throw invalid_argument("Empty pattern");
        if (size>64) return;
        for (int i = 0; i < size; ++i)
            mask[static_cast<unsigned char>(s[i])] |= uint64_t{1} << i;
    }
    int distance(const string &s, int begin, int end, int suffix_min=0) const {
        int best=absent;
        // Use the ordinary recurrence when the pattern exceeds a machine word.
        if (size>64) {
            vector<int> row(size+1);
            for (int j=0;j<=size;++j) row[j]=j;
            for (int k=0;k<end-begin;++k) {
                char b=s[suffix_min?end-1-k:begin+k];
                int prev=row[0]++;
                for (int j=1;j<=size;++j) {
                    int old=row[j];
                    row[j]=min({prev+(b!=reference[j-1]),old+1,row[j-1]+1});
                    prev=old;
                }
                if(k+1>=suffix_min) best=min(best,row[size]);
            }
            return suffix_min?best:row[size];
        }
        uint64_t pos = ~uint64_t{0}, neg = 0;
        int d = size;
        for (int i = begin; i < end; ++i) {
            uint64_t eq = mask[static_cast<unsigned char>(s[suffix_min?end-1-(i-begin):i])];
            uint64_t v = eq | neg;
            uint64_t h = (((eq & pos) + pos) ^ pos) | eq;
            uint64_t a = neg | ~(h | pos), b = pos & h;
            d += int((a >> (size-1)) & 1) - int((b >> (size-1)) & 1);
            a = (a << 1) | 1;
            b <<= 1;
            pos = b | ~(v | a);
            neg = a & v;
            if(suffix_min && i-begin+1>=suffix_min) best=min(best,d);
        }
        return suffix_min?best:d;
    }
};

struct Axis {
    int length=0, low=0, high=0;
    vector<string> refs;
    vector<Pattern> patterns;
    vector<uint16_t> table;
    unordered_map<string,Hit> near;

    // Only the compact backend calls this function. Its largest tag is 8 nt.
    void extend(int id, int depth, int key, const int *row, int prefix) {
        if (depth >= low && row[length] <= limit) {
            auto &slot = table[alphabetOffset(depth)+key];
            if (!slot || row[length] < (slot >> 8)) slot = (row[length] << 8) | id;
            else if (row[length] == (slot >> 8) && (slot & 255) != id)
                slot = (row[length] << 8) | tie_id;
        }
        if (depth == high) return;
        for (int c = 0; c < 4; ++c) {
            if (depth == 0 && c != prefix) continue;
            int next[9] = {depth+1}, minimum = next[0];
            for (int j=1; j<=length; ++j) {
                next[j]=min({next[j-1]+1, row[j]+1,
                             row[j-1]+("ACGT"[c] != refs[id-1][j-1])});
                minimum=min(minimum,next[j]);
            }
            if (minimum <= limit) extend(id,depth+1,key*4+c,next,prefix);
        }
    }

    void build(bool reverse, bool compact) {
        if (refs.empty()) throw invalid_argument("Empty barcode axis");
        length=refs.front().size();
        low=max(1,length-limit);
        high=length+limit;
        for (const auto &ref : refs) {
            if (int(ref.size())!=length) throw invalid_argument("Inconsistent axis lengths");
            // Reversed X allows one Myers scan for all suffix lengths.
            patterns.emplace_back(reverse ? string(ref.rbegin(),ref.rend()) : ref);
        }
        if (compact) {
            table.resize(alphabetOffset(high+1));
            #pragma omp parallel for schedule(dynamic)
            for (int prefix=0; prefix<4; ++prefix) {
                const int start[] = {0,1,2,3,4,5,6,7,8};
                for (int id=1; id<=int(refs.size()); ++id)
                    extend(id,0,0,start,prefix);
            }
        } else {
            // Sparse one-edit cache. Cap the potential string allocation
            // for large whitelists and retain exact distance fallback.
            bool cache_neighbors = length<=64 &&
                refs.size() * size_t(length+64) * (8*length+5) <= (64u<<20);
            for (int i=0; i<int(refs.size()); ++i) {
                const string &s=refs[i];
                near[s].add(0,i+1);
                if (!cache_neighbors) continue;
                for (int j=0;j<=length;++j) {
                    if (j<length) near[s.substr(0,j)+s.substr(j+1)].add(1,i+1);
                    for (char b:string("ACGT")) {
                        near[s.substr(0,j)+b+s.substr(j)].add(1,i+1);
                        if (j<length && s[j]!=b)
                            near[s.substr(0,j)+b+s.substr(j+1)].add(1,i+1);
                    }
                }
            }
        }
    }
    int64_t lengthCount() const {return refs.size();}
    const char* backend() const {return table.empty()?"hybrid":"compact";}

    Hit cached(const string &s,int begin,int end) const {
        if (table.empty()) {
            auto it=near.find(s.substr(begin,end-begin));
            return it==near.end()?Hit{}:it->second;
        }
        int key=0;
        for (int i=begin;i<end;++i) {
            char b=s[i];
            if (b!='A' && b!='C' && b!='G' && b!='T') return {};
            key=key*4+(b=='A'?0:b=='C'?1:b=='G'?2:3);
        }
        int w=table[alphabetOffset(end-begin)+key];
        return w ? Hit{w>>8,(w&255)==tie_id?-1:w&255} : Hit{};
    }

    // Negative begin denotes X. Search suffixes ending at the linker.
    Hit lookup(const string &s,int begin,int end) const {
        bool suffix=begin<0;
        int first=suffix?low:end-begin, last=suffix?min(end,high):end-begin;
        Hit best;
        int radius=table.empty() ? (near.size()==refs.size()?0:1) : limit;
        for(int n=first;n<=last;++n) {
            if (abs(n-length)>radius) continue;
            Hit h=cached(s,end-n,end);
            if (h.id) best.add(h.cost,h.id);
        }
        // Noncanonical bases are not cached and may add tied candidates.
        if (best.id && s.find_first_not_of("ACGT",end-last)>=size_t(end)) return best;
        best=Hit{};
        for(int i=0;i<int(patterns.size());++i)
            best.add(patterns[i].distance(s,suffix?end-last:begin,end,suffix?low:0),i+1);
        return best;
    }
};

struct Row {
    string name, raw, transcript, umi, quality;
    int u,v,w;
};

struct Decoder {
    Axis x,y;
    vector<string> labels[2];
    vector<unordered_set<int>> allowed;
    bool complete;
    Pattern linker, tail;

    Decoder(const string &file, const string &l, const string &t) : linker(l), tail(t) {
        ifstream in(file);
        unordered_map<string,int> ids[2];
        string a,b,i,j;
        size_t count=0;
        while (in >> a >> b >> i >> j) {
            auto add=[&](int k, const string &ref, const string &label, Axis &axis) {
                auto entry=ids[k].emplace(ref,int(axis.refs.size()));
                if(entry.second) {
                    labels[k].push_back(label);
                    axis.refs.push_back(ref);
                }
                return entry.first->second;
            };
            int u=add(0,a,i,x),v=add(1,b,j,y);
            allowed.resize(x.refs.size());
            count+=allowed[u].insert(v).second;
        }
        if (x.refs.empty() || y.refs.empty()) throw invalid_argument("Empty barcode whitelist");
        // One backend per run. Preserve each axis's actual sequence length.
        const bool compact = max(x.refs.front().size(), y.refs.front().size()) <= 8
                          && max(x.refs.size(), y.refs.size()) < tie_id;
        x.build(true, compact);
        y.build(false, compact);
        complete=count==x.refs.size()*y.refs.size();
        cerr<<"X="<<x.length<<" ("<<x.backend()<<") Y="<<y.length<<" ("<<y.backend()
            <<") legal_pairs="<<count<<" complete="<<complete<<'\n';
    }

    struct Span {
        Hit best;
        vector<int> costs;
        void fill(const Axis &axis,const string &s,int begin,int end) {
            if (!costs.empty()) return;
            bool suffix=begin<0;
            for (auto &pat:axis.patterns)
                costs.push_back(pat.distance(s,suffix?max(0,end-axis.high):begin,end,
                                             suffix?axis.low:0));
        }
    };
    // A legal unique independent optimum is also the constrained optimum.
    // Otherwise re-score all legal edges, including tied and second choices.
    Hit joint(Span &a,Span &b,const string &s,int u,int v,int w) const {
        int i=a.best.id-1,j=b.best.id-1;
        if (complete || (i>=0 && j>=0 && allowed[i].count(j))) {
            return {a.best.cost+b.best.cost,
                    i<0||j<0 ? -1 : int64_t(i)*y.lengthCount()+j+1};
        }
        a.fill(x,s,-1,u);
        b.fill(y,s,v,w);
        Hit best;
        for (int ix=0;ix<int(a.costs.size());++ix) {
            if (a.costs[ix]+b.best.cost>best.cost) continue;
            for (int iy:allowed[ix])
                best.add(a.costs[ix]+b.costs[iy],int64_t(ix)*y.lengthCount()+iy+1);
        }
        return best;
    }

    int64_t call(const Row &r) const {
        const string &s = r.raw;
        int n=s.size(), radius=linker.distance(s,r.u,r.v)==0?0:shift;
        int vlo=max(0,r.v-radius),vhi=min(n,r.v+radius);
        int wlo=max(0,r.w-radius),whi=min(n,r.w+radius);
        if (whi-vlo<y.low || wlo-vhi>y.high) return 0;
        Span ys[5][5];
        Hit best;
        int tails[5],budget=absent;
        for(int w=wlo;w<=whi;++w) {
            tails[w-wlo]=radius ? tail.distance(s,w,min(n,w+tail.size)):0;
            for(int v=vlo;v<=min(vhi,w);++v)
                ys[v-vlo][w-wlo].best=y.lookup(s,v,w);
        }
        for(int u=max(x.low,r.u-radius);u<=min(n,r.u+radius);++u) {
            Span a;
            a.best=x.lookup(s,-1,u);
            for(int v=max(vlo,u+1);v<=vhi;++v) {
                int ld=radius?linker.distance(s,u,v):0;
                for(int w=max(wlo,v);w<=whi;++w) {
                    auto &b=ys[v-vlo][w-wlo];
                    int extra=ld+tails[w-wlo];
                    if (extra+a.best.cost+b.best.cost>best.cost) continue;
                    Hit pair=joint(a,b,s,u,v,w);
                    int score=pair.cost+extra;
                    if(score<best.cost) budget=pair.cost;
                    else if(score==best.cost) budget=min(budget,pair.cost);
                    best.add(score,pair.id);
                }
            }
        }
        return budget<=limit ? best.id:0;
    }
};
} // namespace

static PyObject* run(PyObject*, PyObject *args) try {
    const char *file,*linker,*tail;
    int threads;
    if (!PyArg_ParseTuple(args,"sssi",&file,&linker,&tail,&threads)) return nullptr;
    if (threads<=0) throw invalid_argument("Bad thread count");
    omp_set_num_threads(threads);
    Decoder decoder(file,linker,tail);
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    vector<Row> rows(16384);
    vector<int64_t> calls(rows.size());
    long long accepted=0, tied=0, total=0;
    while (cin) {
        int n=0;
        for (auto &r:rows) {
            if (!(cin >> r.name)) break;
            if (!(cin >> r.raw >> r.u >> r.v >> r.w >> r.transcript >> r.umi >> r.quality)
                || r.u<0 || r.v<=r.u || r.w<r.v || r.w>int(r.raw.size())
                || r.quality.size()!=r.transcript.size())
                throw invalid_argument("Invalid rescue record " + r.name);
            ++n;
        }
        total+=n;
        #pragma omp parallel for schedule(dynamic,128)
        for (int i=0; i<n; ++i) calls[i]=decoder.call(rows[i]);
        for (int i=0; i<n; ++i) {
            int64_t p=calls[i];
            if (p<0) ++tied;
            if (p<=0) continue;
            ++accepted;
            const Row &r=rows[i];
            cout << '@' << r.name << "|:_:|" << decoder.labels[0][(p-1)/decoder.y.lengthCount()] << '_'
                 << decoder.labels[1][(p-1)%decoder.y.lengthCount()] << ':' << (r.umi=="-" ? "" : r.umi)
                 << '\n' << r.transcript << "\n+\n" << r.quality << '\n';
        }
    }
    cout.flush();
    cerr << "linker-aware candidates=" << total << " assigned=" << accepted
         << " tied=" << tied << " rejected=" << total-accepted-tied << '\n';
    if (!cout || cin.bad()) throw runtime_error("Decoder stream error");
    Py_RETURN_NONE;
} catch (const std::exception &e) {
    PyErr_SetString(PyExc_RuntimeError,e.what());
    return nullptr;
}

static PyMethodDef methods[] = {
    {"run",run,METH_VARARGS,"Decode a stream in the dedicated worker."},
    {nullptr,nullptr,0,nullptr}
};
static PyModuleDef module = {PyModuleDef_HEAD_INIT,"_barcode_rescue",nullptr,-1,methods};
PyMODINIT_FUNC PyInit__barcode_rescue() { return PyModule_Create(&module); }
