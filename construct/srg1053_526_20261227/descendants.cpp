// Count four-cliques through each vertex of every normalized descendant.
// g++ -O3 -march=native -fopenmp -std=c++17 descendants.cpp -o descendants
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <set>
#include <numeric>
using namespace std;
constexpr int n=1054, w=(n+63)/64;
using Word=uint64_t;
using Row=array<Word,w>;
using Counts=array<int,n>;
using Table=array<Counts,n>;
static int C[n][n];
static Table L;
void read_graph(const string &file) {
    ifstream input(file);
    string g;
    getline(input,g);
    assert(g.size()==4+((n-1)*(n-2)/2+5)/6);
    assert(g[0]=='~' && ((g[1]-63)*4096+(g[2]-63)*64+g[3]-63)==n-1);
    int b=0;
    for(int i=1;i<n;++i) {
        C[0][i]=C[i][0]=1;
        for(int j=1;j<i;++j,++b) {
            int a=((g[4+b/6]-63)>>(5-b%6))&1;
            C[i][j]=C[j][i]=1-2*a;
        }
    }
}
inline int first(Word x) {return __builtin_ctzll(x);}
inline int size_bits(Word x) {return __builtin_popcountll(x);}
// Count triangles i<j<k in the subgraph induced by the neighbors of y.
// The adjacency rows U[i] carry only entries with column > i.
int triangles(const Row &T, const Row *U) {
    int total=0,ct=0;
    for(int a=0;a<w;++a) for(Word I=T[a];I;I&=I-1) {
        const int i=64*a+first(I);
        ++ct;
        Row R;
        for(int b=a;b<w;++b) R[b]=U[i][b]&T[b];
        for(int b=a;b<w;++b) for(Word J=R[b];J;J&=J-1) {
            const int j=64*b+first(J);
            for(int c=b;c<w;++c) total+=size_bits(R[c]&U[j][c]);
        }
    }
    assert(ct==526);
    return total;
}
void compute(int e) {
    // Root x, order of all other vertices retained, x isolated.
    // By symmetry L[x][y]=L[y][x]. Compute just one triangle of L.
    #pragma omp parallel for schedule(dynamic)
    for(int x=0;x<n;++x) {
        Row U[n]={},N[n]={};
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
            if(e*C[x][i]*C[x][j]*C[i][j]<0) {
                U[i][j/64]|=Word(1)<<(j%64);
                N[i][j/64]|=Word(1)<<(j%64);
                N[j][i/64]|=Word(1)<<(i%64);
            }
        }
        for(int y=x+1;y<n;++y) L[y][x]=L[x][y]=triangles(N[y],U);
    }
}
int main() {
    set<Counts> all;
    set<long long> totals;
    for(string f:{"srg1053_526_262_263.g6","srg1053_526_262_263_b.g6"}) {
        read_graph(f);
        for(int e:{1,-1}) {
            compute(e);
            string name=f+(e==1?".plus":".minus");
            ofstream out(name+".txt");
            set<Counts> pro;
            set<long long> k4;
            for(int x=0;x<n;++x) {
                Counts p=L[x];
                sort(p.begin(),p.end());
                auto s=accumulate(p.begin(),p.end(),0LL);
                assert(p[0]==0 && p[1]>0 && s%4==0);
                all.insert(p); pro.insert(p); k4.insert(s/4); totals.insert(s/4);
                out<<x<<" "<<s/4<<"\n";
                if(x==0) cout<<name<<" original K4 "<<s/4<<", min/max local "<<p[1]<<" "<<p[n-1]<<endl;
            }
            cout<<"profiles "<<pro.size()<<", different totals "<<k4.size()<<", range "<<*k4.begin()<<" "<<*k4.rbegin()<<endl;
            cout<<"cumulative profiles "<<all.size()<<", totals "<<totals.size()<<endl;
        }
    }
}
