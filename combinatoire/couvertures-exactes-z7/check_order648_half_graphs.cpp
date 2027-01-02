// Exact finite certificate for the order-648 obstruction.
// g++ -O3 -std=c++17 check_order648_half_graphs.cpp -o check648 && ./check648
// Uses only integer arithmetic, with an 81-bit mask in __uint128_t.
// First verify check_order648_projective.py.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <cassert>
using U=__uint128_t;
using V=std::array<int,4>;
using W=std::array<int,3>;
int cnt(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int first(U x){assert(x);return (uint64_t)x?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll((uint64_t)(x>>64));}
int translate(int mask,int q){int ans=0;for(int k=0;k<8;k++)if(mask>>k&1)ans|=1<<(k^q);return ans;}

// Only type I can have two components. One is affine with mode 1;
// the other has non-affine Walsh support {2,3,6,7}, so its xor sum is 2.
void lift2(U r,U c1,U c2,int (&nb)[81][14],uint64_t &transport,uint64_t &signedok){
    int qs[]={1,1,1,2,2,4,6};
    do {for(int swap=0;swap<2;swap++){
        U A=swap?c2:c1,B=swap?c1:c2;
        int masks[81]={};
        auto propagate=[&](U C,int init){
            int p=first(C);masks[p]=init;U todo=U(1)<<p,visited=todo;
            while(todo){int x=first(todo);todo&=todo-1;
                for(int j=0;j<14;j++){int y=nb[x][j];if(!(C>>y&1))continue;
                    int m=255^translate(masks[x],qs[j/2]);
                    if(visited>>y&1){if(masks[y]!=m)return false;}
                    else{masks[y]=m;todo|=U(1)<<y;visited|=U(1)<<y;}
                }
            }
            assert(visited==C);return true;
        };
        // A common parity translation fixes the affine starting mask.
        if(!propagate(A,0x55))continue;
        for(int mask=0;mask<256;mask++)if(__builtin_popcount((unsigned)mask)==4){
            int t=0;for(int i=0;i<8;i++)if(mask>>i&1)t^=i;
            if(t!=2)continue;
            if(!propagate(B,mask))continue;
            transport++;
            // At a non-half vertex all remaining contributions are
            // constant in q, so half-neighbour counts must be constant.
            bool ok=true;
            for(int p=0;p<81&&ok;p++)if(!(r>>p&1)){
                int counts[8]={};
                for(int j=0;j<14;j++){int y=nb[p][j];if(!(r>>y&1))continue;
                    int m=translate(masks[y],qs[j/2]);
                    for(int q=0;q<8;q++)counts[q]+=m>>q&1;
                }
                for(int q=1;q<8;q++)if(counts[q]!=counts[0]){ok=false;break;}
            }
            if(ok)signedok++;
        }
    }}while(std::next_permutation(qs,qs+7));
}
void scan(const std::vector<U>&basis,int (&nb)[81][14],
          size_t dim,uint64_t expectedLight,uint64_t expectedDegree,
          uint64_t expectedTwo,uint64_t expectedTransport){
    U adj[81]={};
    for(int p=0;p<81;p++){
        for(int j:nb[p]){assert(j!=p);adj[p]|=U(1)<<j;}
        assert(cnt(adj[p])==14);
    }
    assert(basis.size()==dim && dim<63);
    // Independence cross-check of the binary basis.
    U echelon[81]={};
    for(U t:basis){while(t){int i=first(t);
        if(echelon[i])t^=echelon[i];else{echelon[i]=t;break;}
    }assert(t);}
    uint64_t light=0,degree=0,comps[82]={},transport=0,signedok=0;
    U r=0;uint64_t end=1ULL<<basis.size();
    // Nonzero words in binary reflected Gray-code order.
    for(uint64_t k=1;k<end;k++){
        r^=basis[__builtin_ctzll(k)];
        if(cnt(r)>36)continue;
        light++;
        U m=r;bool ok=true;
        while(m){int p=first(m);m&=m-1;if(cnt(adj[p]&r)!=4){ok=false;break;}}
        if(!ok)continue;
        degree++;
        int cc=0;U c1=0;m=r;
        while(m){cc++;U todo=U(1)<<first(m);m^=todo;
            while(todo){int p=first(todo);todo&=todo-1;
                U next=adj[p]&m;m^=next;todo|=next;
            }
            if(cc==1)c1=r^m;
        }
        comps[cc]++;
        if(cc==2)lift2(r,c1,r^c1,nb,transport,signedok);
    }
    printf("dim=%zu light=%llu degree4=%llu two=%llu transport=%llu signed=%llu\n",
        dim,(unsigned long long)light,(unsigned long long)degree,
        (unsigned long long)comps[2],(unsigned long long)transport,(unsigned long long)signedok);
    assert(light==expectedLight&&degree==expectedDegree&&comps[2]==expectedTwo);
    assert(comps[1]+comps[2]==degree);
    assert(transport==expectedTransport&&signedok==0);
}
int dot(V a,V b){int r=0;for(int j=0;j<4;j++)r+=a[j]*b[j];return r%3;}
int id(V a){int x=0;for(int j=0;j<4;j++)x=3*x+a[j];return x;}
int id(W a){return a[0]*9+a[1]*3+a[2];}
int phase(W a,W b){return (a[0]*b[0]+3*(a[1]*b[1]+a[2]*b[2]))%9;}

void elementary(){
    std::vector<V> v,d;
    for(int k=0;k<81;k++){
        V a{};int u=k;for(int j=3;j>=0;j--){a[j]=u%3;u/=3;}
        v.push_back(a);
        for(int j=0;j<4;j++)if(a[j]){if(a[j]==1)d.push_back(a);break;}
    }
    int reps[5][7]={{0,1,2,4,5,13,14},{0,1,2,4,5,13,16},{0,1,2,4,5,13,25},
                    {0,1,2,4,13,22,36},{0,1,4,8,13,17,24}};
    uint64_t expected[5][5]={{20,215622,621,81,2592},{18,56790,252,27,864},
        {22,928512,783,0,0},{28,56414844,31356,405,15552},{16,14022,162,0,0}};
    for(int k=0;k<5;k++){
        auto &a=reps[k];std::vector<U> basis;int nb[81][14]={};
        for(V b:d){int n=0;for(int i:a)n+=dot(b,d[i])==0;if(n!=1)continue;
            for(int j=1;j<=2;j++){U x=0;for(int p=0;p<81;p++)
                if(dot(b,v[p])==0||dot(b,v[p])==j)x|=U(1)<<p;
                basis.push_back(x);
            }
        }
        for(int p=0;p<81;p++){int jj=0;for(int i:a)for(int s=1;s<=2;s++){
            V b=v[p];for(int j=0;j<4;j++)b[j]=(b[j]+s*d[i][j])%3;
            nb[p][jj++]=id(b);
        }}
        printf("elementary %d: ",k+1);
        auto &e=expected[k];scan(basis,nb,e[0],e[1],e[2],e[3],e[4]);
    }
}
void thin(){
    std::vector<W> v;
    for(int x=0;x<9;x++)for(int y=0;y<3;y++)for(int z=0;z<3;z++)v.push_back({x,y,z});
    for(int y=0;y<3;y++)for(int z=0;z<3;z++){
        W a[]={{3,1,0},{3,0,1},{3,1,1},{3,1,2},{1,0,0},{4,0,0},{7,y,z}};
        std::vector<U> basis;int nb[81][14]={};bool seen[81]={};
        for(W b:v){
            if(seen[id(b)])continue;
            int c[9]={4,0,0,0,0,0,0,0};
            for(W d:a){int j=phase(b,d);c[j]++;c[(9-j)%9]++;}
            bool zero=true;for(int j=0;j<3;j++)zero&=c[j]==c[j+3]&&c[j]==c[j+6];
            if(!zero)continue;
            for(int s:{1,2,4,5,7,8})seen[id(W{b[0]*s%9,b[1]*s%3,b[2]*s%3})]=true;
            bool high=b[0]%3!=0;int d=high?3:1,m=high?9:3;
            for(int r=0;r<d;r++)for(int j=1;j<=2;j++){U t=0;
                for(int p=0;p<81;p++){int w=phase(b,v[p])/(9/m);
                    if(w==r||w==r+j*d)t|=U(1)<<p;
                }
                basis.push_back(t);
            }
        }
        for(int p=0;p<81;p++){int jj=0;for(W d:a)for(int s:{1,-1}){
            W b={(v[p][0]+s*d[0]+9)%9,(v[p][1]+s*d[1]+3)%3,(v[p][2]+s*d[2]+3)%3};
            nb[p][jj++]=id(b);
        }}
        printf("thin (%d,%d): ",y,z);
        if(y==0&&z==0)scan(basis,nb,28,56414844,31356,405,15552);
        else if(y==0)scan(basis,nb,22,743211,6291,162,0);
        else scan(basis,nb,16,11205,180,0,0);
    }
}
int main(){elementary();thin();puts("All order-648 tests passed.");}
