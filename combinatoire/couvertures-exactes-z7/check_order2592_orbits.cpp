// g++ -std=c++17 -O3 check_order2592_orbits.cpp -o orbits
// ./orbits | python3 check_order2592_modes.py
// Enumerate representatives. All indices use mixed-radix lexicographic order.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <functional>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using V=vector<int>;
using S=array<int,7>;
int d,r;
vector<V> G;
V M,dirs,qord,chs;
int lo[32][32],addt[32][32],nt[32],mask[32];
// Generate Q, or its dual, by spanning the binary reduction.
bool gen(const V& w){
 int b[6]={},k=0;
 for(int u:w){
    int x=mask[u];
    for(int h=0;h<r;h++) if((x>>h)&1){
        if(!b[h]){b[h]=x;k++;break;}
        x^=b[h];
    }
 }
 return k==r;
}
int enc(const V& v){int t=0;for(int i=0;i<r;i++)t=t*M[i]+(v[i]%M[i]);return t;}
vector<V> aut;
void setup(V mod){
 M=mod;r=M.size();d=M[0];G.clear();dirs.clear();qord.clear();chs.clear();aut.clear();
 for(int n=0;n<32;n++){
   V v(r);int u=n;int m=0,t=1;
   for(int j=r-1;j>=0;j--){v[j]=u%M[j];u/=M[j];m|=(v[j]%2)<<j;t=max(t,M[j]/gcd(M[j],v[j]));}
   mask[n]=m;G.push_back(v);qord.push_back(t);
   for(int j=0;j<r;j++)v[j]=(M[j]-v[j])%M[j];
   nt[n]=enc(v);if(n && n<=nt[n])dirs.push_back(n);
 }
 for(int i=0;i<32;i++)for(int j=0;j<32;j++){
    int t=0;V v(r);for(int k=0;k<r;k++){t+=G[i][k]*G[j][k]*(d/M[k]);v[k]=(G[i][k]+G[j][k])%M[k];}
    lo[i][j]=min(t%d,(d-t%d)%d);addt[i][j]=enc(v);
 }
 // Keep one generator of each cyclic subgroup of the dual.
 for(int u:dirs){
    int a=0,t=32;for(int i=0;i<qord[u];i++){a=addt[a][u];if(i%2==0)t=min(t,a);}
    if(t==u)chs.push_back(u);
 }
 // Enumerate all images of the generators, removing duplicate actions.
 function<void(V)> aux=[&](V v){
   if((int)v.size()==r){
    if(!gen(v))return;
    V w(32);
    for(int i:dirs){
        int a=0;for(int j=0;j<r;j++)for(int b=0;b<G[i][j];b++)a=addt[a][v[j]];
        w[i]=min(a,nt[a]);
    }
    aut.push_back(w);return;
   }
   for(int i=1;i<32;i++)if(qord[i]==M[v.size()]){auto l=v;l.push_back(i);aux(l);}
 };
 aux({});sort(aut.begin(),aut.end());aut.erase(unique(aut.begin(),aut.end()),aut.end());
}
// Modulo three and normalized trace restrictions on the entire spectrum.
bool valid(const S&a,int c){
 int f[17]={};for(int x:a)f[lo[c][x]]++;
 if((2+f[0]-f[d/2])%3 || f[0]+2*f[d/2]<4)return false;
 for(int j=1;j<d/4;j++) if((f[j]-f[d/2-j])%3)return false;
 return true;
}
// Distinguished positions, with orientations relaxed independently.
int ctest(const S&a,int c,bool& large){
 int f[17]={};for(int x:a)f[lo[c][x]]++;
 int u=0;
 for(int j=0;j<7;j++){
    int k=lo[c][a[j]];if(k==0)continue;int t=d/gcd(d,k);bool ok=1;
    if(t>=8)ok=f[0]==4&&f[k]==3;
    else{
     int n=t==4?4:2;
     if(f[0]<n)ok=0;
     else {f[k]--;f[0]-=n;
       for(int i=0;i<=d/4;i++)if(i==d/4?f[i]%2:f[i]!=f[d/2-i])ok=0;
       f[k]++;f[0]+=n;
     }
    }
    if(ok){
      u|=1<<j;
      if(t>=4)large=true;
    }
 }
 return u;
}
set<S> seen;
int tag=0,printed=0;
void scan(S a){
 if(!gen(V(a.begin(),a.end())) || seen.count(a))return;
 int u=0;
 bool large=false;
 V w;
 for(int c:chs){
    if(!valid(a,c))continue;
    u |= ctest(a,c,large);
    w.push_back(c);
 }
 int marked=bitset<7>(u).count();
 if(!large || marked<5 || !gen(w))return;
 if(marked==5)for(int i=0;i<7;i++)
    if(!(u>>i&1) && qord[a[i]]>2)return;
 for(const auto& m:aut){
    S b;
    for(int i=0;i<7;i++)b[i]=m[a[i]];
    sort(b.begin(),b.end());
    seen.insert(b);
 }
 ++printed;
 cout<<tag;
 for(int x:a)cout<<" "<<x;
 cout<<"\n";
}
void loop(S a,int n,int k){
 if(n==7)return scan(a);
 for(int j=k;j<(int)dirs.size();j++){
    if(n>=3&&a[n-3]==dirs[j])continue;
    a[n]=dirs[j];loop(a,n+1,j);
 }
}
int main(){
 const int totals[]={8,63,65,179,52};
 for(auto v:vector<V>{{16,2},{8,4},{8,2,2},{4,4,2},{4,2,2,2}}){
    setup(v);
    printed=0;
    seen.clear();
    loop({},0,0);
    cerr<<"group "<<tag<<", multisets "<<seen.size()<<", orbits "<<printed<<"\n";
    assert(printed==totals[tag]);
    ++tag;
 }
}
