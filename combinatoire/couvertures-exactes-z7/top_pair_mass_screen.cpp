// Exact integer screening, 2 January 2027.
// Working research code; this does not decide binary lift existence.
// Compile: g++ -O3 -std=c++17 top_pair_mass_screen.cpp -o top_pair_mass_screen
// Assistance: ChatGPT (OpenAI); draft for Idriss Olivier Bado.
#include <array>
#include <iostream>
#include <numeric>
#include <vector>
#include <algorithm>
#include <cstdlib>
using namespace std;
constexpr int n=32,m=n/2,h=n/4;
using V=array<int,3>; using Rows=array<array<int,4>,3>;
int mod(int a,int N=n){return (a%N+N)%N;}
int inv(int a,int N){for(int b=1;b<N;b+=2)if(mod(a*b,N)==1)return b;abort();}
int paircol(int i,int j){if(i>j)swap(i,j);return i==0?j:3;}
V exrow(int col,const Rows& C){V a{};for(int i=0;i<3;i++) a[i]=C[i][col]; if(col){int i=col==3?1:0,j=col==1?1:2; a[i]++;a[j]++;}return a;}
int dot(V a,V b){return mod(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);}
bool common(const Rows&C,V d){for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){int k=3-i-j;for(int M=2*min(d[i],d[j]);M<=n;M*=2){int col=paircol(i,j),b=mod(-(1+C[i][col])*inv(1+C[j][col],M),M);auto c=[&](int t){return mod(C[i][t]+b*C[j][t],M);}; if(c(0)==M/2&& c(paircol(i,k))==mod(c(col)+M/2,M)&&c(paircol(j,k))==mod(c(col)+M/2,M))return true;}}return false;}
bool mask(const Rows&C,V w){int v[m]={4},p=0,q=0;int ts[]={dot(exrow(0,C),w),w[0],w[1],w[2],dot(exrow(1,C),w),dot(exrow(2,C),w),dot(exrow(3,C),w)};for(int t:ts){p+=t==0;q+=t==m;for(int u:{t,mod(-t)})v[u%m]+=u<m?1:-1;}if(p+2*q<4)return false;for(int t:v)if(t%3)return false;return true;}
int top(const Rows&C,bool cubicOnly=false){int s=0;for(int i=0;i<3;i++){int j=(i+1)%3,k=(i+2)%3;auto A=exrow(paircol(i,j),C),B=exrow(paircol(i,k),C);int id=inv(A[j]*B[k]-A[k]*B[j],n);for(int a:{1,-1})for(int b:{1,-1}){V w{};w[i]=1;w[j]=mod(id*((a-A[i])*B[k]-A[k]*(b-B[i])));w[k]=mod(id*(A[j]*(b-B[i])-B[j]*(a-A[i])));if(w[j]%2||w[k]%2)abort();if(mask(C,w))s|=1<<(1<<i);}}
for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){int k=3-i-j;auto A=exrow(paircol(i,j),C);for(int z:{0,h,m,3*h})for(int t:{0,h,m,3*h}){bool allowed=(z==m&&(t==m||t==h||t==3*h||t==0))||(t==m&&(z==h||z==3*h||z==0))||(z==0&&t==0);if(!allowed)continue;V w{};w[i]=1;w[k]=z;w[j]=mod(inv(A[j],n)*(t-A[i]-A[k]*z));if(w[j]%2!=1)abort();int e=dot(exrow(0,C),w);int zeros=(e==0)+(z==0)+(t==0),halves=(e==m)+(z==m)+(t==m);if(mask(C,w)&&(!cubicOnly||(zeros==2&&halves==1)))s|=1<<((1<<i)|(1<<j));}}
return s;}
int span_size(int s){int span=1;for(int a=1;a<8;a++)if(s>>a&1){int ns=span;for(int b=0;b<8;b++)if(span>>b&1)ns|=1<<(a^b);span=ns;}return __builtin_popcount((unsigned)span);}
vector<array<int,4>> rows(int d){vector<array<int,4>> R;for(int a=0;a<n;a+=d)for(int b=0;b<n;b+=d)for(int c=0;c<n;c+=d)for(int e=0;e<n;e+=d)if(gcd(gcd(gcd(gcd(n,a),b),c),e)==d)R.push_back({a,b,c,e});return R;}
int brute(const Rows&C){int s=0;for(int x=0;x<n;x++)for(int y=0;y<n;y++)for(int z=0;z<n;z++){int a=(x%2)+2*(y%2)+4*(z%2);if(a&&mask(C,{x,y,z}))s|=1<<a;}return s;}

 // Local binary top-cube and integral pair-mass screen, 2 January 2027.
 // Final two columns: affine matrices losing a top sign, and losing full top span.
 // The cubic-only condition follows from the constant three-direction marginal.
 // Reuses the exact Top36 mask. No binary realizability claim.
 struct Cube {int bits,k,s; array<int,8> tr;};
 int parity(int a){return __builtin_popcount((unsigned)a)%2;}
 vector<Cube> cubes(){
  vector<Cube> B;
  for(int f=0;f<256;f++){
   Cube b{}; b.bits=f;b.k=__builtin_popcount((unsigned)f);
   for(int a=1;a<8;a++){int w=0;for(int x=0;x<8;x++)if(f>>x&1)w+=parity(a&x)?-1:1;if(w)b.s|=1<<a;}
   for(int h=0;h<8;h++)for(int x=0;x<8;x++)if(f>>x&1)b.tr[h]|=1<<(x^h);
   B.push_back(b);
  }return B;
 }
 bool affine(Cube a){return a.k==0||a.k==8||(a.k==4&&__builtin_popcount((unsigned)a.s)==1);}
 // DP on exact possible neighbour sums. All neighbours are relaxed
 // to independent choices; this can only enlarge the feasible set.
 struct Stats {int before,after,u,aff0,aff,quarter,six,nonaff4;};
 Stats prune(int s,int h0){
  vector<Cube>B;for(auto a:cubes())if(!(a.s&~s))B.push_back(a);
  Stats r{};r.before=B.size();r.aff0=all_of(B.begin(),B.end(),affine);
  for(;;){
   vector<Cube>N;
   for(auto a:B){
    int need=32-4*a.k; unsigned long long sums=1;
    for(int h:{h0,1,2,4,3,5,6}){
     int sizes=0;
     for(auto b:B)if(!(a.bits&b.bits)&&!(a.bits&b.tr[h]))sizes|=1<<b.k;
     for(int j=0;j<2;j++){
      unsigned long long z=0;
      for(int k=0;k<=8;k++)if(sizes>>k&1)z|=sums<<k;
      sums=z&((1ULL<<(need+1))-1);
     }
    }
    if(sums>>need&1)N.push_back(a);
   }
   if(N.size()==B.size())break;
   B=N;
  }
  r.after=B.size();r.aff=all_of(B.begin(),B.end(),affine);
  for(auto a:B){r.u|=a.s;r.quarter|=(a.k==2);r.six|=(a.k==6);r.nonaff4|=(a.k==4&&!affine(a));}
  return r;
 }
 int main(){
  Stats cache[256][8]{};bool seen[256][8]{};
  for(V d:{V{32,16,4},V{32,16,8},V{32,16,16},V{32,8,8},V{16,16,8},V{16,16,16}}){
   long long count=0,aff0=0,aff=0,pruned=0,lost=0,excluded=0,quarter=0,six=0,nonaff4=0,pairLoss=0,pairExcluded=0;
   for(auto a:rows(d[0]))for(auto b:rows(d[1]))for(auto c:rows(d[2])){
    Rows C{a,b,c};if(!a[0]&&!b[0]&&!c[0])continue;
    if(!common(C,d))continue;int s=top(C);if(span_size(s)!=8)continue;
    int d0=gcd(gcd(gcd(n,a[0]),b[0]),c[0]),h0=0;
    if(d0<m)for(int i=0;i<3;i++)h0|=((C[i][0]/d0)%2)<<i;
    if(!seen[s][h0]){cache[s][h0]=prune(s,h0);seen[s][h0]=true;}
    auto p=cache[s][h0];count++;aff0+=p.aff0;aff+=p.aff;
    pruned+=p.before>p.after;lost+=p.u!=s;excluded+=span_size(p.u)!=8;
    quarter+=p.quarter;six+=p.six;nonaff4+=p.nonaff4;
    if(p.aff){int s2=top(C,true);pairLoss+=(s2!=s);pairExcluded+=(span_size(s2)!=8);}
   }
   cout<<d[0]<<','<<d[1]<<','<<d[2]<<": "<<count<<' '<<aff0<<' '<<aff<<' '<<pruned<<' '<<lost<<' '<<excluded<<' '<<quarter<<' '<<six<<' '<<nonaff4<<' '<<pairLoss<<' '<<pairExcluded<<'\n';
  }
 }
