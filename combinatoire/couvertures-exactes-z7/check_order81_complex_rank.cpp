// Exact half-graph test for complex parity phases of order dividing 8.
// g++ -O3 -std=c++17 check_order81_complex_rank.cpp -o check && ./check
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <cassert>
#include <set>
using U=__uint128_t; using V=std::array<int,4>;using R=std::array<int,4>;
int cnt(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int first(U x){return (uint64_t)x?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll((uint64_t)(x>>64));}
void root(R &x,int a){a&=7;x[a&3]+=(a&4)?-1:1;}
R mul(R a,R b){R x{};for(int i=0;i<4;i++)for(int j=0;j<4;j++)x[(i+j)&3]+=((i+j)&4?-1:1)*a[i]*b[j];return x;}
struct Test{
 int (&nb)[81][14];int c[81],path[81]{},dep[81]{},used[2]{},cc=0;std::vector<int>v[2],out;uint64_t n=0,n4=0,n8=0;std::set<unsigned> modes;
 Test(U r,int (&b)[81][14]):nb(b){std::fill(c,c+81,-1);U m=r;while(m){assert(cc<2);int p=first(m);U todo=U(1)<<p;m^=todo;c[p]=cc;while(todo){p=first(todo);todo&=todo-1;v[cc].push_back(p);for(int j=0;j<14;j++){int y=nb[p][j];if(r>>y&1)used[cc]|=1<<(j/2);if(!(m>>y&1))continue;m^=U(1)<<y;todo|=U(1)<<y;c[y]=cc;path[y]=path[p]^(1<<(j/2));dep[y]=dep[p]^1;}}cc++;}for(int p=0;p<81;p++)if(c[p]<0)out.push_back(p);}
 void scan(int support,int mask,int k,int *z){if(k<7){for(int a=0;a<8;a+=(mask>>k&1)?4:1){z[k]=a;scan(support,mask,k+1,z);}return;}int w=0,o=2;R t{4,0,0,0};for(int i=0;i<7;i++){if(z[i]==4)w|=1<<i;if(z[i]&1)o=8;else if((z[i]&3)&&o==2)o=4;root(t,z[i]);root(t,-z[i]);}if(o==2&&w==0)return;for(int x:t)if(x%3)return;
 int s[81]{};for(int h=0;h<cc;h++)if(support>>h&1){for(int p:v[h])s[p]=(__builtin_parity((unsigned)(path[p]&w))^dep[p])?-1:1;for(int p:v[h])for(int j=0;j<14;j++){int y=nb[p][j];if(c[y]==h&&s[y]!=((w>>(j/2)&1)?1:-1)*s[p])return;}}
 n++;R x0{},y0{};bool seen=false;for(int d:{1,3,5,7})for(int p:out){R x{},y{};for(int j=0;j<14;j++){int q=nb[p][j];if(!s[q])continue;root(c[q]==0?x:y,(j%2?-1:1)*d*z[j/2]+(s[q]<0?4:0));}if(x==R{}&&y==R{})continue;if(support!=3||x==R{}||y==R{})return;if(!seen){x0=x;y0=y;seen=true;}else if(mul(x,y0)!=mul(y,x0))return;}
 if(o==4)n4++;else if(o==8)n8++;unsigned a=0;for(int i=0;i<7;i++)a|=unsigned(z[i])<<(3*i);modes.insert(a);
 }
};
void run(std::vector<U> &basis,int (&nb)[81][14],int (&tr)[81][81],int expected){U adj[81]{};for(int p=0;p<81;p++){for(int y:nb[p])adj[p]|=U(1)<<y;assert(cnt(adj[p])==14&&!(adj[p]>>p&1));}U r=0;uint64_t deg=0,orb=0,n=0,n4=0,n8=0,g4=0,g8=0;std::array<uint64_t,22> hist{};for(uint64_t k=1;k<(1ULL<<basis.size());k++){r^=basis[__builtin_ctzll(k)];if(cnt(r)>36)continue;U m=r;bool ok=true;while(m){int p=first(m);m&=m-1;if(cnt(adj[p]&r)!=4){ok=false;break;}}if(!ok)continue;deg++;for(int t=1;t<81&&ok;t++){m=r;U q=0;while(m){int p=first(m);m&=m-1;q|=U(1)<<tr[t][p];}if(q<r)ok=false;}if(!ok)continue;orb++;Test T(r,nb);for(int h=1;h<(1<<T.cc);h++){int mask=0,z[7];for(int j=0;j<T.cc;j++)if(h>>j&1)mask|=T.used[j];T.scan(h,mask,0,z);}n+=T.n;n4+=T.n4;n8+=T.n8;g4+=T.n4>0;g8+=T.n8>0;
 std::set<unsigned> group{0};auto plus=[](unsigned a,unsigned b){unsigned c=0;for(int i=0;i<7;i++)c|=(((a>>(3*i))+(b>>(3*i)))&7)<<(3*i);return c;};for(unsigned a:T.modes){std::vector<unsigned> old(group.begin(),group.end());unsigned b=a;while(b){for(unsigned c:old)group.insert(plus(c,b));b=plus(b,a);}}size_t sz=group.size();assert((sz&(sz-1))==0);unsigned missing=127;for(unsigned a:group)for(int i=0;i<7;i++)if((a>>(3*i))&7)missing&=~(1u<<i);assert(sz==1||(sz==8&&T.n8>0)||missing);hist[__builtin_ctzll(sz)]++;if(sz>8){printf("LARGE %zu modes %zu mask %llu,%llu\n",sz,T.modes.size(),(unsigned long long)r,(unsigned long long)(r>>64));for(unsigned a:T.modes){for(int i=0;i<7;i++)printf("%u",(a>>(3*i))&7);printf(" ");}puts("");}}assert(deg==expected);printf("dim %zu graphs %llu orbits %llu tested %llu survivors4 %llu survivors8 %llu graphs4 %llu graphs8 %llu\n",basis.size(),(unsigned long long)deg,(unsigned long long)orb,(unsigned long long)n,(unsigned long long)n4,(unsigned long long)n8,(unsigned long long)g4,(unsigned long long)g8);printf("group histogram:");for(int i=0;i<22;i++)if(hist[i])printf(" %d:%llu",1<<i,(unsigned long long)hist[i]);puts("");fflush(stdout);}
// Same five elementary and nine thin representatives as check_order81_sign_rank.cpp.
void geometry(bool thin,int h,int y,int z){std::vector<V> v,d;V mod=thin?V{9,3,3,1}:V{3,3,3,3};auto id=[&](V a){int t=0;for(int i=0;i<4;i++)t=t*mod[i]+a[i];return t;};auto add=[&](V a,V b,int s){for(int i=0;i<4;i++)a[i]=(a[i]+s*b[i]+mod[i])%mod[i];return a;};auto phase=[&](V a,V b){int t=0;for(int i=0;i<4;i++)t+=a[i]*b[i]*(9/mod[i]);return t%9;};for(int p=0;p<81;p++){V a{};int t=p;for(int i=3;i>=0;i--){a[i]=t%mod[i];t/=mod[i];}v.push_back(a);if(!thin)for(int i=0;i<4;i++)if(a[i]){if(a[i]==1)d.push_back(a);break;}}
 int reps[5][7]={{0,1,2,4,5,13,14},{0,1,2,4,5,13,16},{0,1,2,4,5,13,25},{0,1,2,4,13,22,36},{0,1,4,8,13,17,24}};V a[7]={{3,1,0,0},{3,0,1,0},{3,1,1,0},{3,1,2,0},{1,0,0,0},{4,0,0,0},{7,y,z,0}};if(!thin)for(int i=0;i<7;i++)a[i]=d[reps[h][i]];
 int nb[81][14],tr[81][81];for(int p=0;p<81;p++){for(int i=0;i<7;i++){nb[p][2*i]=id(add(v[p],a[i],1));nb[p][2*i+1]=id(add(v[p],a[i],-1));}for(int t=0;t<81;t++)tr[t][p]=id(add(v[p],v[t],1));}
 bool seen[81]{};std::vector<U> basis;for(V b:v){if(seen[id(b)])continue;int c[9]={4};for(V g:a){int j=phase(b,g);c[j]++;c[(9-j)%9]++;}bool zero=true;for(int j=0;j<3;j++)zero&=c[j]==c[j+3]&&c[j]==c[j+6];if(!zero)continue;for(int s:{1,2,4,5,7,8}){V k=b;for(int j=0;j<4;j++)k[j]=k[j]*s%mod[j];seen[id(k)]=true;}int step=(thin&&b[0]%3)?3:1,m=3*step;for(int t=0;t<step;t++)for(int j=1;j<=2;j++){U q=0;for(int p=0;p<81;p++){int l=phase(b,v[p])/(9/m);if(l==t||l==t+j*step)q|=U(1)<<p;}basis.push_back(q);}}
 int e[]={621,252,783,31356,162};if(thin){printf("thin %d,%d: ",y,z);run(basis,nb,tr,y==0?(z==0?31356:6291):180);}else{printf("elementary %d: ",h+1);run(basis,nb,tr,e[h]);}}
int main(){for(int h=0;h<5;h++)geometry(false,h,0,0);for(int y=0;y<3;y++)for(int z=0;z<3;z++)geometry(true,0,y,z);}
