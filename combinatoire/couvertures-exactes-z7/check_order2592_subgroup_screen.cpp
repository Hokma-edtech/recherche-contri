#include <bits/stdc++.h>
using namespace std;
struct A {int v[4]{};};
struct Screen{vector<int> mod;int r,D;vector<A> elems,vals,chars;vector<int> ord,red;vector<vector<int>> phases;vector<array<int,8>> choices;long long all=0,safe=0,period=0,out[17]{},thin[17]{},singleton[17]{},triple[17]{};int w[7]; vector<unsigned> annih2,annih4;long long refined[17]{},refinedSingleton[17]{};
 A neg(A a){for(int i=0;i<r;i++)a.v[i]=(mod[i]-a.v[i])%mod[i];return a;}
 int code(A a){int n=0;for(int i=0;i<r;i++)n=n*mod[i]+a.v[i];return n;}
 void init(vector<int> m){mod=m;r=m.size();D=m[0];for(int n=0;n<32;n++){int z=n;A a;for(int i=r-1;i>=0;i--){a.v[i]=z%mod[i];z/=mod[i];}elems.push_back(a);if(n&&n<=code(neg(a))){vals.push_back(a);int o=1,b=0;for(int i=0;i<r;i++){o=lcm(o,mod[i]/gcd(mod[i],a.v[i]));b|=(a.v[i]%2)<<i;}ord.push_back(o);red.push_back(b);chars.push_back(a);}}
 for(auto c:chars){vector<int> p;for(auto a:vals){int t=0;for(int i=0;i<r;i++)t+=a.v[i]*c.v[i]*(D/mod[i]);t%=D;p.push_back(min(t,D-t));}phases.push_back(p);}
 auto annih=[&](A a){unsigned mask=0;for(int c=0;c<(int)chars.size();c++){int t=0;for(int i=0;i<r;i++)t+=a.v[i]*chars[c].v[i]*(D/mod[i]);if(t%D==0)mask|=1u<<c;}return mask;};
 for(int i=0;i<(int)vals.size();i++){if(ord[i]==2)annih2.push_back(annih(vals[i]));if(ord[i]==4)annih4.push_back(annih(vals[i]));}
 for(int i=0;i<(int)annih2.size();i++)for(int j=0;j<i;j++)annih4.push_back(annih2[i]&annih2[j]);
 sort(annih4.begin(),annih4.end());annih4.erase(unique(annih4.begin(),annih4.end()),annih4.end());
 }
 bool pairtest(int *cnt,int k,int t){int a[9];copy(cnt,cnt+D/2+1,a);a[k]--;a[0]-=t;if(a[0]<0)return false;for(int j=0;j<=D/2;j++){int b=D/2-j;if(j==b){if(a[j]%2)return false;}else if(a[j]!=a[b])return false;}return true;}
 void check(){int span=1;for(int i=0;i<7;i++){int old=span;for(int b=0;b<(1<<r);b++)if(old>>b&1)span|=1<<(b^red[w[i]]);}if(span!=(1<<(1<<r))-1)return;all++;int marks=0,d=1;bool hasthin=false,has4singleton=false,has4triple=false;
 unsigned support[7]{};for(int ci=0;ci<(int)phases.size();ci++){auto &p=phases[ci];int cnt[9]{};for(int i:w)cnt[p[i]]++;int local=0;for(int k=1;k<=D/2;k++)if(cnt[k]){int t=D/gcd(D,k);bool ok=t>=8?(cnt[0]==4&&cnt[k]==3):pairtest(cnt,k,t==4?4:2);if(ok){d=max(d,t);local|=1<<k;}}
 if(cnt[0]==4)for(int k=1;k<=D/2;k++)if(cnt[k]==3)hasthin=true;
 // For C4 x C2^r the nontrivial square sign is unique.
 if(D==4){if(cnt[1]==1)has4singleton=true;if(cnt[1]==3)has4triple=true;}
 for(int j=0;j<7;j++)if(local>>p[w[j]]&1){marks|=1<<j;support[j]|=1u<<ci;}
 }
 int un=7-__builtin_popcount((unsigned)marks);if(un>=3){safe++;return;}if(un==2){for(int j=0;j<7;j++)if(!(marks>>j&1)&&ord[w[j]]>2){period++;return;}}
 out[d]++;int newd=1;for(int j=0;j<7;j++)if(support[j]){int dj=d;for(auto a:annih2)if(!(a&support[j])){dj=2;break;}if(dj>4)for(auto a:annih4)if(!(a&support[j])){dj=4;break;}newd=max(newd,dj);}refined[newd]++;if(has4singleton)refinedSingleton[newd]++;if(hasthin)thin[d]++;if(has4singleton)singleton[d]++;if(has4triple)triple[d]++;
 }
 void rec(int pos,int lo,int run){if(pos==7){check();return;}for(int i=lo;i<(int)vals.size();i++){int n=(pos&&i==w[pos-1])?run+1:1;if(n>3)continue;w[pos]=i;rec(pos+1,i,n);}}
};int main(){for(auto m:vector<vector<int>>{{16,2},{8,4},{8,2,2},{4,4,2},{4,2,2,2}}){Screen s;s.init(m);s.rec(0,0,0);for(int v:m)cout<<v<<",";cout<<" classes "<<s.vals.size()<<" initial "<<s.all<<" safe "<<s.safe<<" period "<<s.period<<"\n";for(int d:{1,2,4,8,16})cout<<d<<" "<<s.out[d]<<" thin "<<s.thin[d]<<" singleton "<<s.singleton[d]<<" triple "<<s.triple[d]<<" refined "<<s.refined[d]<<" refSingleton "<<s.refinedSingleton[d]<<"\n";}}
