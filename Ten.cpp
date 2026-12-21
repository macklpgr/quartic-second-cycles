#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
// All 15 x 15 forbidden matching pairs are tested bitwise.
using Mask=bitset<225>;
using M=array<int,4>; // pair code i*8+j
using P=array<int,2>;
vector<M> match8,match6;
vector<vector<int>> rows;
int x(int p){return p/8;}
int y(int p){return p%8;}
void gen(vector<M>& ms,M m,int k,int mask){
 if(!mask){ms.push_back(m);return;}
 int i=__builtin_ctz(mask);mask^=1<<i;
 for(int j=i+1;j<8;j++)if((mask>>j)&1){
  m[k]=8*i+j;gen(ms,m,k+1,mask^(1<<j));
 }
}
bool cycle(M a,M b){
 int s=1;
 for(int step=0;step<8;step++) for(int i=0;i<4;i++)
 for(int p:{a[i],b[i]})if(s&((1<<x(p))|(1<<y(p))))s|=(1<<x(p))|(1<<y(p));
 return s==255;
}
void setup(){
 gen(match6,{},0,63);gen(match8,{},0,255);
 vector<bitset<105>> span(1);
 for(auto &a:match8){
  bitset<105> r; for(int i=0;i<105;i++)r[i]=cycle(a,match8[i]);
  if(find(span.begin(),span.end(),r)==span.end()){
   int n=span.size(); for(int i=0;i<n;i++) span.push_back(span[i]^r);
   if(span.size()>256){cerr<<"rank problem"<<endl;exit(1);}
  }
 }
 assert(span.size()==256);
 for(int i=1;i<256;i++){
  vector<int> r;
  for(int j=0;j<105;j++)if(span[i][j])r.push_back(j);
  rows.push_back(r);
 }
}
int w[10],p[3][8],cnt[3];
struct Choice{int i,j; Mask allowed;};
vector<Choice> choices(int c){
 vector<Choice> C;
 for(int i=0;i<6;i++) for(int j=i+1;j<6;j++){
  int a=p[c][i],b=p[c][j];if(a==b)continue;
  Mask m;
  for(int k=0;k<225;k++){
   auto &t=match6[c?k%15:k/15];
   m[k]=find(t.begin(),t.begin()+3,i*8+j)==t.begin()+3;
  }
  if(!C.empty()&&C.back().i==a&&C.back().j==b) C.back().allowed|=m;
  else C.push_back({a,b,m});
 }
 return C;
}
// Attach green edges in cyclic order subject to the degree requirements.
// The first nine edges form a tree iff all ten make a single cycle.
bool valid(P*edges,int z){
 int need[10]={2,2,2,2,2,2,2,2,2,2};
 for(int i=0;i<z;i++){
  int a=edges[i][0],b=edges[i][1];
  if(a==b||--need[a]<0||--need[b]<0)return false;
 }
 for(int bit=0;bit<=1;bit++){
  int prev=bit,n=z;
  for(int i=0;i<10;i++){
   prev=need[i]-prev;
   if(prev<0||prev>1)break;
   if(prev)edges[n++]={i,(i+1)%10};
   if(i==9&&prev==bit){
    assert(n==10);
    int sets[10]={0,1,2,3,4,5,6,7,8,9};
    for(int j=0;j<9;j++){
     int a=sets[edges[j][0]],b=sets[edges[j][1]];
     if(a==b)break;
     if(j==8)return true;
     for(int &q:sets)if(q==a)q=b;
    }
   }
  }
 }
 return false;
}
long long num,extra,bad;
vector<Choice>A,B;
// Return those pairs of forbidden matchings that admit no completion.
Mask fail(int x1,int y1,int x2=-1,int y2=-1){
 P e[14];e[0]={p[2][x1],p[2][y1]};
 if(x2!=-1)e[1]={p[2][x2],p[2][y2]};
 int t=(x2==-1?1:2);
 Mask m;m.set();
 for(auto &a:A){
  e[t]={a.i,a.j};
  for(auto &b:B){
   if((m&a.allowed&b.allowed).none())continue;
   e[t+1]={b.i,b.j};
   if(valid(e,t+2))m&=~(a.allowed&b.allowed);
   if(m.none())return m;
  }
 }
 return m;
}

// Three CC vertices give three internal connectors. The original four
// red excursions through C form a path between the remaining two ports.
// Test any order on the connectors. Each already has two forced edges.
bool original(){
 vector<int> middle,ends;
 for(int i=0;i<10;i++){
  if(w[i]==8)middle.push_back(i);
  else if(w[i]%3==2)ends.push_back(i);
 }
 if(middle.size()!=3||ends.size()!=2)return false;
 P e[16]={{ends[0],middle[0]},{middle[0],middle[1]},{middle[1],middle[2]},{middle[2],ends[1]}};
 Mask m;m.set();
 for(auto &a:A)for(auto &b:B){
  e[4]={a.i,a.j};e[5]={b.i,b.j};
  if(valid(e,6))m&=~(a.allowed&b.allowed);
 }
 return m.none();
}
void process(){
 // Reject adjacent AA or adjacent BB by the connector lemma.
 for(int i=0;i<10;i++)if((w[i]==0||w[i]==4)&&w[i]==w[(i+1)%10])return;
 // Keep one cyclic order per dihedral and A/B exchange orbit.

 for(int h=0;h<2;h++)for(int i=0;i<10;i++)for(int t:{1,-1}){
  for(int j=0;j<10;j++){
   int e=w[(i+t*j+10)%10],a=e/3,b=e%3;
   if(h){if(a!=2)a=1-a;if(b!=2)b=1-b;}
   e=3*min(a,b)+max(a,b);
   if(e<w[j])return;
   if(e>w[j])break;
  }
 }
 num++;
 A=choices(0);B=choices(1);
 // F for lone links, T for two-link sides, L for profile feasibility.
 Mask F[64],T[64][64],L[105];
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
  F[8*i+j]=fail(i,j);
  for(int k=i+1;k<8;k++)if(k!=j)
  for(int l=k+1;l<8;l++)if(l!=j)
    T[8*i+j][8*k+l]=fail(i,k,j,l)|fail(i,l,j,k);
 }
 for(int i=0;i<105;i++){
  auto [a,b,c,d]=match8[i];
  auto u=T[a][b]&T[c][d],v=T[a][c]&T[b][d],z=T[a][d]&T[b][c];
  L[i]=(u&v&z)|(F[a]&F[b]&F[c]&F[d])|
    (u&((F[a]&F[b])|(F[c]&F[d])))|
    (v&((F[a]&F[c])|(F[b]&F[d])))|
    (z&((F[a]&F[d])|(F[b]&F[c])));
 }
 for(auto &r:rows){
  Mask m;m.set();
  for(int i:r){m&=L[i];if(m.none())break;}
  if(m.any()){
   extra++;if(!original()){bad++;for(int t:w)cout<<t;cout<<endl;}
   break;
  }
 }

}
void run(int i){
 if(i==10){process();return;}
 for(int a=0;a<3;a++)for(int b=a;b<3;b++){
  if(cnt[a]>=(a==2?8:6)||(cnt[b]+(a==b))>=(b==2?8:6))continue;
  p[a][cnt[a]++]=i;p[b][cnt[b]++]=i;w[i]=3*a+b;
  run(i+1);
  --cnt[b];--cnt[a];
 }
}
int main(){setup();run(0);cout<<num<<" lists, "<<extra<<" needing original excursions, "<<bad<<" unresolved"<<endl;return bad!=0;}
