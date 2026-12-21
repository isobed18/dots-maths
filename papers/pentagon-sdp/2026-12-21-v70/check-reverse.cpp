#include <array>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <algorithm>
#include <limits>
#include <vector>
using namespace std;using I=int64_t;using K=__int128_t;
constexpr I X=1LL<<46;
I floorq(K p,K q){assert(q>0); K z=p/q; if(p%q<0)--z;assert(z>-((K)1<<62)&&z<((K)1<<62));return z;}
struct J {I l,h; static J integer(I x){return {X*x,X*x};}};
J operator+(J a,J b){return {a.l+b.l,a.h+b.h};}
J operator-(J a,J b){return {a.l-b.h,a.h-b.l};}
J operator-(J a){return {-a.h,-a.l};}
J operator*(J a,J b){K p[]={(K)a.l*b.l,(K)a.h*b.l,(K)a.l*b.h,(K)a.h*b.h};return{floorq(*min_element(p,p+4),X),-floorq(-*max_element(p,p+4),X)};}
J operator/(J a,J b){assert(b.l>0); return a*J{floorq((K)X*X,b.h),-floorq(-(K)X*X,b.l)};}
using M=array<array<J,7>,7>;
using Box=array<J,8>;
constexpr array<int,4>B{0,1,5,6},D{2,3,5,6};
constexpr array<int,7>S{1,1,-1,-1,1,-1,-1};
constexpr array<pair<int,int>,8>E{{{0,2},{0,3},{1,2},{1,3},{2,4},{3,4},{4,5},{4,6}}};
const auto z=J::integer(0),one=J::integer(1),two=J::integer(2);const J half{X/2,X/2};
const I cap=-floorq(-(K)293*X,500);const J a{cap,cap};
M pos_inv(array<I,8>w){
 M P{},Q{};for(int i=0;i<7;i++){P[i][i]=two;Q[i][i]=one;}
 for(int t=0;t<8;t++){auto [i,j]=E[t];P[i][j]=P[j][i]={-w[t],-w[t]};}
 for(int i=0;i<7;i++){
   J inv=one/P[i][i];
   for(int j=0;j<7;j++){if(j>i)P[i][j]=P[i][j]*inv;Q[i][j]=Q[i][j]*inv;}
   for(int k=0;k<7;k++)if(k!=i){J fac=P[k][i];if(fac.l||fac.h){
     for(int j=i+1;j<7;j++)P[k][j]=P[k][j]-fac*P[i][j];
     for(int j=0;j<7;j++)Q[k][j]=Q[k][j]-fac*Q[i][j];
   }}
 }
 return Q;
}
enum state{miss,good,split};
pair<state,I> check(Box const& b){
 array<I,8>lo,hi;for(int i=0;i<8;i++){lo[i]=b[i].l;hi[i]=b[i].h;}
 auto L=pos_inv(lo),H=pos_inv(hi);M R{};
 array<J,7>q{};
 for(int i=0;i<7;i++){
   for(int j=0;j<7;j++){
     J v{max(I(0),L[i][j].l),H[i][j].h};assert(v.h>=v.l);
     R[i][j]=S[i]==S[j]?v:-v;q[i]=q[i]+R[i][j];
   }
   q[i].l=max(I(0),q[i].l);q[i].h=min(X/2,q[i].h);
 }
 auto sum=[&](array<int,4> inds){J w{};for(int i:inds)w=w+q[i];return w;};
 auto rb=a*sum(B)-one,rd=a*sum(D)-one;
 for(int s=0;s<5;s++){
   if(rb.h<0||rd.h<0) return {miss,0};
   for(auto j:q)if(j.l>j.h)return {miss,0};
   auto p=q;
   for(int i=0;i<7;i++){
     J r{};for(int j=0;j<8;j++){auto[k,l]=E[j];if(k==i)r=r+b[j]*p[l];if(l==i)r=r+b[j]*p[k];}
     auto t=(one-r)*half;q[i]={max(q[i].l,t.l),min(q[i].h,t.h)};
   }
   for(auto set:{B,D})for(int i:set){
     J t{};for(int j:set)if(i!=j)t=t+q[j];
     q[i].l=max(q[i].l,((one/a)-t).l);
   }
   rb=a*sum(B)-one;rd=a*sum(D)-one;
 }
 if(rb.h<0||rd.h<0)return {miss,0};for(auto j:q)if(j.l>j.h)return {miss,0};
 rb.l=max(I(0),rb.l);rd.l=max(I(0),rd.l);
 array<J,7>c{};for(int j:D)for(int i:B)c[j]=c[j]+a*R[i][j];
 I reserve=numeric_limits<I>::max();
 for(int i:D){
   J baseline{};I loss=0;
   for(int j:D){assert(R[i][j].l>=0);J d=q[i]*c[j]-rb*R[i][j];baseline=baseline+a*d;
      J debit=rd/q[j];loss=max(loss,(debit*J{0,max(I(0),d.h)}).h);}
   reserve=min(reserve,baseline.l-loss);
 }
 return {reserve>0?good:split,reserve};
}
int main(){
 Box a0;for(auto &q:a0)q={0,cap};vector<pair<Box,int>>st{{a0,0}};
 size_t n=0,m=0;I low=numeric_limits<I>::max();int depth=0;
 while(!st.empty()){
    auto [b,d]=st.back();st.pop_back();auto [kind,v]=check(b);
    if(kind==miss){++m;continue;}
    if(kind==good){if(++n%100000==0)cerr<<"working "<<n<<" "<<m<<" "<<d<<"\n";low=min(low,v);depth=max(depth,d);continue;}
    if(d>=52){cerr<<"unclosed "<<v<<" at "<<d<<"\n";return 2;}
    int j=0;for(int k=1;k<8;k++)if(b[k].h-b[k].l>b[j].h-b[j].l)j=k;
    I mid=(b[j].l+b[j].h)/2;Box c=b;c[j].l=mid;b[j].h=mid;
    st.push_back({b,d+1});st.push_back({c,d+1});
 }
 assert(n==429498 && m==1390 && depth==36 && low==545605);
 cout<<n<<" "<<m<<" "<<depth<<" "<<low<<" / "<<X<<"\n";
}
