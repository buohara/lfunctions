// sums2: as sums.cpp, with the hops read from the command line: usage ./sums2 L nprimes start nh a1 b1 w0_1 w1_1 ... ; hop (a,b) is the step INTO layer 2 (a+b = -1 mod 3), weight w0 + w1 w; into layer 1 the step is -(a,b) with the same weight.
// Power series of the protected zero mode of D on the momenta Z[w], modulo a prime P = 1 mod 3.
// (X - t B) psi = 0, psi(0) = 1 at order 0.  usage: ./sums L nprimes > out ; prints for each P: V_n, N_n (n = 0..L, in t^2), h_n (n = 0..2L)
// and s_n^+- : psi on layer 1 at the two points of 3-fold symmetry. Cost about L^4 for each prime.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <map>
#include <array>
using namespace std; typedef uint64_t u; typedef unsigned __int128 U;
static u P; static inline u mul(u a,u b){return (U)a*b%P;} static inline u add(u a,u b){u c=a+b;return c>=P?c-P:c;}
u pw(u a,u e){u r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
bool prime(u n){P=n;u d=n-1;int s=0;while(!(d&1))d>>=1,s++;for(u a:{2,3,5,7,11,13,17,19,23,29,31,37}){u x=pw(a,d);if(x==1||x==n-1)continue;int i=1;for(;i<s;i++){x=mul(x,x);if(x==n-1)break;}if(i>=s)return false;}return true;}
int main(int c,char**v){int L=atoi(v[1]),np=atoi(v[2]);u start=c>3?strtoull(v[3],0,10):(1ULL<<61);
 // sites within graph distance L (dist from 0), BFS
 map<pair<int,int>,int> id; vector<pair<int,int>> S; vector<int> D; int nh=atoi(v[4]); vector<array<int,2>> st(nh); vector<array<long,2>> wt(nh); for(int j=0;j<nh;j++){st[j]={-atoi(v[5+4*j]),-atoi(v[6+4*j])};wt[j]={atol(v[7+4*j]),atol(v[8+4*j])};}
 id[{0,0}]=0;S.push_back({0,0});D.push_back(0);
 for(size_t i=0;i<S.size();i++){if(D[i]==L)continue;int sg=D[i]%2?1:-1;for(auto&q:st){pair<int,int>k(S[i].first+sg*q[0],S[i].second+sg*q[1]);if(!id.count(k)){id[k]=S.size();S.push_back(k);D.push_back(D[i]+1);}}}
 int M=S.size(); vector<int> nb(nh*M,-1); // nb[3i+j]: site from which a hop of type j arrives at i
 for(int i=0;i<M;i++){int sg=D[i]%2?1:-1;/* arriving at layer 2 (odd) by -w^j: from s + w^j ; layer 1 by +w^j: from s - w^j */ for(int j=0;j<nh;j++){auto it=id.find({S[i].first+sg*st[j][0],S[i].second+sg*st[j][1]});if(it!=id.end())nb[nh*i+j]=it->second;}}
 u n=start; n-=n%3; n+=1; if(!(n&1)) n+=3; int T=2*L+1;
 for(int k=0;k<np;k++,n+=6){while(!prime(n))n+=6;P=n;u g=2,w;while((w=pw(g,(P-1)/3))==1)g++;u w2=mul(w,w);
  auto val=[&](long a,long b){u A=a<0?P-(u)(-a)%P:a%P,B=b<0?P-(u)(-b)%P:b%P;return add(A,mul(B,w));}; vector<u> W(nh); for(int j=0;j<nh;j++)W[j]=val(wt[j][0],wt[j][1]); u W3[3]={1,w,w2};
  vector<u> inv(M,0); for(int i=1;i<M;i++)inv[i]=pw(val(S[i].first,S[i].second),P-2);
  vector<u> ps((size_t)M*T,0); ps[0]=1;
  // psi_n(s) = (1/s) sum_j w^j psi_{n-1}(from), s != 0; only sites with D <= 2L - n matter
  for(int m=1;m<T;m++)for(int i=1;i<M;i++){if(D[i]>m||D[i]+m>2*L||((D[i]^m)&1))continue;u r=0;for(int j=0;j<nh;j++){int q=nb[nh*i+j];if(q>=0)r=add(r,mul(W[j],ps[(size_t)q*T+m-1]));}ps[(size_t)i*T+m]=mul(r,inv[i]);}
  vector<u> V(L+1,0),N(L+1,0),h(L+1,0),sp(L+1,0),sm(L+1,0);
  for(int i=0;i<M;i++){int d=D[i];u*p=&ps[(size_t)i*T];long nn=(long)S[i].first*S[i].first-(long)S[i].first*S[i].second+(long)S[i].second*S[i].second;
   int a=S[i].first,b=S[i].second;
   for(int m=d;m<=L;m+=2){h[m]=add(h[m],p[m]);}
   for(int m=2*d;m<=2*L;m+=2){U acc=0;u r=0;for(int x=d;x<=m-d;x+=2)r=add(r,mul(p[x],p[m-x]));V[m/2]=add(V[m/2],r);N[m/2]=add(N[m/2],mul(r,nn));}
   if(d%2==0){/* character of P=sqrt(-3)Z[w] trivial on 3Z[w]: s = sqrt(-3)(x+yw); value w^(x+y) */ // (1-w)(x+yw): a = x + y, b = -x + 2y  => y=(a+b)/3, x=a-y
     int y=(a+b)/3,x=a-y;int e=((x+y)%3+3)%3;for(int m=d;m<=L;m+=2){sp[m]=add(sp[m],mul(W3[e],p[m]));sm[m]=add(sm[m],mul(W3[(3-e)%3],p[m]));}}
  }
  printf("P %llu\n",(unsigned long long)P);auto out=[&](const char*nm,vector<u>&z){printf("%s",nm);for(u q:z)printf(" %llu",(unsigned long long)q);printf("\n");};
  out("V",V);out("N",N);out("h",h);out("sp",sp);out("sm",sm);fflush(stdout);}
}
