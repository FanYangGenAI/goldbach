#include <bits/stdc++.h>
#include <omp.h>
#include <immintrin.h>
using namespace std; using U=uint64_t; using I=__int128_t;
string fmt(I x){if(!x)return "0";string s;while(x){s+=char('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
struct Stat{I md=0,dd=0; U count=0,miss=0,maxd=0,maxm=0;};
int main(int argc,char**argv){
 U N=argc>1?stoull(argv[1]):100000000, M=N/2, cap=100000;
 U maxprime=M+cap+128, K=maxprime/6+1, W=(K+63)/64, pad=cap/6/64+4;
 vector<U> a(W+2*pad),b(W+2*pad); U *A=a.data()+pad,*B=b.data()+pad;
 int root=sqrt((long double)maxprime)+1;vector<bool> sp(root+1,true);sp[0]=sp[1]=false;vector<int> small;
 for(int p=2;p<=root;p++)if(sp[p]){if(p>=5)small.push_back(p);if(1LL*p*p<=root)for(int j=p*p;j<=root;j+=p)sp[j]=false;}
 double begin=omp_get_wtime();
 #pragma omp parallel for schedule(dynamic,1)
 for(U w0=0;w0<W;w0+=16384){U w1=min(W,w0+16384),lo=w0*64,hi=w1*64;fill(A+w0,A+w1,~U(0));fill(B+w0,B+w1,~U(0));
  for(U p:small){for(U z:{1ULL,5ULL}){U res=p*z%6;U* v=res==1?A:B;U low=max(p*p,6*lo+res);U k=(low+p-1)/p;k+=(z+6-k%6)%6;U j=p*k/6;for(;j<hi;j+=p)v[j/64]&=~(U(1)<<(j%64));}}
 }
 A[0]&=~U(1);
 auto isp=[&](U n){if(n==2||n==3)return true;if(n<5||n>maxprime)return false;U r=n%6;if(r!=1&&r!=5)return false;return bool(((r==1?A:B)[n/6/64]>>(n/6%64))&1);};
 cerr<<"sieve_seconds "<<omp_get_wtime()-begin<<"\n";
 auto get=[](const U* v,int64_t j)->U{int64_t w=j>>6;int s=j&63;return s?(v[w]>>s)|(v[w+1]<<(64-s)):v[w];};


 const int ss[6][2]={{1,5},{0,-1},{3,-1},{2,4},{3,-1},{0,-1}};
 U startN=argc>2?stoull(argv[2]):9000000000ULL;
 U lo=startN/2,hi=M; vector<uint32_t> weights;
 vector<U> smallT(100001); for(U m=2;m<=min(M,U(100000));m++){bool ok=false;for(U d=0;d<=m-2;d++)if(isp(m-d)&&isp(m+d)){smallT[m]=d?(m-d+1)/2:0;ok=true;break;}if(!ok)abort();}
 ofstream f(argc>3?argv[3]:"phase.bin",ios::binary);
 U expected=hi-lo+1;
 for(int depth=0;expected;depth++){
  U nl=2,nh=hi/2;
  const int K=1155*1155; int nt=omp_get_max_threads(); vector<vector<U>> bins(nt,vector<U>(K));
  U active=0,terminal=0,forward=0,miss=0;
  #pragma omp parallel for schedule(dynamic,256) reduction(+:active,terminal,forward,miss)
  for(U w=lo/384;w<=hi/384;w++){
   auto &bin=bins[omp_get_thread_num()];
   for(int r=0;r<6;r++){
    U base=w*384+r;if(base>hi)continue;
    U last=min(U(63),(hi-base)/6),firstbit=base>=lo?0:(lo-base+5)/6;if(firstbit>last)continue;
    U live=0;
    if(depth==0)live=(~U(0)<<firstbit)&(last==63?~U(0):((1ULL<<(last+1))-1));
    else for(U b=firstbit;b<=last;b++)if(weights[base+6*b-lo])live|=1ULL<<b;
    auto add=[&](U m,U child){U cnt=depth?weights[m-lo]:1;active+=cnt;if(!child){terminal+=cnt;return;}if(child<nl||child>nh)abort();forward+=cnt;bin[(m%1155)*1155+child%1155]+=cnt;

    };
    if(base<=100000){while(live){int b=__builtin_ctzll(live);U m=base+6*b;if(m>100000)break;live&=live-1;add(m,smallT[m]);}}
    U j=w*64;
    for(int t=0;live&&6*t<=int(cap);t++)for(int z=0;z<2&&live;z++){
     int s=ss[r][z];if(s<0)continue;int d=6*t+s;if(d>int(cap))continue;
     int pl=r-s,ql=r+s,pc=pl<0?-1:0,qc=ql>=6?1:0,pr=(pl+6)%6,qr=ql%6;
     U hit=live&get(pr==1?A:B,int64_t(j)-t+pc)&get(qr==1?A:B,int64_t(j)+t+qc);live^=hit;
     while(hit){int b=__builtin_ctzll(hit);U m=base+6*b;add(m,d?(m-d+1)/2:0);hit&=hit-1;}
    }
    while(live){U m=base+6*__builtin_ctzll(live);miss+=depth?weights[m-lo]:1;live&=live-1;}
   }
  }
  if(miss||active!=expected||active!=terminal+forward)abort();
  vector<U> sum(K);for(auto &v:bins)for(int i=0;i<K;i++)sum[i]+=v[i];
  if(accumulate(sum.begin(),sum.end(),U(0))!=forward)abort();
  f.write((char*)sum.data(),K*sizeof(U));
  cerr<<"depth="<<depth<<" active="<<active<<" terminal="<<terminal<<" forward="<<forward<<" elapsed="<<omp_get_wtime()-begin<<endl;
  break;
 }
}
