// Unified version of the four original scatter executables.
// Linux x86-64 GCC with BMI2 and OpenMP. See MEMO.md.
// ./scatter upper_even bins output.bin lower_column upper_column lower_even mode
// mode: linear, log2x, log10xy, slice. Output uint8 [xbin][ybin].
#include <bits/stdc++.h>
#include <omp.h>
#include <immintrin.h>
using namespace std; using U=uint64_t; using I=__int128_t;
int main(int argc,char**argv){
 if(argc!=8)abort();
 U N=stoull(argv[1]),M=N/2,cap=100000,BINS=stoull(argv[2]),width=(M+BINS)/BINS;
 U startN=stoull(argv[6]),startM=startN/2;string mode=argv[7];
 if(N%2||startN%2||startN<4||startN>=N||!BINS||stoull(argv[4])>stoull(argv[5])||stoull(argv[5])>BINS)abort();
 if(mode!="linear"&&mode!="log2x"&&mode!="log10xy"&&mode!="slice")abort();
 if((mode=="linear"||mode=="log2x")&&startN!=4)abort();
 U maxprime=M+cap+128,K=maxprime/6+1,W=(K+63)/64,pad=cap/6/64+4;
 vector<U>a(W+2*pad),b(W+2*pad);U*A=a.data()+pad,*B=b.data()+pad;
 int root=sqrt((long double)maxprime)+1;vector<bool>sp(root+1,true);sp[0]=sp[1]=false;vector<int>small;
 for(int p=2;p<=root;p++)if(sp[p]){if(p>=5)small.push_back(p);if(1LL*p*p<=root)for(int j=p*p;j<=root;j+=p)sp[j]=false;}
 double begin=omp_get_wtime();
 #pragma omp parallel for schedule(dynamic,1)
 for(U w0=0;w0<W;w0+=16384){U w1=min(W,w0+16384),lo=w0*64,hi=w1*64;fill(A+w0,A+w1,~U(0));fill(B+w0,B+w1,~U(0));
  for(U p:small)for(U z:{1ULL,5ULL}){U res=p*z%6;U*v=res==1?A:B;U low=max(p*p,6*lo+res);U k=(low+p-1)/p;k+=(z+6-k%6)%6;U j=p*k/6;for(;j<hi;j+=p)v[j/64]&=~(U(1)<<(j%64));}}
 A[0]&=~U(1);
 auto isp=[&](U n){if(n==2||n==3)return true;if(n<5||n>maxprime)return false;U r=n%6;if(r!=1&&r!=5)return false;return bool(((r==1?A:B)[n/6/64]>>(n/6%64))&1);};
 auto get=[](const U*v,int64_t j)->U{int64_t w=j>>6;int s=j&63;return s?(v[w]>>s)|(v[w+1]<<(64-s)):v[w];};
 struct Layer{
  U lo,hi,w0,nw;vector<U>v;
  Layer(U l,U h):lo(l),hi(h),w0(l/384),nw(h/384-w0+1),v(6*nw,0){}
  U&word(int r,U w){return v[r*nw+w-w0];}
  void put(U m){if(m<lo||m>hi)abort();word(m%6,m/384)|=1ULL<<(m/6%64);}
  void deposit(U m,U bits){if(!bits)return;int skip=__builtin_ctzll(bits);m+=6*skip;bits>>=skip;U w=m/384,shift=m/6%64;int r=m%6;
   if(w<w0||w>=w0+nw)abort();word(r,w)|=bits<<shift;
   if(shift>32&&(bits>>(64-shift))){if(w+1>=w0+nw)abort();word(r,w+1)|=bits>>(64-shift);}
  }
 };
 const int ss[6][2]={{1,5},{0,-1},{3,-1},{2,4},{3,-1},{0,-1}};
 vector<U>smallT(100001);for(U m=2;m<=min(M,U(100000));m++){bool ok=false;for(U d=0;d<=m-2;d++)if(isp(m-d)&&isp(m+d)){smallT[m]=d?(m-d+1)/2:0;ok=true;break;}if(!ok)abort();}
 vector<U>edges(BINS+1),yedges(BINS+1);
 for(U x=0;x<=BINS;x++){
  if(mode=="linear")edges[x]=min(M+1,x*width);
  if(mode=="slice")edges[x]=startM+U((I(M+1-startM)*x)/BINS);
  if(mode=="log2x")edges[x]=min(M+1,(U)ceill(exp2l(1+(log2l((long double)M)-1)*x/BINS)));
  if(mode=="log10xy"){
   edges[x]=min(M+1,(U)ceill(powl(10,log10l((long double)startM)+(log10l((long double)M)-log10l((long double)startM))*x/BINS)));
   yedges[x]=min(M+1,(U)ceill(powl(10,log10l(2.L)+(log10l((long double)M)-log10l(2.L))*x/BINS)));
  }
 }
 edges[0]=startM;edges[BINS]=M+1;yedges[0]=2;yedges[BINS]=M+1;
 auto ybin=[&](U m){return mode=="log10xy"?U(upper_bound(yedges.begin(),yedges.end(),m)-yedges.begin()-1):m/width;};
 vector<uint8_t>pixels(BINS*BINS,0);U roots=0,miss=0,maxdepth=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:roots,miss) reduction(max:maxdepth)
 for(U x=stoull(argv[4]);x<stoull(argv[5]);x++){
  U l=edges[x],h=edges[x+1]-1;if(l>h)continue;roots+=h-l+1;Layer cur(l,h);
  for(U w=cur.w0;w<cur.w0+cur.nw;w++)for(int r=0;r<6;r++){
   U base=w*384+r;if(base>h)continue;U last=min(U(63),(h-base)/6),first=base>=l?0:(l-base+5)/6;if(first>last)continue;
   cur.word(r,w)=(~U(0)<<first)&(last==63?~U(0):((1ULL<<(last+1))-1));
  }
  for(U depth=0;;depth++){
   U nl=cur.lo>cap+4?(cur.lo-cap)/2:2,nh=max(U(2),(cur.hi+1)/2);Layer nxt(nl,nh);bool any=false;
   for(U w=cur.w0;w<cur.w0+cur.nw;w++)for(int r=0;r<6;r++){
    U live=cur.word(r,w);if(!live)continue;U base=w*384+r;
    U minm=base+6*__builtin_ctzll(live),maxm=base+6*(63-__builtin_clzll(live)),y0=ybin(minm),y1=ybin(maxm);
    if(y1-y0<=1){pixels[x*BINS+y0]=pixels[x*BINS+y1]=1;}else{U tmp=live;while(tmp){pixels[x*BINS+ybin(base+6*__builtin_ctzll(tmp))]=1;tmp&=tmp-1;}}
    maxdepth=max(maxdepth,depth);
    if(minm<=100000){U tmp=live;while(tmp){int b=__builtin_ctzll(tmp);U m=base+6*b;if(m>100000)break;tmp&=tmp-1;live&=~(1ULL<<b);U child=smallT[m];if(child){nxt.put(child);any=true;}}}
    if(!live)continue;U j=w*64;
    for(int t=0;live&&6*t<=int(cap);t++)for(int z=0;z<2&&live;z++){
     int s=ss[r][z];if(s<0)continue;int d=6*t+s;if(d>int(cap))continue;
     int pl=r-s,ql=r+s,pc=pl<0?-1:0,qc=ql>=6?1:0,pr=(pl+6)%6,qr=ql%6;
     U hit=live&get(pr==1?A:B,int64_t(j)-t+pc)&get(qr==1?A:B,int64_t(j)+t+qc);if(!hit)continue;live^=hit;
     if(d){any=true;U even=_pext_u64(hit,0x5555555555555555ULL),odd=_pext_u64(hit,0xAAAAAAAAAAAAAAAAULL);U m=(base+1-d)/2;if(even)nxt.deposit(m,even);if(odd)nxt.deposit(m+3,odd);}
    }
    miss+=__builtin_popcountll(live);
   }
   if(!any)break;cur=move(nxt);
  }
 }
 cout<<"roots="<<roots<<" missing="<<miss<<" maxdepth="<<maxdepth<<" bins="<<BINS<<" width="<<width<<" elapsed="<<omp_get_wtime()-begin<<endl;
 if(miss)abort();ofstream f(argv[3],ios::binary);f.write((char*)pixels.data(),pixels.size());if(!f)abort();
}
