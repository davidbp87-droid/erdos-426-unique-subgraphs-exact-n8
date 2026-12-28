// Lower-bound invariant: sorted multiset of (degree, triangle-count) pairs.
// Isomorphic graphs have the same key, so a singleton key class among spanning
// copies is a unique spanning type. Usage: ./invariant n e seed [mask]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
#define HSIZE (1<<22)
static uint64_t *hkeys; static unsigned char *hcnt; static int *hused; static int nhused;
// key: pack sorted (deg,tri) pairs: deg<=8 (4 bits), tri<=28 (5 bits) => 9 bits/pair *9=81 bits -> use __int128 key in two uint64
static uint64_t *hkeys2;
static void hadd(uint64_t k1,uint64_t k2){
 uint64_t h=(k1*1099511628211ull)^(k2+0x9e3779b97f4a7c15ull); int idx=h&(HSIZE-1);
 while(1){
   if(hcnt[idx]==0){hkeys[idx]=k1;hkeys2[idx]=k2;hcnt[idx]=1;hused[nhused++]=idx;return;}
   if(hkeys[idx]==k1&&hkeys2[idx]==k2){if(hcnt[idx]<2)hcnt[idx]++;return;}
   idx=(idx+1)&(HSIZE-1);
 }
}
int main(int argc,char**argv){
 hkeys=malloc((size_t)HSIZE*8);hkeys2=malloc((size_t)HSIZE*8);hcnt=calloc(HSIZE,1);hused=malloc(HSIZE*4);
 int n=argc>1?atoi(argv[1]):9; int e=argc>2?atoi(argv[2]):23; int seed=argc>3?atoi(argv[3]):1;
 uint64_t G;
 if(argc>4){G=strtoull(argv[4],0,10);}
 else{
   uint64_t rng=seed*0x9e3779b97f4a7c15ull+12345;int m=n*(n-1)/2;int perm[45];for(int i=0;i<m;i++)perm[i]=i;
   for(int i=m-1;i>0;i--){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;int j=rng%(i+1);int tmp=perm[i];perm[i]=perm[j];perm[j]=tmp;}
   G=0;for(int i=0;i<e;i++)G|=1ull<<perm[i];
 }
 printf("n=%d G=%llu e=%d\n",n,(unsigned long long)G,__builtin_popcountll(G));
 int ei[45],ej[45],t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ei[t]=i;ej[t]=j;t++;}
 int bits[45],nb=0;for(int i=0;i<t;i++)if(G>>i&1)bits[nb++]=i;
 int adj[10]={0},deg[10]={0},tri[10]={0};
 double t0=now(); long long total=1ll<<nb;
 for(long long i=0;i<total;i++){
   if(i>0){
     int b=bits[__builtin_ctzll(i)];int u=ei[b],v=ej[b];
     int common=adj[u]&adj[v];int c=__builtin_popcount(common);
     if(adj[u]>>v&1){ // remove
       adj[u]&=~(1<<v);adj[v]&=~(1<<u);deg[u]--;deg[v]--;tri[u]-=c;tri[v]-=c;
       while(common){int w=__builtin_ctz(common);common&=common-1;tri[w]--;}
     }else{
       adj[u]|=1<<v;adj[v]|=1<<u;deg[u]++;deg[v]++;tri[u]+=c;tri[v]+=c;
       while(common){int w=__builtin_ctz(common);common&=common-1;tri[w]++;}
     }
   }
   int pair[10];for(int v=0;v<n;v++)pair[v]=deg[v]*64+tri[v];
   for(int a=1;a<n;a++){int x=pair[a],b=a-1;while(b>=0&&pair[b]>x){pair[b+1]=pair[b];b--;}pair[b+1]=x;}
   uint64_t k1=0,k2=0;
   for(int v=0;v<n;v++){ if(v<6)k1|= (uint64_t)pair[v]<<(10*v); else k2|=(uint64_t)pair[v]<<(10*(v-6)); }
   hadd(k1,k2);
 }
 int singleton=0;for(int i=0;i<nhused;i++)if(hcnt[hused[i]]==1)singleton++;
 printf("spanning copies=%lld classes=%d singleton=%d time=%.2f\n",total,nhused,singleton,now()-t0);
 return 0;
}
