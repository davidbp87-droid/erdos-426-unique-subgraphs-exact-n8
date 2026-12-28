// Independent second implementation: canonical forms by refinement+branching
// (canon2.h), counting copies by canonical form. Usage: ./verify2 n mask rmax
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include "canon2.h"
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
// count unique types among copies with r<=rmax (or r==n if spanning)
#define HSIZE (1<<21)
static uint64_t *hk; static unsigned char *hc; static int *hu; static int nhu;
static void hadd(uint64_t k){int idx=(k*1099511628211ull)&(HSIZE-1);while(1){if(hc[idx]==0){hk[idx]=k;hc[idx]=1;hu[nhu++]=idx;return;}if(hk[idx]==k){if(hc[idx]<2)hc[idx]++;return;}idx=(idx+1)&(HSIZE-1);}}
int main(int argc,char**argv){
 hk=malloc(HSIZE*8);hc=calloc(HSIZE,1);hu=malloc(HSIZE*4);
 int n=atoi(argv[1]); uint64_t G=strtoull(argv[2],0,10); int rmax=atoi(argv[3]);
 int ei[45],ej[45],t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ei[t]=i;ej[t]=j;t++;}
 int adj[10][10]={0};for(int i=0;i<t;i++)if(G>>i&1)adj[ei[i]][ej[i]]=adj[ej[i]][ei[i]]=1;
 double t0=now(); long long copies=0;
 int uniq_by_r[11]={0};
 for(int r=0;r<=rmax;r++){
   nhu=0; // reset counts of previous
   // note hc reset below after counting
   for(int S=0;S<(1<<n);S++)if(__builtin_popcount(S)==r){
     int verts[10],pos[10],rr=0;for(int i=0;i<n;i++)if(S>>i&1){pos[i]=rr;verts[rr++]=i;}
     int bits[45],nb=0;
     for(int a=0;a<r;a++)for(int b=a+1;b<r;b++)if(adj[verts[a]][verts[b]]){
       int idx=0;for(int x=0;x<r;x++)for(int y=x+1;y<r;y++){if(x==a&&y==b)goto f;idx++;}f:;bits[nb++]=idx;}
     uint64_t mask=0;long long total=1ll<<nb;copies+=total;
     for(long long i=0;i<total;i++){if(i>0)mask^=1ull<<bits[__builtin_ctzll(i)];
       hadd(canonical2(mask,r));}
   }
   int u=0;for(int i=0;i<nhu;i++){if(hc[hu[i]]==1)u++;hc[hu[i]]=0;}
   uniq_by_r[r]=u;printf("r=%d unique=%d classes=%d time=%.2f\n",r,u,nhu,now()-t0);fflush(stdout);
 }
 int tot=0;for(int r=0;r<=rmax;r++)tot+=uniq_by_r[r];
 printf("total unique r<=%d: %d copies=%lld time=%.2f\n",rmax,tot,copies,now()-t0);
 return 0;
}
