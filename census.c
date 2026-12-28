#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int Kglob;
static int edge_i[45], edge_j[45], edge_idx[10][10];
static uint16_t *idtab[9];
static uint32_t *reps[9];
static int ntypes[9];
static int offsets[9];

static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

// build type-id table for k vertices by orbit marking
static void build_table(int k){
  int m=k*(k-1)/2;
  int ei[28],ej[28],eidx[8][8],t=0;
  for(int i=0;i<k;i++)for(int j=i+1;j<k;j++){ei[t]=i;ej[t]=j;eidx[i][j]=eidx[j][i]=t;t++;}
  // permutations
  int perm[40320][8]; int np=0;
  int p[8]; for(int i=0;i<k;i++)p[i]=i;
  // iterative Heap
  // generate via recursion
  // simple: use next_permutation
  while(1){
    for(int i=0;i<k;i++)perm[np][i]=p[i]; np++;
    int i=k-2; while(i>=0&&p[i]>p[i+1])i--;
    if(i<0)break;
    int j=k-1; while(p[j]<p[i])j--;
    int tmp=p[i];p[i]=p[j];p[j]=tmp;
    for(int a=i+1,b=k-1;a<b;a++,b--){tmp=p[a];p[a]=p[b];p[b]=tmp;}
  }
  int nchunk=(m+6)/7; if(nchunk==0)nchunk=1;
  // trans[np][nchunk][128]
  uint32_t *trans=malloc((size_t)np*nchunk*128*4);
  for(int pi=0;pi<np;pi++){
    int dest[28];
    for(int e=0;e<m;e++){int a=perm[pi][ei[e]],b=perm[pi][ej[e]]; dest[e]=eidx[a][b];}
    for(int c=0;c<nchunk;c++)for(int v=0;v<128;v++){
      uint32_t out=0;
      for(int b=0;b<7;b++){int e=c*7+b; if(e<m&&(v>>b&1)) out|=1u<<dest[e];}
      trans[((size_t)pi*nchunk+c)*128+v]=out;
    }
  }
  size_t N=1ull<<m;
  idtab[k]=malloc(N*2);
  memset(idtab[k],0xFF,N*2);
  reps[k]=malloc(20000*4);
  int nt=0;
  double t0=now();
  for(size_t mask=0;mask<N;mask++){
    if(idtab[k][mask]!=0xFFFF)continue;
    reps[k][nt]=(uint32_t)mask;
    for(int pi=0;pi<np;pi++){
      uint32_t out=0;
      const uint32_t *tr=trans+(size_t)pi*nchunk*128;
      for(int c=0;c<nchunk;c++) out|=tr[c*128+((mask>>(7*c))&127)];
      idtab[k][out]=(uint16_t)nt;
    }
    nt++;
  }
  ntypes[k]=nt;
  fprintf(stderr,"table k=%d types=%d time=%.2fs\n",k,nt,now()-t0);
  free(trans);
}

static int *cnt; static int *touched;
static long long eval_G(uint32_t G,int n,int *uniq_out){
  // adjacency
  int adj[8][8]={0}; int t=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ if(G>>t&1)adj[i][j]=adj[j][i]=1; t++; }
  int ntouch=0; long long copies=0;
  // edge index tables per r precomputed globally in main via edge_idx for max? use local
  for(int S=0;S<(1<<n);S++){
    int verts[8],r=0,pos[8];
    for(int i=0;i<n;i++)if(S>>i&1){pos[i]=r;verts[r++]=i;}
    // induced edges: bit position in r-vertex edge ordering
    int bits[28],eS=0;
    for(int a=0;a<r;a++)for(int b=a+1;b<r;b++)if(adj[verts[a]][verts[b]]){
      // edge index in r ordering
      int idx=0; for(int x=0;x<r;x++)for(int y=x+1;y<r;y++){ if(x==a&&y==b)goto found; idx++; } found:;
      bits[eS++]=idx;
    }
    uint32_t mask=0;
    long long total=1ll<<eS; copies+=total;
    for(long long i=0;i<total;i++){
      if(i>0){int b=__builtin_ctzll(i); mask^=1u<<bits[b];}
      int g=offsets[r]+idtab[r][mask];
      if(cnt[g]==0)touched[ntouch++]=g;
      cnt[g]++;
    }
  }
  int uniq=0;
  for(int i=0;i<ntouch;i++){ if(cnt[touched[i]]==1)uniq++; cnt[touched[i]]=0; }
  *uniq_out=uniq;
  return copies;
}

int main(int argc,char**argv){
  int nmax=argc>1?atoi(argv[1]):7;
  int sample=argc>2?atoi(argv[2]):0; // if >0, only every sample-th rep for n=nmax timing
  for(int k=0;k<=nmax;k++)build_table(k);
  int off=0; for(int k=0;k<=8;k++){offsets[k]=off; if(k<=nmax)off+=ntypes[k];}
  cnt=calloc(off,4); touched=malloc(off*4);
  for(int n=1;n<=nmax;n++){
    double t0=now(); int best=-1,best2=-1; long long totcopies=0;
    int hist[20000]={0}; static int uvals[20000];
    uint64_t hash=1469598103934665603ull;
    int step=(n==nmax&&sample>0)?sample:1;
    int evaluated=0;
    for(int i=0;i<ntypes[n];i+=step){
      int u; long long c=eval_G(reps[n][i],n,&u); totcopies+=c; evaluated++;
      hist[u]++; uvals[i]=u; if(u>best){best2=best;best=u;}else if(u>best2&&u<best)best2=u;
      hash^=(uint64_t)(u+1000*i); hash*=1099511628211ull;
      if(n==8&&evaluated%1000==0)fprintf(stderr,"n=8 %d/%d best=%d copies=%lld time=%.1f\n",evaluated,ntypes[n],best,totcopies,now()-t0);
    }
    printf("n=%d types=%d evaluated=%d f%s=%d copies=%lld time=%.2f hash=%llu\n",n,ntypes[n],evaluated,step>1?"(sample best)":"",best,totcopies,now()-t0,(unsigned long long)hash);
    printf(" second=%d\n argmax reps:",best2);
    for(int i=0;i<ntypes[n];i+=step){int u=uvals[i]; if(u==best)printf(" %u(e=%d)",reps[n][i],__builtin_popcount(reps[n][i]));}
    printf("\n hist top:");
    for(int u=best;u>=0&&u>best-8;u--)printf(" %d:%d",u,hist[u]);
    printf("\n"); fflush(stdout);
  }
  return 0;
}
