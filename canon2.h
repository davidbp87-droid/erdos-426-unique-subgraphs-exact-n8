#pragma once
#include <stdint.h>
#include <string.h>
static inline uint64_t splitmix64(uint64_t x){x+=0x9e3779b97f4a7c15ull;x=(x^(x>>30))*0xbf58476d1ce4e5b9ull;x=(x^(x>>27))*0x94d049bb133111ebull;return x^(x>>31);}
static uint64_t c2_best; static int c2_n;
// colors are ranks 0..nc-1; refine by hashing (own rank, multiset of neighbor ranks via sum of splitmix)
static void c2_refine(int adj[10],int color[10],int *ncells){
 int n=c2_n;
 for(int iter=0;iter<10;iter++){
   uint64_t key[10];
   for(int v=0;v<n;v++){
     uint64_t h=splitmix64(color[v]+0x100);
     int a=adj[v];
     while(a){int u=__builtin_ctz(a);a&=a-1;h+=splitmix64(color[u]+0x200);}
     // also non-neighbor multiset to distinguish complement-ish
     key[v]=h;
   }
   // rank by key, but keep within old color: key already includes own color hashed; collisions across colors possible but invariant.
   // To be safe include color in ordering: sort by (color,key)
   int order[10];for(int i=0;i<n;i++)order[i]=i;
   for(int i=1;i<n;i++){int v=order[i],j=i-1;
     while(j>=0&&(color[order[j]]>color[v]||(color[order[j]]==color[v]&&key[order[j]]>key[v]))){order[j+1]=order[j];j--;}
     order[j+1]=v;}
   int nc2[10],nc=0;
   for(int i=0;i<n;i++){int v=order[i];
     if(i>0){int u=order[i-1]; if(color[u]!=color[v]||key[u]!=key[v])nc++;}
     nc2[v]=nc;}
   nc++;
   memcpy(color,nc2,sizeof(int)*n);
   if(nc==*ncells){*ncells=nc;break;}
   *ncells=nc;
   if(nc==n)break;
 }
}
static void c2_branch(int adj[10],int color0[10],int ncells0){
 int n=c2_n;int color[10];memcpy(color,color0,sizeof(int)*n);int ncells=ncells0;
 c2_refine(adj,color,&ncells);
 if(ncells==n){
   int order[10];for(int v=0;v<n;v++)order[color[v]]=v;
   uint64_t enc=0;int t=0;
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){if(adj[order[i]]>>order[j]&1)enc|=1ull<<t;t++;}
   if(enc<c2_best)c2_best=enc;
   return;
 }
 int cellsize[10]={0};for(int v=0;v<n;v++)cellsize[color[v]]++;
 int target=-1;for(int c=0;c<ncells;c++)if(cellsize[c]>1){target=c;break;}
 for(int v=0;v<n;v++)if(color[v]==target){
   int c2[10];
   for(int u=0;u<n;u++){
     if(u==v)c2[u]=target;
     else if(color[u]==target)c2[u]=target+1;
     else if(color[u]>target)c2[u]=color[u]+1;
     else c2[u]=color[u];
   }
   c2_branch(adj,c2,ncells+1);
 }
}
static uint64_t canonical2(uint64_t mask,int n){
 if(n==0)return 0;
 c2_n=n;int adj[10]={0};int t=0;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){if(mask>>t&1){adj[i]|=1<<j;adj[j]|=1<<i;}t++;}
 int color[10];for(int v=0;v<n;v++)color[v]=__builtin_popcount(adj[v]);
 // compress degree to ranks
 int vals[10];memcpy(vals,color,sizeof(int)*n);
 for(int i=1;i<n;i++){int v=vals[i],j=i-1;while(j>=0&&vals[j]>v){vals[j+1]=vals[j];j--;}vals[j+1]=v;}
 int nc=0;int rankmap[11];for(int i=0;i<n;i++){if(i>0&&vals[i]!=vals[i-1])nc++;rankmap[vals[i]]=nc;}nc++;
 for(int v=0;v<n;v++)color[v]=rankmap[color[v]];
 c2_best=~0ull;c2_branch(adj,color,nc);
 return c2_best;
}
