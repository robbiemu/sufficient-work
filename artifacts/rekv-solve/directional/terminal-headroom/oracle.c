#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#define N 64
#define D 6
#define V 128
typedef int (*callback)(long long,int);
static double bestgain[N][N][D];
static long long scans, evals, tries;
static int m,bound,list[N];
static double *credit,*actual,*anchor,scale;
static int stride=V+3;
static callback prove;
static float bf(float x) {
  uint32_t t;
  memcpy(&t,&x,4);
  t=(t+0x7fffu+((t>>16)&1u))&0xffff0000u;
  memcpy(&x,&t,4);
  return x;
}
static int practical(int n) {
  for(int d=0;d<D;d++) {
    double *a=actual+d*stride;
    double s[V]={0}, dm=0, ca=0,cb=0;
    for(int k=0;k<n;k++){
      double *b=actual+((1+list[k])*D+d)*stride;
      dm+=b[0];ca+=b[1];cb+=b[2];
      for(int j=0;j<V;j++)s[j]+=b[j+3];
    }
    double z=(float)(a[0]+dm);
    double cut=0,dis=0;
    for(int j=0;j<V;j++){
       double f=(double)((float)(a[j+3]+s[j]))/z;
       double y=bf((float)f);
       cut+=(y-f)*(y-f); dis+=(y-anchor[j])*(y-anchor[j]);
    }
    double pr=(a[1]-ca+(a[2]-cb)*sqrt(dis)+sqrt(cut)*z)/(scale*z);
    if(pr>.0500001)return 0;
  }
  return 1;
}
static void search(int i,int n,long long mask,double *need) {
   if(n>=bound)return;
   scans++;
   int possible=1;
   for(int d=0;d<D;d++) {
      if(need[d]>bestgain[i][bound-1-n][d])return;
      if(need[d]>0)possible=0;
   }
   if(n && possible){evals++;
      if(practical(n)){tries++;
          if(prove(mask,n)){bound=n;return;}
      }
   }
   double next[D];
   if(n+1<bound)for(int j=i;j<m;j++){
      for(int d=0;d<D;d++)next[d]=need[d]-credit[j*D+d];
      list[n]=j;
      search(j+1,n+1,mask|(1LL<<j),next);
   }
}
int run(int n,int ub,double *acc,double *a,double S,double *cp,double *need,callback check,long long *t) {
   m=n;bound=ub;actual=acc;anchor=a;scale=S;credit=cp;prove=check;
   scans=evals=tries=0;
   memset(bestgain,0,sizeof(bestgain));
   for(int i=m-1;i>=0;i--)
      for(int j=1;j<bound;j++)
        for(int d=0;d<D;d++)
           bestgain[i][j][d]=fmax(bestgain[i+1][j][d],bestgain[i+1][j-1][d]+cp[i*D+d]);
   search(0,0,0,need);
   t[0]=scans;t[1]=evals;t[2]=tries;return bound;
}
