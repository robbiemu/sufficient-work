#include <math.h>
#include <stdlib.h>
void opt(int n,double *g,double *sm,double *lo,double *hi,int *order) {
    int N=1<<n;
    double *buf=malloc(sizeof(double)*N*7);
    unsigned char *opt=malloc(N);
    double *m=buf,*dp=buf+6*N;
    dp[0]=0.;
    for (int h=0;h<6;h++) m[h]=sm[h];
    for (unsigned int j=1;j<N;j++) {
        unsigned int v=__builtin_ctz(j);
        unsigned int k=j^(1u<<v);
        double pp=1.,tie=0.;
        for (int h=0;h<6;h++) {
            double c=m[6*j+h]=m[6*k+h]-g[h*n+v];
            double prob=(.05-c-lo[h])/(hi[h]-lo[h]);
            tie+=.0000001*prob/(1.+fabs(prob));
            pp*=fmax(0,fmin(1.,prob));
        }
        int bestk=0;
        double best=-1.e30;
        for (unsigned int u=j;u;u&=(u-1)) {
            int i=__builtin_ctz(u);
            double x=dp[j^(1u<<i)];
            if (x>best){best=x;bestk=i;}
        }
        dp[j]=best+pp+tie;
        opt[j]=bestk;
    }
    int j=N-1;
    for (int i=n-1;i>=0;i--) {
        order[i]=opt[j];j^=1<<opt[j];
    }
    free(buf);free(opt);
}
