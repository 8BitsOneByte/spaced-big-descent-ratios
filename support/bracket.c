/* Positive binary-word automaton. Compile as a shared library with gcc or clang.
   No floating-point comparison is ever used to determine a sign. */
typedef unsigned long long U;
typedef unsigned __int128 W;
typedef struct {W m; int e;} F;
#ifdef _WIN32
#define PUBLIC __declspec(dllexport)
#ifdef STANDALONE
int DllMainCRTStartup(void *a,unsigned b,void *c){return 1;}
#endif
#else
#define PUBLIC
#endif
#define UNIT (((W)1)<<119)
#define NROW 22
static F plus(F a,F b){
    if(!b.m) return a;
    if(!a.m) return b;
    if(a.e<b.e){F c=a;a=b;b=c;}
    int d=a.e-b.e;
    if(d<120) a.m+=b.m>>d;
    if(a.m>=2*UNIT){a.m>>=1;a.e++;}
    return a;
}
static F times(F a,F b){
    U ah=a.m>>64,al=a.m,bh=b.m>>64,bl=b.m;
    W high=(W)ah*bh+(((W)ah*bl+(W)bh*al)>>64);
    int d=high>=(((W)1)<<111)?8:9;
    return (F){high<<d,a.e+b.e+128-d};
}
static F four(F a,F b,F c){return times(times(a,b),times(c,c));}
static int compare(F a,F b,int *worst){
    if(!a.m || !b.m)return 0;
    if(a.e>b.e+1)return 1;
    if(b.e>a.e+1)return -1;
    if(a.e>b.e)b.m>>=1;
    if(b.e>a.e)a.m>>=1;
    W diff=a.m>b.m?a.m-b.m:b.m-a.m;
    if(diff<=(((W)1)<<45))return 0;
    if(diff<(((W)1)<<*worst)){
        int i=45;
        while((diff>>i)>1)i++;
        *worst=i;
    }
    return a.m>b.m?1:-1;
}
static int seed(int r,int j,const double *s){
    double a=(98304.0*j)/r;
    int i=(int)a;
    if(i>=32768)i=32767;
    a-=i;
    double k=(1-a)*(r*s[2*i]+s[2*i+1])+a*(r*s[2*i+2]+s[2*i+3])+1;
    int first=j+((r-j)&1);
    int l=first+2*(int)((k-first+1)/2);
    return (3*l+r+2)/2;
}
/* mem starts with 3 state arrays, then NROW rows of counts. */
PUBLIC int step(int start,int end,int R,int size,F *mem,int *next,int *due,
           const double *s,int *totals,U *checks,int *peaks,int limit,int *err){
    if(end>1000000||R>150000||size<2*end/3+8||sizeof(F)!=32)return -1;
    F *a=mem,*b=a+size,*c=b+size,*hist=c+size;
    if(start==1){
        a[0]=b[0]=hist[size]=(F){UNIT,-119};
        for(int j=1;j<=R/3;j++){
            next[j]=3*j;
            due[j]=9+seed(3*j,j,s);
        }
        start=2;
    }
    for(int n=start;n<=end;n++){
        F *cur=hist+size*(n%NROW);
        int max=(2*n-2)/3;
        for(int k=max+1;k>=0;k--){
            F x=a[k],y=b[k];
            if(k){
                a[k]=plus(x,plus(b[k-1],c[k-1]));
                b[k]=plus(y,c[k-1]);
            }
            c[k]=x;
            cur[k]=plus(b[k],x);
        }
        for(int j=1;j<=R/3;j++){
            if(due[j]>n)continue;
            int r=next[j];
            if(due[j]<n||r>R){err[0]=r;err[1]=j;err[2]=n;return -2;}
            int winner=0,prev=0;
            int worst=119;
            for(int d=18;d>=3;d-=3){
                int p=n-d;
                int k=(2*p-2-r)/3;
                if(k<j||p<1)continue;
                if(3*k+r!=2*p-2||k+2+j>max){err[0]=r;err[1]=j;err[2]=n;return -3;}
                F *l=hist+size*(p%NROW),*h=hist+size*((p+3)%NROW);
                F w=four(h[k+2-j],h[k+2+j],l[k]);
                F v=four(l[k-j],l[k+j],h[k+2]);
                int now=compare(w,v,&worst);
                if(now==0){err[0]=r;err[1]=j;err[2]=p;return -4;}
                if(prev>0&&now<0)winner=p;
                if(prev<0&&now>0){err[0]=r;err[1]=j;err[2]=p;return -5;}
                prev=now;
            }
            if(!winner){err[0]=r;err[1]=j;err[2]=n;return -6;}
            if(worst<err[3]){err[3]=worst;err[4]=r;err[5]=j;}
            totals[r]++;
            checks[r]^=(U)(winner*1ULL+1000003ULL*j)*((U)j+199999ULL)*((U)j+987654321ULL);
            if(r<=limit)peaks[(U)r*(limit/3+1)+j]=winner;
            next[j]=r+1;
            due[j]=r==R?1000001:9+seed(r+1,j,s);
        }
    }
    return 0;
}
