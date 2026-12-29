// 第九部 割れて増える袋(膜) (予想9)
// 追加の μ=0.01,0.03,0.1 は、main の中身を cell("割れる",1,μ,10) に変えたもの(READMEを見よ)。
// 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
// 乱数の種は固定してあるので、同じ環境なら同じ結果になります。
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={1029384756192837ULL,5647382910564738ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
static double N01(void){double u=U(),v=U();if(u<1e-300)u=1e-300;return sqrt(-2*log(u))*cos(6.283185307179586*v);}
static long Pois(double l){if(l<=0)return 0;if(l>30){long k=(long)floor(l+sqrt(l)*N01()+0.5);return k<0?0:k;}
  double L=exp(-l),p=1;long k=0;do{k++;p*=U();}while(p>L);return k-1;}
static long Bin(long n,double q){long k=0;for(long i=0;i<n;i++)if(U()<q)k++;return k;}
#define MAXV 600
typedef struct{long n,p;double g;}V;
static int cmpd(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return x<y?-1:x>y;}
// 戻り: 残った袋の数。med=gの中央値, free=寄生者のいない袋の割合
long run(int div,double mu,double*med,double*freef){
  const double d=1,h=0.003,r=2,Kv=100,Ksplit=60,dt=0.05,T=3000;const int Mmax=200;
  static V v[MAXV];int N=50;
  for(int i=0;i<N;i++){v[i].n=20;v[i].p=0;v[i].g=exp(log(0.001)+U()*(log(0.3)-log(0.001)));}
  long steps=(long)(T/dt);
  for(long st=0;st<steps&&N>0;st++){
    int N0=N;
    for(int i=0;i<N0;i++){
      V*x=&v[i];double tot=x->n+x->p,sat=1-tot/Kv;if(sat<0)sat=0;
      double kap=3*x->g/(x->g+h);
      double den=x->n+r*x->p,phi=den>0?r*x->p/den:0;
      long B=Pois(kap*x->n*sat*dt);double pp=mu+(1-mu)*phi;long pb=0;
      for(long k=0;k<B;k++)if(U()<pp)pb++;
      long dn=Pois(d*x->n*dt),dp=Pois(d*x->p*dt),en=Pois(x->g*dt);
      x->n+=B-pb-dn;if(x->n<0)x->n=0;
      x->p+=pb-dp+en;if(x->p<0)x->p=0;
    }
    // 割れる
    if(div){int N1=N;for(int i=0;i<N1;i++){V*x=&v[i];
      if(x->n>0&&x->n+x->p>=Ksplit&&N<MAXV){
        long n1=Bin(x->n,0.5),p1=Bin(x->p,0.5);
        V c;c.n=x->n-n1;c.p=x->p-p1;c.g=x->g*exp(0.2*N01());if(c.g>1)c.g=1;if(c.g<1e-4)c.g=1e-4;
        x->n=n1;x->p=p1;x->g=x->g*exp(0.2*N01());if(x->g>1)x->g=1;if(x->g<1e-4)x->g=1e-4;
        v[N++]=c;}}}
    // 死
    int j=0;for(int i=0;i<N;i++)if(v[i].n>0)v[j++]=v[i];N=j;
    // 上限
    while(N>Mmax){int k=(int)(U()*N);v[k]=v[N-1];N--;}
  }
  if(N>0){double gs[MAXV];long fr=0;for(int i=0;i<N;i++){gs[i]=v[i].g;if(v[i].p==0)fr++;}
    qsort(gs,N,sizeof(double),cmpd);*med=gs[N/2];*freef=(double)fr/N;}else{*med=0;*freef=0;}
  return N;
}
void cell(const char*nm,int div,double mu,int R){
  int alive=0,big=0;double ms[64],fs[64];int na=0;
  for(int k=0;k<R;k++){double m,f;long N=run(div,mu,&m,&f);
    if(N>0){alive++;ms[na]=m;fs[na]=f;na++;if(N>=180)big++;}}
  double mm=0,ff=0;for(int i=0;i<na;i++){mm+=log(ms[i]);ff+=fs[i];}
  printf("%s mu=%g | 残った回 %d/%d | 袋180以上 %d | gの中央値(幾何平均) %.4f | 寄生者なしの袋の割合 %.3f\n",nm,mu,alive,R,big,na?exp(mm/na):0,na?ff/na:0);fflush(stdout);}
int main(){
  int R=20;
  cell("割れる",1,1e-4,R);
  cell("割れる",1,1e-3,R);
  cell("割れない",0,1e-4,R);
}
