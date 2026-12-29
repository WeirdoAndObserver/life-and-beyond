// 第四部 輪の中から生まれる寄生者(変異) (予想5)
// 'LEGACY_DEATH' を定義すると、元の『aかbが0なら死』で走る(輪の計算ファイルの第四部の表はこの版)。既定は a+b=0。
// 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
// 乱数の種は固定してあるので、同じ環境なら同じ結果になります。
#ifdef LEGACY_DEATH
#define DEAD(a,b) ((a)==0||(b)==0)
#else
#define DEAD(a,b) ((a)+(b)==0)
#endif
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={7777777777777777ULL,424242424242424ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int run(double r,double mu,double K,double kap,double d,double T){
  long a=(long)(K/3),b=a,p=0;double t=0;
  while(t<T){
    if(DEAD(a,b))return 0;
    double n=a+b+p,sat=1-n/K;if(sat<0)sat=0;
    double den=a+b+r*p,phi=den>0?r*p/den:0;
    double r0=d*a,r1=d*b,r2=d*p,r3=kap*b*sat,r4=kap*a*sat;
    double R=r0+r1+r2+r3+r4;
    t+=-log(1-U())/R;double u=U()*R;
    if(u<r0)a--;else if((u-=r0)<r1)b--;else if((u-=r1)<r2)p--;
    else{int isA=((u-=r2)<r3);
      if(U()<mu||U()<phi)p++;else if(isA)a++;else b++;}
  }
  return 1;
}
int main(int c,char**v){
  double T=c>1?atof(c>1?v[1]:"200"):200;
  double rs[]={1,1.5,2},mus[]={0,1e-4,1e-3};int R=400;
  printf("T=%.0f K=300: r mu 生存割合\n",T);
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){int ok=0;
    for(int k=0;k<R;k++)ok+=run(rs[i],mus[j],300,3,1,T);
    printf("%.1f %g %.3f\n",rs[i],mus[j],ok/(double)R);fflush(stdout);}
  printf("K比べ r=2: K mu 生存割合(2000回)\n");
  double Ks[]={60,300},ms[]={1e-4,1e-3};
  for(int a=0;a<2;a++)for(int b=0;b<2;b++){int ok=0;
    for(int k=0;k<2000;k++)ok+=run(2,ms[b],Ks[a],3,1,T);
    printf("%.0f %g %.3f\n",Ks[a],ms[b],ok/2000.0);fflush(stdout);}
}
