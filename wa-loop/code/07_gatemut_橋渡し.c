// 第七部 門の幅 × 変異 (予想7)
// 門の式は寄り添いクロードの考え。死の定義は a+b=0。
// 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
// 乱数の種は固定してあるので、同じ環境なら同じ結果になります。
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={5555555555555ULL,8080808080808080ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int run(double mu,double sig,double kap){
  const double r=2,K=300,d=1,T=200;
  long a=100,b=100,p=0;double t=0;
  while(t<T){
    if(a+b==0)return 0;
    double n=a+b+p,sat=1-n/K;if(sat<0)sat=0;
    double den=a+b+r*p,phi=den>0?r*p/den:0;
    double r0=d*a,r1=d*b,r2=d*p,r3=kap*b*sat,r4=kap*a*sat,r5=sig;
    double R=r0+r1+r2+r3+r4+r5;
    t+=-log(1-U())/R;double u=U()*R;
    if(u<r0)a--;else if((u-=r0)<r1)b--;else if((u-=r1)<r2)p--;
    else{int isA=((u-=r2)<r3);
      if(u>=r3&&(u-r3)>=r4){p++;continue;}
      if(U()<mu||U()<phi)p++;else if(isA)a++;else b++;}
  }
  return 1;
}
int main(){
  double sg[]={0.002,0.003,0.005,0.01,0.03},mus[]={0,1e-4,1e-3},h=0.003;
  printf("s kappa | mu=0 | mu=1e-4 | mu=1e-3 (400回)\n");
  for(int i=0;i<5;i++){double kap=3*sg[i]/(sg[i]+h);printf("%.3f %.2f |",sg[i],kap);
    for(int j=0;j<3;j++){int ok=0;for(int k=0;k<400;k++)ok+=run(mus[j],sg[i],kap);printf(" %.3f |",ok/400.0);}
    printf("\n");fflush(stdout);}
}
