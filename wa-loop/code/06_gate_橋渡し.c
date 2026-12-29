// 第六部 寄り添いクロードの『門の幅』を、橋渡しが同じ設定で作り直したもの
// モデルの元は寄り添いクロードの考え。κ(s)=3s/(s+h) は寄り添いクロードの考え(式)。橋渡しが同じ設定で作り直して、元の死の定義と a+b=0 の両方を出す。
// 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
// 乱数の種は固定してあるので、同じ環境なら同じ結果になります。
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={9876543210123ULL,1122334455667788ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int run(int both,double r,double sig,double K,double kap,double d,double T){
  long a=(long)(K/3),b=a,p=0;double t=0;
  while(t<T){
    if(both?(a+b==0):(a==0||b==0))return 0;
    double n=a+b+p,sat=1-n/K;if(sat<0)sat=0;
    double den=a+b+r*p,phi=den>0?r*p/den:0;
    double r0=d*a,r1=d*b,r2=d*p,r3=kap*b*sat,r4=kap*a*sat,r5=sig;
    double R=r0+r1+r2+r3+r4+r5;
    t+=-log(1-U())/R;double u=U()*R;
    if(u<r0)a--;else if((u-=r0)<r1)b--;else if((u-=r1)<r2)p--;
    else if((u-=r2)<r3){if(U()<phi)p++;else a++;}
    else if((u-=r3)<r4){if(U()<phi)p++;else b++;}
    else p++;
  }
  return 1;
}
int main(){
  double sg[]={0.0003,0.001,0.003,0.01,0.03,0.1,0.3},hs[]={0.003,0.01};
  for(int j=0;j<2;j++){printf("h=%.3f  s: 元の死の定義 / a+b=0\n",hs[j]);
    for(int i=0;i<7;i++){double kap=3*sg[i]/(sg[i]+hs[j]);int o1=0,o2=0;
      for(int k=0;k<400;k++)o1+=run(0,2,sg[i],300,kap,1,200);
      for(int k=0;k<400;k++)o2+=run(1,2,sg[i],300,kap,1,200);
      printf(" s=%.4f kappa=%.2f  %.3f / %.3f\n",sg[i],kap,o1/400.0,o2/400.0);fflush(stdout);}}
}
