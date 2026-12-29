// 第五部 防御に意味はあるか (予想6)
// 素の輪と防御つきの輪の競争。死の定義は最初から a+b=0。
// 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
// 乱数の種は固定してあるので、同じ環境なら同じ結果になります。
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={31415926535897ULL,2718281828459045ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
// 戻り値: 0=Nだけ 1=Sだけ 2=両方死 3=両方生
int run(double sig,double c,double e,double r,double K,double T){
  const double kap=3,d=1;
  long a1=(long)(K/6),b1=a1,a2=a1,b2=a1,p=0;double t=0;
  while(t<T){
    int n1=(a1+b1>0),n2=(a2+b2>0);
    if(!n1&&!n2)return 2;
    double n=a1+b1+a2+b2+p,sat=1-n/K;if(sat<0)sat=0;
    double L=a1+b1+a2+b2,phi=(L+r*p>0)?r*p/(L+r*p):0;
    double w[10]={d*a1,d*b1,d*a2,d*b2,d*p,kap*b1*sat,kap*a1*sat,kap*(1-c)*b2*sat,kap*(1-c)*a2*sat,sig};
    double R=0;for(int i=0;i<10;i++)R+=w[i];
    t+=-log(1-U())/R;double u=U()*R;int i=0;while(i<9&&u>=w[i]){u-=w[i];i++;}
    switch(i){
      case 0:a1--;break;case 1:b1--;break;case 2:a2--;break;case 3:b2--;break;case 4:p--;break;
      case 5:if(U()<phi)p++;else a1++;break;
      case 6:if(U()<phi)p++;else b1++;break;
      case 7:if(U()<phi*(1-e))p++;else a2++;break;
      case 8:if(U()<phi*(1-e))p++;else b2++;break;
      case 9:p++;break;}
  }
  int n1=(a1+b1>0),n2=(a2+b2>0);
  return n1&&n2?3:(n1?0:(n2?1:2));
}
void cell(const char*nm,double sig,double c,double e,int R){
  int k[4]={0,0,0,0};for(int i=0;i<R;i++)k[run(sig,c,e,2,300,300)]++;
  printf("%s sig=%g c=%g e=%g | Nだけ %.3f Sだけ %.3f 両方死 %.3f 両方生 %.3f\n",nm,sig,c,e,
    k[0]/(double)R,k[1]/(double)R,k[2]/(double)R,k[3]/(double)R);fflush(stdout);}
int main(){
  int R=400;
  cell("P1",0,0.05,0.8,R);
  cell("P4",0.01,0.05,0.8,R);
  cell("P2",0.1,0.05,0.8,R);
  cell("P3",1,0.05,0.8,R);
  cell("P5",0.01,0.01,0.8,R);
  cell("P6",0,0,0.8,R);
  cell("追加",0.03,0.05,0.8,R);
  cell("追加",0.3,0.05,0.8,R);
}
