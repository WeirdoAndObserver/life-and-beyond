// 第三部 寄生者を足す (予想4)
// 外から入る寄生者。'LEGACY_DEATH' を定義すると、元の『aかbが0なら死』で走る(輪の計算ファイルの第三部の表はこの版)。既定は a+b=0。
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
static uint64_t s[2]={88172645463325252ULL,1234567891234567ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int run(double r,double sig,double K,double kap,double d,double T,double*tex){
  long a=(long)(K/3),b=a,p=0;double t=0;
  while(t<T){
    if(DEAD(a,b)){*tex=t;return 0;}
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
  *tex=T;return 1;
}
int main(){
  double rs[]={1,1.5,2},sg[]={0,0.01,0.1,1};int R=400;
  printf("K=300: r sigma 生存割合 絶滅時刻の中央値\n");
  for(int i=0;i<3;i++)for(int j=0;j<4;j++){
    int ok=0;double ts[400];
    for(int k=0;k<R;k++){double te;ok+=run(rs[i],sg[j],300,3,1,200,&te);ts[k]=te;}
    // median
    for(int x=0;x<R;x++)for(int y=x+1;y<R;y++)if(ts[y]<ts[x]){double q=ts[x];ts[x]=ts[y];ts[y]=q;}
    printf("%.1f %.2f %.3f %.1f\n",rs[i],sg[j],ok/(double)R,ts[R/2]);fflush(stdout);}
  printf("r=2 sigma 比べ K: K sigma 生存割合\n");
  double Ks[]={60,300};double sgs[]={0,0.01};
  for(int a=0;a<2;a++)for(int b=0;b<2;b++){
    int ok=0;double te;for(int k=0;k<2000;k++)ok+=run(2,sgs[b],Ks[a],3,1,200,&te);
    printf("%.0f %.2f %.3f\n",Ks[a],sgs[b],ok/2000.0);fflush(stdout);}
}
