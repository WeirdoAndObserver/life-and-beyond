// 第八部 絆の強さ (予想8)
// T=2000。T=10000 の追加確認は、T と σ の格子を書き換えたもの(READMEを見よ)。
// 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
// 乱数の種は固定してあるので、同じ環境なら同じ結果になります。
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={13579246801357ULL,24680135792468ULL};
static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
static double N01(void){double u=U(),v=U();if(u<1e-300)u=1e-300;return sqrt(-2*log(u))*cos(6.283185307179586*v);}
#define M 300
// mode 0 = A (選抜), 1 = B (学び)。戻り: 最後の200時間の平均q, lives と reach を out に
double run(int mode,double sig,double delta,double *reach){
  const double h0=0.02,c=0.1,dt=0.05,T=2000,q0=0.1;
  double q[M],mx[M];for(int i=0;i<M;i++){q[i]=q0;mx[i]=q0;}
  double acc=0;long cnt=0,lives=0,rch=0;
  long steps=(long)(T/dt);
  for(long st=0;st<steps;st++){
    int dead[M];int nd=0;
    for(int i=0;i<M;i++){
      dead[i]=0;
      if(U()<h0*dt)dead[i]=1;
      else if(U()<sig*dt){
        if(U()<q[i]){ if(mode==1){q[i]+=delta;if(q[i]>1)q[i]=1;if(q[i]>mx[i])mx[i]=q[i];} }
        else if(U()<0.5)dead[i]=1;
      }
      if(dead[i])nd++;
    }
    if(nd){
      double cum[M],tot=0;for(int i=0;i<M;i++){tot+=dead[i]?0:(1-c*q[i]);cum[i]=tot;}
      for(int i=0;i<M;i++)if(dead[i]){
        lives++;if(mx[i]>=0.5)rch++;
        double u=U()*tot;int j=0;while(j<M-1&&u>cum[j])j++;
        double nq=(mode==0)?q[j]+0.03*N01():q0;
        if(nq<0)nq=0;if(nq>1)nq=1;
        q[i]=nq;mx[i]=nq;
      }
    }
    if(st*dt>=T-200&&st%20==0){double m=0;for(int i=0;i<M;i++)m+=q[i];acc+=m/M;cnt++;}
  }
  *reach=lives?(double)rch/lives:0;
  return acc/cnt;
}
void cell(const char*nm,int mode,double sig,double delta){
  double m=0,sq=0,rc=0;int R=5;
  for(int k=0;k<R;k++){double r;double v=run(mode,sig,delta,&r);m+=v;sq+=v*v;rc+=r;}
  m/=R;printf("%s sig=%g delta=%g | 平均q %.3f (sd %.3f) | q>=0.5に届いた一生の割合 %.3f\n",nm,sig,delta,m,sqrt(fabs(sq/R-m*m)),rc/R);fflush(stdout);}
int main(){
  double sA[]={0,0.001,0.003,0.006,0.01,0.05,0.2,1};
  for(int i=0;i<8;i++)cell("A",0,sA[i],0);
  double sB[]={0.01,0.05,0.2};
  for(int i=0;i<3;i++){cell("B",1,sB[i],0.02);cell("B",1,sB[i],0.3);}
}
