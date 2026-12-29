# 第二部 出会いと居座り (予想3)。注: この版は Python。
# 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
import random, math, statistics as st
random.seed(314)
def run(kappa,d=1.0,s=0.02,Kc=2000,target=200,Tmax=2000):
    a=b=0;t=0.0;attempts=0
    while t<Tmax:
        n=a+b; sat=max(1-n/Kc,0)
        r=[s,s,d*a,d*b,kappa*b*sat,kappa*a*sat]; R=sum(r)
        t+=random.expovariate(R); u=random.random()*R
        i=0
        while u>r[i]: u-=r[i]; i+=1
        if i==0:
            if n==0: attempts+=1
            a+=1
        elif i==1:
            if n==0: attempts+=1
            b+=1
        elif i==2: a-=1
        elif i==3: b-=1
        elif i==4: a+=1
        else: b+=1
        if a+b>=target: return True,attempts-1
    return False,attempts
def many(kappa,R=400):
    res=[run(kappa) for _ in range(R)]
    ok=[f for e,f in res if e]
    return len(ok),(st.mean(ok) if ok else float('nan'))
print('kappa/d | 定着した回数/400 | 定着までの失敗の平均 | 予想 d/(κ-d)')
for k in (0.8,1.05,1.2,2.0,4.0):
    n,m=many(k)
    print(f'{k} | {n}/400 | {m:.2f} | {(1/(k-1) if k>1 else float("inf")):.2f}',flush=True)
print('入れ物の大きさ V (k=2): V | κ/d | 試みあたり定着確率(実測) | 予想 1-V/2')
for V in (0.5,1.0,1.6,2.0):
    kap=2.0/V; succ=0; att=0
    for _ in range(400):
        e,f=run(kap)
        if e: succ+=1; att+=f+1
        else: att+=f
    print(f'{V} | {kap:.2f} | {succ/att:.3f} | {max(1-V/2,0):.2f}',flush=True)
