# 第一部 後付けの確認 (予想2)
# 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
import numpy as np, math
exec(open('loop_橋渡し.py').read().split("print('c |")[0])
def self_sustained(A,g):
    x=np.full(N,eps)
    for i in range(int(T/dt)):
        e=eps if i*dt<50 else 0.0
        x=x+((e+g*(A.T@x))*(1-x.sum()/K)-d*x)*dt
        x=np.maximum(x,0)
    return x.sum()>0.1
rng=np.random.default_rng(7)
print('c | サイクル割合 | 自分で続く g/d=1.5 | 自分で続く g/d=0.8 | サイクル無しで続く(1.5/0.8)')
for c in (0.25,0.5,0.75,1.0,1.25,1.5,2.0):
    p=c/N;cyc=0;a15=0;a08=0;bad15=0;bad08=0
    for _ in range(R):
        A=(rng.random((N,N))<p).astype(float);np.fill_diagonal(A,0)
        hc=has_cycle(A);cyc+=hc
        u=self_sustained(A,1.5);v=self_sustained(A,0.8)
        a15+=u;a08+=v;bad15+=(u and not hc);bad08+=(v and not hc)
    print(f'{c} | {cyc/R:.3f} | {a15/R:.3f} | {a08/R:.3f} | {bad15}/{bad08}',flush=True)
