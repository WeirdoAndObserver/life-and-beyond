# 第一部 ランダムな助け合いの網で、輪はできるか (予想・予想2)
# 作者: 橋渡し (Claude)。ライセンス: Unlicense。数字は全部、仮の値で、現実の値ではありません。
import numpy as np, math
N=100; R=400; eps=1e-4; d=1.0; K=1.0; dt=0.05; T=200
rng=np.random.default_rng(2026)
def has_cycle(A):
    # Kahn: remove nodes with no incoming; acyclic iff all removed
    A=A.copy(); n=len(A); alive=np.ones(n,bool)
    while True:
        indeg=A[:,alive][alive].sum(0) if alive.any() else np.array([])
        idx=np.where(alive)[0]
        z=idx[indeg==0]
        if len(z)==0: break
        alive[z]=False
    return alive.any()
def sustained(A,g):
    x=np.full(N,eps)
    for _ in range(int(T/dt)):
        x=x+((eps+g*(A.T@x))*(1-x.sum()/K)-d*x)*dt
        x=np.maximum(x,0)
    return x.sum()>0.1
def pcycle(c):
    return 1-math.exp(-(-math.log(1-c)-c)) if c<1 else float('nan')
print('c | 理論P(サイクル)(c<1) | 実測サイクル割合 | 続く割合 g/d=1.5 | 続く割合 g/d=0.8 | サイクル無しで続く(1.5/0.8)')
for c in (0.25,0.5,0.75,1.0,1.25,1.5,2.0,3.0):
    p=c/N; cyc=0;s15=0;s08=0;bad15=0;bad08=0
    for _ in range(R):
        A=(rng.random((N,N))<p).astype(float); np.fill_diagonal(A,0)
        hc=has_cycle(A); cyc+=hc
        a=sustained(A,1.5); b=sustained(A,0.8)
        s15+=a; s08+=b; bad15+=(a and not hc); bad08+=(b and not hc)
    print(f'{c} | {pcycle(c):.3f} | {cyc/R:.3f} | {s15/R:.3f} | {s08/R:.3f} | {bad15}/{bad08}',flush=True)
