"""L-values of f=8.3.d.a and of its twist by (3/.) at s=1,2,3 (110 digits); level of the twist found by the functional equation. ~1 min."""
import cypari
pari=cypari.pari; pari.allocatemem(1200*10**6)
pari.set_real_precision(320); pari.set_series_precision(40000)
pari('L=lfunetaquo([1,2;2,1;4,1;8,2])')
print('feq f',pari('lfuncheckfeq(L)'))
pari('co=Vec(eta(q)^2*eta(q^2)*eta(q^4)*eta(q^8)^2/q+O(q^40000))')
out=open('lvals.txt','w')
for N in (288,):
  for eps in (1,):
    pari(f'T=lfuncreate([n->vector(n,k,kronecker(12,k)*if(k<=#co,co[k],error("short"))),0,[0,1],3,{N},{eps}])')
    try: fe=int(pari('lfuncheckfeq(T)'))
    except Exception as e: fe=str(e)[:60]
    print(N,eps,fe,flush=True)
    if isinstance(fe,int) and fe<-60:
      for s in (1,2,3): v=pari(f'lfun(T,{s})'); out.write(f'T{s} {v}\n'); print('T',s,str(v)[:40])
for s in (1,2,3): v=pari(f'lfun(L,{s})'); out.write(f'L{s} {v}\n'); print('L',s,str(v)[:40])
