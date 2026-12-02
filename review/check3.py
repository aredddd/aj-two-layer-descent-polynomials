import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import check as C, check2 as K
out=[]
for m in range(1,6):
    for n in range(1,6):
        if m+n+1>8: continue
        f=C.D(m,n); g=C.D(m,n+1); a=K.nonpos(K.wr(f,g)); b=K.nonpos(K.wr(g,[0]+f))
        f2=C.D(m,n); g2=C.D(m+1,n); c=K.nonpos(K.wr(f2,g2)); d=K.nonpos(K.wr(g2,[0]+f2))
        out.append(((m,n),"add y:",a and b,"add x:",c and d))
for o in out: print(*o)
