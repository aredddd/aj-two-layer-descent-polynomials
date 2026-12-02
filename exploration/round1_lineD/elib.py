def E(P,M):
    """Eulerian operator E_M = M r + r(1-r) d/dr acting on dict {(a,b,c): coeff} (a = exponent of r)."""
    R={}
    for (a,b,c),v in P.items():
        for k,co in (((a+1,b,c),M-a),((a,b,c),a)):
            if co: R[k]=R.get(k,0)+co*v
    return R
