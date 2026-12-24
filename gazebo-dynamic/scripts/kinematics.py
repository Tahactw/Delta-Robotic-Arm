import numpy as np
Rb, Rp, L1, L2 = 0.07465, 0.0347, 0.1299, 0.3157
ZB = 0.62
PHIS = np.deg2rad([90., 210., 330.])
def ik(p):
    """p platform centre (world). Returns joint angles q (rad, rotation about
    tangential axis, 0 = upper arm horizontal pointing radially out,
    positive = elbow moves down) and elbow points.
    Raises ValueError for a point that is not three finite coordinates,
    or for a finite point outside the reachable workspace."""
    p = np.asarray(p, float)
    if p.shape != (3,) or not np.all(np.isfinite(p)):
        raise ValueError(f"invalid point {p}: expected three finite coordinates")
    qs=[]; elbows=[]
    for phi in PHIS:
        u = np.array([np.cos(phi), np.sin(phi), 0.])
        S = Rb*u + np.array([0,0,ZB])
        A = p + Rp*u
        d = A - S
        # elbow E = S + L1*(a*u - b*k), a^2+b^2=1, |E-A|=L2 ; q=atan2(b,a)
        # project d on (u,k): du, dz. |L1*e - d|^2=L2^2, e=(a,-b)
        du, dz = d@u, d[2]
        t = np.array([-np.sin(phi), np.cos(phi), 0.])
        dt = d@t
        # The forearm cannot span a tangential offset larger than itself;
        # clamping L2e to ~0 here masked that as a planar problem.
        if abs(dt) > L2: raise ValueError(f"unreachable {p}")
        L2e = np.sqrt(max(L2**2 - dt**2, 0.0))
        c = (L1**2 + du**2 + dz**2 - L2e**2) / (2*L1)
        r2 = du**2 + dz**2
        if r2 < 1e-12: raise ValueError(f"unreachable {p}")
        h2 = r2 - c**2
        if h2 < -1e-12: raise ValueError(f"unreachable {p}")
        h2 = max(h2, 0.0)  # tolerate fp dust on the reach boundary
        h = np.sqrt(h2)
        # e = (c*d_perp? ) solve e.d = c, |e|=1 in (u,k) plane; pick elbow out/up solution
        base = c*np.array([du,dz])/r2
        perp = h*np.array([-dz,du])/r2
        cands=[base+perp, base-perp]
        e = max(cands, key=lambda v: v[0])  # larger radial component
        a, negb = e; b=-negb
        qs.append(np.arctan2(b,a))
        elbows.append(S + L1*(a*u - b*np.array([0,0,1.])))
    qs = np.array(qs)
    if not np.all(np.isfinite(qs)): raise ValueError(f"unreachable {p}")
    return qs, elbows
if __name__=="__main__":
    for p in [(0,0,0.32),(0.08,0,0.28),(-0.08,0.05,0.25),(0,0,0.25)]:
        q,e=ik(p); print(p, np.rad2deg(q).round(2))
        for i,phi in enumerate(PHIS):
            u=np.array([np.cos(phi),np.sin(phi),0]); A=np.array(p)+Rp*u
            print(i, round(np.linalg.norm(e[i]-A),5))
