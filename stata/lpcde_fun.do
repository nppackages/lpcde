********************************************************************************
* LPCDE STATA PACKAGE -- standalone Mata functions
* Authors: Matias D. Cattaneo, Rajita Chandak, Michael Jansson, Xinwei Ma
********************************************************************************
*!version 1.1.0 2026-12-29

capture mata mata drop lpcde_*()

mata

real scalar lpcde_factorial(real scalar n)
{
    real scalar out, i
    out = 1
    if (n <= 1) return(out)
    for (i=2; i<=n; i++) out = out * i
    return(out)
}

real scalar lpcde_sd(real colvector x)
{
    real scalar n
    n = rows(x)
    if (n <= 1) return(0)
    return(sqrt(sum((x :- mean(x)):^2) / (n - 1)))
}

real rowvector lpcde_colsd(real matrix X)
{
    real scalar j
    real rowvector out
    out = J(1, cols(X), .)
    for (j=1; j<=cols(X); j++) out[j] = lpcde_sd(X[., j])
    return(out)
}

real colvector lpcde_nonmissing(real colvector x)
{
    return(select(x, x :< .))
}

real scalar lpcde_quantile(real colvector x, real scalar p)
{
    real scalar n, pos, lo, hi, w
    real colvector s
    s = sort(x, 1)
    n = rows(s)
    if (n == 1) return(s[1])
    pos = 1 + (n - 1) * p
    lo = floor(pos)
    hi = ceil(pos)
    w = pos - lo
    if (lo == hi) return(s[lo])
    return((1 - w) * s[lo] + w * s[hi])
}

real colvector lpcde_linspace(real scalar a, real scalar b, real scalar n)
{
    real scalar i
    real colvector out
    out = J(n, 1, .)
    if (n == 1) {
        out[1] = a
        return(out)
    }
    for (i=1; i<=n; i++) out[i] = a + (b - a) * (i - 1) / (n - 1)
    return(out)
}

real colvector lpcde_default_grid(real colvector y, real scalar ng, string scalar spacing)
{
    real scalar i
    real colvector probs, out
    if (ng < 1) ng = 19
    if (spacing == "quantile") {
        probs = lpcde_linspace(.1, .9, ng)
        out = J(ng, 1, .)
        for (i=1; i<=ng; i++) out[i] = lpcde_quantile(y, probs[i])
        return(out)
    }
    return(lpcde_linspace(lpcde_quantile(y, .1), lpcde_quantile(y, .9), ng))
}

real matrix lpcde_exponents_degree(real scalar d, real scalar degree)
{
    real scalar a
    real matrix sub, block, out
    if (d == 1) return(J(1, 1, degree))
    out = J(0, d, .)
    for (a=degree; a>=0; a--) {
        sub = lpcde_exponents_degree(d - 1, degree - a)
        block = (J(rows(sub), 1, a), sub)
        out = out \ block
    }
    return(out)
}

real matrix lpcde_exponents(real scalar d, real scalar p)
{
    real scalar deg
    real matrix out
    out = J(1, d, 0)
    for (deg=1; deg<=p; deg++) out = out \ lpcde_exponents_degree(d, deg)
    return(out)
}

// Return the design, response-to-coefficient map and derivative contrast.
real scalar lpcde_local(real matrix Z, real matrix E, real scalar deriv, real rowvector scale,
    string scalar kernel, real matrix B, real matrix L, real colvector e)
{
    real scalar i, j, n, k
    real matrix U, Vt, z
    real colvector w, s
    n = rows(Z)
    k = rows(E)
    w = rowmax(abs(Z)) :<= 1
    if (sum(w) < k) return(0)
    z = Z :* w
    B = J(n,k,1)
    e = rowsum(E) :== deriv
    for (j=1; j<=cols(z); j++) {
        if (kernel == "triangular") w = w :* (1 :- abs(z[.,j]))
        if (kernel == "epanechnikov") w = w :* (1 :- z[.,j]:^2)
        for (i=1; i<=k; i++) {
            if (E[i,j] == 0) continue
            B[.,i] = B[.,i] :* z[.,j]:^E[i,j]
            if (e[i] != 0) e[i] = e[i]*lpcde_factorial(E[i,j])/scale[j]^E[i,j]
        }
    }
    w = sqrt(w)
    svd(B :* w, U=., s=., Vt=.)
    if (min(s) <= epsilon(1)*max((n,k))*max(s)) return(0)
    L = (Vt' :/ s') * (U :* w)'
    return(1)
}

real colvector lpcde_counts(real colvector y, real matrix X, real rowvector x, real colvector grid, real colvector bw)
{
    real colvector dist, nh
    real scalar i, sy
    dist = rowmax(abs((X :- x) :/ lpcde_colsd(X)))
    sy = lpcde_sd(y)
    nh = J(rows(grid),1,.)
    for (i=1; i<=rows(grid); i++) nh[i] = sum((dist :<= bw[i]) :& (abs(y :- grid[i]) :/ sy :<= bw[i]))
    return(nh)
}

real colvector lpcde_trapezoids(real colvector grid)
{
    real colvector idx, w, widths, g
    real scalar n
    n = rows(grid)
    if (n < 2) _error(3498,"normalization requires at least two grid points")
    idx = order(grid,1)
    g = grid[idx]
    widths = g[2..n] - g[1..(n-1)]
    if (min(widths) <= 0) _error(3498,"normalization requires distinct grid points")
    w = J(n,1,.)
    w[idx] = ((0 \ widths) + (widths \ 0)) :/ 2
    return(w)
}

real matrix lpcde_fit(real matrix X, real colvector raw, real rowvector x, real colvector grid,
    real colvector bw, real scalar p, real scalar q, real scalar mu, real scalar nu, string scalar kernel,
    string scalar covflag, real scalar nonneg, real scalar normalize, real matrix cov)
{
    real scalar n, ng, i, j, h, sy, inference, k
    real rowvector sx
    real colvector idx, y, first, last, ex, ey, rx, ry, lx, ly, crossval, rev, mass, good
    real colvector unstable, keep, ends, cdf, ej
    real matrix Bj, Lxj, Lyj
    real matrix dx, px, py, values, A, B, Lx, Ly, P, D, tail, delta, centered
    n = rows(raw)
    ng = rows(grid)
    sx = lpcde_colsd(X)
    sy = lpcde_sd(raw)
    idx = order(raw,1)
    y = raw[idx]
    dx = (X[idx,.] :- x) :/ sx
    first = last = (1::n)
    rev = (n::1)
    for (j=2; j<=n; j++) if (y[j] == y[j-1]) first[j] = first[j-1]
    for (j=n-1; j>=1; j--) if (y[j] == y[j+1]) last[j] = last[j+1]
    if (comb(cols(X)+q,q)>n | p+1>n) {
        printf("warning: insufficient observations for the polynomial orders\n")
        cov = J(ng,ng,.)
        return(J(ng,2,.))
    }
    px = lpcde_exponents(cols(X),q)
    py = lpcde_exponents(1,p)
    inference = covflag != "off"
    values = J(1+n*inference,ng,.)
    for (i=1; i<=ng; i++) {
        h = bw[i]
        if (!lpcde_local(dx:/h,px,nu,sx:*h,kernel,B=.,Lx=.,ex=.)) continue
        if (!lpcde_local((y:-grid[i]):/sy:/h,py,mu,sy*h,kernel,A=.,Ly=.,ey=.)) continue
        // Inclusive first-stage thresholds, followed by the full Y regression.
        P = J(n,rows(px),.)
        for (j=1; j<=rows(px); j++) P[.,j] = runningsum(Lx[j,.]')[last]
        D = Ly * P
        values[1,i] = ey' * D * ex
        if (!inference) continue
        rx = 1 :- rowsum(B :* Lx')
        ry = 1 :- rowsum(A :* Ly')
        // Explicitly refit unstable, high-leverage deletions.
        unstable = selectindex((rx:<1e-6) :| (ry:<1e-6))
        if (rows(unstable)) {
            rx[unstable] = ry[unstable] = J(rows(unstable),1,1)
        }
        lx = (Lx' * ex) :/ rx
        ly = (Ly' * ey) :/ ry
        // Deleting i affects every threshold at or above y[i] and both fits.
        tail = J(n,rows(py),.)
        for (j=1; j<=rows(py); j++) tail[.,j] = runningsum(Ly'[rev,j])[(n+1):-first]
        delta = B * D' - tail
        crossval = rowsum(A :* delta) - rowsum(B :* P) :+ 1
        values[2..(n+1),i] = values[1,i] :+ lx :* (delta * ey) + ly :* ((A*D - P)*ex + lx :* crossval)
        for (k=1; k<=rows(unstable); k++) {
            j = unstable[k]
            keep = selectindex((1::n):!=j)
            values[j+1,i] = .
            if (!lpcde_local(dx[keep,.]:/h,px,nu,sx:*h,kernel,Bj=.,Lxj=.,ej=.)) break
            if (!lpcde_local((y[keep]:-grid[i]):/sy:/h,py,mu,sy*h,kernel,Bj=.,Lyj=.,ej=.)) break
            ends = last[keep] - (last[keep]:>=j)
            cdf = runningsum(Lxj' * ex)[ends]
            values[j+1,i] = ey' * Lyj * cdf
        }
    }
    if (nonneg) values = values :* (values :>= 0)
    if (normalize) {
        mass = values * lpcde_trapezoids(grid)
        if (hasmissing(mass) | min(mass)<=0) printf("warning: nonpositive or unavailable density mass; affected normalized fits are missing\n")
        for (i=1; i<=rows(mass); i++) if (mass[i]<=0) mass[i]=.
        values = values :/ mass
        if (mass[1]>=.) values = J(rows(values),ng,.)
    }
    if (hasmissing(values)) printf("warning: unidentified estimates or jackknife standard errors are missing\n")
    cov = J(ng,ng,.)
    if (inference) {
        good = selectindex(colmissing(values) :== 0)'
        if (rows(good)) {
            centered = values[2..(n+1),good]
            centered = centered :- mean(centered)
            if (covflag == "diag") {
                for (i=1; i<=rows(good); i++) cov[good[i],good[i]] = (n-1)/n * sum(centered[.,i]:^2)
            }
            else cov[good,good] = (n-1)/n * (centered' * centered)
        }
    }
    return((values[1,.]',sqrt(diagonal(cov))))
}

real scalar lpcde_hermite(real scalar n, real scalar z)
{
    real scalar h0, h1, h2, i
    if (n == 0) return(1)
    if (n == 1) return(z)
    h0 = 1
    h1 = z
    for (i=2; i<=n; i++) {
        h2 = z*h1 - (i-1)*h0
        h0 = h1
        h1 = h2
    }
    return(h1)
}

real scalar lpcde_normal_dgps(real scalar x, real scalar v, real scalar mu, real scalar sd)
{
    real scalar z, order
    if (v == 0) return(normal((x - mu) / sd))
    z = (x - mu) / sd
    order = v - 1
    return(((-1)^order) * lpcde_hermite(order, z) * normalden(z) / (sd^v))
}

real scalar lpcde_minimize(real matrix terms, real scalar a, real scalar b, real scalar r, real scalar upper, real scalar lower)
{
    real scalar left, right, step, i
    real rowvector h
    real matrix loss
    left = log(max((lower,.001)))
    right = log(upper)
    for (step=1; step<=4; step++) {
        h = exp(lpcde_linspace(left,right,101))'
        loss = (terms[.,1] * (h:^a) + terms[.,2] * (h:^b)):^2 + terms[.,3] * (h:^(-r))
        i = order(colsum(loss)',1)[1]
        left = log(h[max((1,i-1))])
        right = log(h[min((101,i+1))])
    }
    return(max((lower,h[i])))
}

real colvector lpcde_bw_select(real colvector y, real matrix X, real rowvector x, real colvector grid,
    real scalar p, real scalar q, real scalar mu, real scalar nu, string scalar kernel, string scalar bwselect, real scalar regularize)
{
    real scalar n, d, ng, sy, sigma, a, b, r, base, xmin, upper, slope, k, j, t, h, bx, by, v, prob, attempt, common, i, term
    real rowvector sx
    real matrix dx, design, px, py, terms, B, A, Lx, Ly
    real colvector dy, points, beta, dist, floors, pilot, lower, shift, idx, ex, ey, wx, wy, valid, out, sorted, cumulative
    n = rows(y)
    d = cols(X)
    ng = rows(grid)
    sx = lpcde_colsd(X)
    sy = lpcde_sd(y)
    dx = (X :- x) :/ sx
    dy = (y :- mean(y)) :/ sy
    points = (grid :- mean(y)) :/ sy
    if (comb(d+q,q)>n | p+1>n) {
        printf("warning: insufficient rows for the local design. Using the full support.\n")
        upper = max((2,max(abs(dx)),max(dy)-min(points),max(points)-min(dy)))*1.01
        return(J(ng,1,upper))
    }
    design = (J(n,1,1),dx)
    beta = pinv(design) * dy
    sigma = sqrt(mean((dy - design*beta):^2))
    px = lpcde_exponents(d,q)
    py = lpcde_exponents(1,p)
    a = q+1-nu
    b = p+1-mu
    r = d+2*nu+max((2*mu-1,0))
    base = n^(-1/(2*min((a,b))+r))
    dist = rowmax(abs(dx))
    xmin = sort(dist,1)[min((n,20+rows(px)))]
    floors = J(ng,1,.)
    for (k=1; k<=ng; k++) floors[k] = max((xmin,sort(abs(dy:-points[k]),1)[min((n,21+p))]))*(1+1e-7)
    upper = max((2,max(dist),max(dy)-min(points),max(points)-min(dy)))*1.01
    pilot = rowmax((J(ng,1,base),floors))
    lower = floors:*regularize
    terms = J(ng,3,.)
    shift = -dx * beta[2..(d+1)]
    slope = 0
    for (j=1; j<=rows(px); j++) {
        if (sum(px[j,.]) != nu) continue
        term = 1
        for (i=1; i<=d; i++) if (px[j,i]) term = term * (-beta[i+1]/sx[i])^px[j,i]
        slope = slope + term
    }
    idx = order(dy,1)
    sorted = dy[idx]
    for (k=1; k<=ng; k++) {
        if (sigma <= 1e-10) break
        t = points[k]
        for (attempt=1; attempt<=2; attempt++) {
            h = (attempt==1 ? pilot[k] : upper)
            if (!lpcde_local(dx:/h,px,nu,sx:*h,kernel,B=.,Lx=.,ex=.)) continue
            if (!lpcde_local((dy:-t):/h,py,mu,h,kernel,A=.,Ly=.,ey=.)) continue
            break
        }
        if (attempt > 2) continue
        wx = Lx' * ex
        wy = Ly' * ey
        bx = (wx' * (shift:^(q+1))) * lpcde_normal_dgps(t,mu+q+1,beta[1],sigma)/lpcde_factorial(q+1)
        by = (wy' * ((dy:-t):^(p+1))) * slope * lpcde_normal_dgps(t,nu+p+1,beta[1],sigma)/lpcde_factorial(p+1)
        if (mu) {
            cumulative = runningsum(wy[idx])
            v = sum((sorted[2..n]-sorted[1..(n-1)]) :* cumulative[1..(n-1)]:^2) * lpcde_normal_dgps(t,1,beta[1],sigma)
        }
        else {
            prob = lpcde_normal_dgps(t,0,beta[1],sigma)
            v = prob*(1-prob)
        }
        terms[k,.] = (bx/h^a,by/h^b,v*sum(wx:^2)*h^r)
    }
    valid = (rowmissing(terms):==0) :& (terms[.,3]:>0)
    if (!min(valid)) printf("warning: Gaussian reference unavailable at some points. Using the pilot where needed.\n")
    if (bwselect=="imse-rot") {
        common = max(pilot)
        if (sum(valid)) common = lpcde_minimize(select(terms,valid),a,b,r,upper,max(lower))
        return(J(ng,1,common))
    }
    out = pilot
    for (k=1; k<=ng; k++) if (valid[k]) out[k] = lpcde_minimize(terms[k,.],a,b,r,upper,lower[k])
    return(out)
}


real scalar lpcde_critical(real matrix cov, real scalar level, real scalar reps)
{
    real scalar z
    real colvector se, good, s, extremes
    real matrix corr, U, Vt
    z = invnormal((1+level/100)/2)
    if (!reps) return(z)
    se = sqrt(diagonal(cov))
    good = selectindex((se:>0) :& (se:<.))
    if (rows(good)<2) return(z)
    corr = cov[good,good] :/ (se[good]*se[good]')
    svd(corr,U=.,s=.,Vt=.)
    extremes = rowmax(abs(rnormal(reps,rows(good),0,1) * (U :* sqrt(s)')'))
    return(max((z,lpcde_quantile(extremes,level/100))))
}

void lpcde_validate(real colvector y, real matrix X, real rowvector x, real colvector grid)
{
    if (lpcde_sd(y)<=0 | min(lpcde_colsd(X))<=0) _error(3498,"each variable must have positive sample standard deviation")
    if (!rows(grid) | hasmissing(x)) _error(3498,"invalid evaluation grid or xeval()")
}

real matrix lpcde_select_result(real matrix out, string scalar rgrid_name, string scalar rindex_name)
{
    real scalar i
    real colvector rvals, sel
    if (rgrid_name != "") {
        rvals = lpcde_nonmissing(st_data(., rgrid_name))
        if (!rows(rvals)) _error(3498,"empty reporting subset")
        sel = J(rows(rvals), 1, .)
        for (i=1; i<=rows(rvals); i++) sel[i] = order(abs(out[., 1] :- rvals[i]), 1)[1]
        return(out[sel, .])
    }
    if (rindex_name != "") {
        rvals = lpcde_nonmissing(st_data(., rindex_name))
        if (!rows(rvals)) _error(3498,"empty reporting subset")
        sel = J(rows(rvals), 1, .)
        if (any(rvals :!= floor(rvals)) | min(rvals)<1 | max(rvals)>rows(out)) _error(3498,"invalid rindex()")
        sel = rvals
        return(out[sel, .])
    }
    return(out)
}

void lpcde_stata_run(string scalar varlist, string scalar touse, string scalar grid_name, string scalar rgrid_name, string scalar rindex_name,
    string scalar bw_name, real scalar has_bw, real scalar bw_is_var, real scalar bw_scalar, real scalar has_xeval,
    real scalar ng, string scalar gridspacing, real scalar p, real scalar q, real scalar prbc, real scalar qrbc,
    real scalar mu, real scalar nu, real scalar rbc, string scalar kernel, string scalar bwselect, string scalar covflag,
    real scalar nonneg, real scalar normalize, real scalar level, real scalar reps)
{
    real scalar j
    real matrix data, x_raw, out
    real colvector y_raw, y_grid, bw, nh, sel, bwdata
    real matrix fit, fit_rbc, cov, cov_rbc
    real scalar z
    real rowvector x_eval
    data = st_data(., varlist, touse)
    y_raw = data[., 1]
    x_raw = data[., 2..cols(data)]
    if (has_xeval) x_eval = st_matrix(st_local("xmat"))
    else {
        x_eval = J(1, cols(x_raw), .)
        for (j=1; j<=cols(x_raw); j++) x_eval[j] = lpcde_quantile(x_raw[., j], .5)
    }
    if (grid_name != "") y_grid = lpcde_nonmissing(st_data(., grid_name))
    else y_grid = lpcde_default_grid(y_raw, ng, gridspacing)
    lpcde_validate(y_raw,x_raw,x_eval,y_grid)
    if (has_bw) {
        if (bw_is_var) {
            bwdata = st_data(.,bw_name)
            if (grid_name != "") {
                if (any((bwdata:<.) :!= (st_data(.,grid_name):<.))) _error(3498,"bandwidths must align with grid entries")
            }
            bw = lpcde_nonmissing(bwdata)
            if (rows(bw)!=rows(y_grid) | min(bw)<=0) _error(3498,"supply one positive bandwidth per grid point")
        }
        else bw = J(rows(y_grid),1,bw_scalar)
    }
    else bw = lpcde_bw_select(y_raw,x_raw,x_eval,y_grid,p,q,mu,nu,kernel,bwselect,1)
    nh = lpcde_counts(y_raw,x_raw,x_eval,y_grid,bw)
    if (min(nh)<=5) printf("warning: some joint windows contain five or fewer observations\n")
    fit = lpcde_fit(x_raw,y_raw,x_eval,y_grid,bw,p,q,mu,nu,kernel,covflag,nonneg,normalize,cov=.)
    if (rbc & (prbc != p | qrbc != q)) {
        fit_rbc = lpcde_fit(x_raw,y_raw,x_eval,y_grid,bw,prbc,qrbc,mu,nu,kernel,covflag,nonneg,normalize,cov_rbc=.)
    }
    else {
        fit_rbc = fit
        cov_rbc = cov
    }
    out = (y_grid,bw,nh,fit[.,1],fit_rbc[.,1],fit[.,2],fit_rbc[.,2],J(rows(y_grid),2,.),(1::rows(y_grid)))
    out = lpcde_select_result(out,rgrid_name,rindex_name)
    sel = out[.,10]
    cov_rbc = cov_rbc[sel,sel]
    z = lpcde_critical(cov_rbc,level,reps)
    out[.,8] = out[.,5] - z:*out[.,7]
    out[.,9] = out[.,5] + z:*out[.,7]
    st_matrix(st_local("covmat"),cov[sel,sel])
    st_matrix(st_local("rbcmat"),cov_rbc)
    st_matrix(st_local("resmat"), out)
}

void lpcde_stata_bw_run(string scalar varlist, string scalar touse, string scalar grid_name, string scalar rgrid_name, string scalar rindex_name,
    real scalar has_xeval, real scalar ng, string scalar gridspacing, real scalar p, real scalar q, real scalar mu, real scalar nu,
    string scalar kernel, string scalar bwselect, real scalar regularize)
{
    real scalar j
    real matrix data, x_raw, out
    real colvector y_raw, y_grid, bw
    real rowvector x_eval
    data = st_data(., varlist, touse)
    y_raw = data[., 1]
    x_raw = data[., 2..cols(data)]
    if (has_xeval) x_eval = st_matrix(st_local("xmat"))
    else {
        x_eval = J(1, cols(x_raw), .)
        for (j=1; j<=cols(x_raw); j++) x_eval[j] = lpcde_quantile(x_raw[., j], .5)
    }
    if (grid_name != "") y_grid = lpcde_nonmissing(st_data(., grid_name))
    else y_grid = lpcde_default_grid(y_raw,ng,gridspacing)
    lpcde_validate(y_raw,x_raw,x_eval,y_grid)
    bw = lpcde_bw_select(y_raw,x_raw,x_eval,y_grid,p,q,mu,nu,kernel,bwselect,regularize)
    out = (y_grid,bw,lpcde_counts(y_raw,x_raw,x_eval,y_grid,bw),(1::rows(y_grid)))
    out = lpcde_select_result(out, rgrid_name, rindex_name)
    st_matrix(st_local("resmat"), out)
}

end
