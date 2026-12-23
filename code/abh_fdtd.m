function [S, rec] = abh_fdtd(P, tend, xprobe, tsnap)
% ABH_FDTD  Time-domain solution with a pure sine source.
%   No flow : staggered leap-frog, absorbing layer on p, u AND v.
%   Flow    : same spatial scheme (linearised Euler form), classical 4th-order
%             Runge-Kutta.  (Leap-frog with explicit upwind convection, as used in
%             the January codes, amplifies grid-scale waves in long runs.)
%   tsnap: times (s) at which the whole pressure field is kept in rec.snap.
%   Complex amplitudes at f0: projection over the last 4 periods.
O = abh_operator(P); w = P.w; flow = P.U0>0 && P.gridflow;
if flow, dt = 1.2*P.dx/P.c0/sqrt(2); else, dt = 0.6*P.dx/P.c0; end
nper = ceil(1/P.f0/dt); dt = 1/P.f0/nper; nt = ceil(tend/dt/nper)*nper;
cp = real(O.Cp); ru = real(O.Ru); rv = real(O.Rv);
ap = O.sp - w*imag(O.Cp)./cp; au = O.su - w*imag(O.Ru)./ru; av = O.sv - w*imag(O.Rv)./rv;
np = O.np; nu = O.nu; nv = O.nv; dg = @(a) spdiags(a,0,numel(a),numel(a));
ipr = []; rec.t = (1:nt)*dt;
if nargin>2, ipr = O.Ip(sub2ind(size(O.Ip),round(xprobe/P.dx),ones(size(xprobe)))); end
rec.p = zeros(numel(ipr),nt); ks = []; if nargin>3, ks = round(tsnap/dt); rec.snap = nan([size(O.Ip) numel(ks)]); end
if flow
  M = [-dg(ap)-O.Kp, dg(1./cp)*O.Gx.', dg(1./cp)*O.Gy.';
       -dg(1./ru)*O.Gx, -dg(au)-O.Ku, sparse(nu,nv);
       -dg(1./rv)*O.Gy, sparse(nv,nu), -dg(av)-O.Kv];
  b = [O.src./cp; zeros(nu+nv,1)]; z = zeros(np+nu+nv,1); Z = z;
  for n = 1:nt
    t = (n-1)*dt; sm = sin(w*(t+dt/2));
    k1 = M*z + b*sin(w*t); k2 = M*(z+dt/2*k1) + b*sm;
    k3 = M*(z+dt/2*k2) + b*sm; k4 = M*(z+dt*k3) + b*sin(w*(t+dt));
    z = z + dt/6*(k1+2*k2+2*k3+k4);
    if ~isempty(ipr), rec.p(:,n) = z(ipr); end; for q = find(ks==n), F = nan(size(O.Ip)); F(O.Ip>0) = z(1:np); rec.snap(:,:,q) = F; end
    if n > nt-4*nper, Z = Z + z*exp(-1i*w*n*dt); end
  end
  P1 = Z(1:np); U1 = Z(np+1:np+nu); V1 = Z(np+nu+1:end);
else
  f1 = @(a) (1-a*dt/2)./(1+a*dt/2); f2 = @(a,r) dt./r./(1+a*dt/2);
  Ap=f1(ap); Bp=f2(ap,cp); Au=f1(au); Bu=f2(au,ru); Av=f1(av); Bv=f2(av,rv);
  p = zeros(np,1); u = zeros(nu,1); v = zeros(nv,1); P1=p; U1=u; V1=v; Dx=O.Gx.'; Dy=O.Gy.';
  for n = 1:nt
    u = Au.*u - Bu.*(O.Gx*p); v = Av.*v - Bv.*(O.Gy*p);
    p = Ap.*p + Bp.*(Dx*u + Dy*v + O.src*sin(w*(n-.5)*dt));
    if ~isempty(ipr), rec.p(:,n) = p(ipr); end; for q = find(ks==n), F = nan(size(O.Ip)); F(O.Ip>0) = p; rec.snap(:,:,q) = F; end
    if n > nt-4*nper
      P1 = P1 + p*exp(-1i*w*n*dt); U1 = U1 + u*exp(-1i*w*(n-.5)*dt); V1 = V1 + v*exp(-1i*w*(n-.5)*dt);
    end
  end
end
q = 2/(4*nper)*1i;  rec.dt = dt; rec.nt = nt;
S = abh_fields(P,O,q*P1,q*U1,q*V1);
end
