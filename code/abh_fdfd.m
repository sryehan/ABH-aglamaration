function S = abh_fdfd(P)
% ABH_FDFD  Time-harmonic solution on the finite-difference grid (sparse LU).
% Without flow the velocities are eliminated and the scheme is identical to the
% time-domain one.  With flow the channel field is written with a velocity
% potential, p = -rho(i*w+s+U d/dx)phi, (u,v) = grad(phi), the cavities keep p.
O = abh_operator(P); w = P.w; np=O.np; nu=O.nu; nv=O.nv;
dg = @(a) spdiags(a,0,numel(a),numel(a));
ku = 1./(O.Ru.*(1i*w+O.su)); kv = 1./(O.Rv.*(1i*w+O.sv));
if P.U0 == 0 || P.gridflow == 0
  p = (dg(O.Cp.*(1i*w+O.sp)) + O.Gx.'*dg(ku)*O.Gx + O.Gy.'*dg(kv)*O.Gy)\O.src;
  u = -ku.*(O.Gx*p); v = -kv.*(O.Gy*p);
else
  T = O.G.type; ch = T(T>0)==1;                       % channel cells
  gp = 1i*w./(1i*w+O.sp); gu = 1i*w./(1i*w+O.su);     % 1/(1+s/(i*w)), stretched x
  Om = 1i*w*speye(np) + dg(gp)*O.Kp;                  % i*w + U d/dx
  Pm = -P.rho0*dg(double(ch))*Om*dg(double(ch)) + dg(double(~ch));  % unknowns -> p
  [iv,jv] = find(O.Iv>0); s = size(T);
  inner = T(sub2ind(s,iv,jv))==1 & T(sub2ind(s,iv,jv+1))==1;
  [iu,ju] = find(O.Iu>0);
  innu = T(sub2ind(s,iu,ju))==1 & T(sub2ind(s,iu+1,ju))==1;
  % channel faces: grad(phi);  cavity and mouth faces: momentum equation
  Vx = dg(innu.*gu)*O.Gx - dg((~innu).*ku)*O.Gx*Pm;
  Vy = dg(inner.*1)*O.Gy - dg((~inner).*kv)*O.Gy*Pm;
  A = dg(O.Cp)*Om*Pm - dg(gp)*O.Gx.'*Vx - O.Gy.'*Vy;
  X = A\O.src; p = Pm*X; u = Vx*X; v = Vy*X;
end
S = abh_fields(P,O,p,u,v);
end
