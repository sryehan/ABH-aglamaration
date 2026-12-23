function G = abh_geometry(P)
% ABH_GEOMETRY  Cell mask of the upper half of the symmetric 2-D duct.
%   y = 0 is the symmetry axis.  G.type : 0 solid, 1 main channel, 2 cavity.
dx = P.dx; nx = round(P.Lx/dx);
G.x = ((1:nx)-0.5)*dx;  xa = P.xa;
xb = xa + P.L; xt = xa + P.Nc*P.Lam;
h = P.R*ones(1,nx);
if P.ht < P.R
  s = min(max((G.x-xa)/(xt-xa),0),1);                 % smooth contraction
  h = P.R + (P.ht-P.R)*(1-cos(pi*s))/2;
  s = min(max((G.x-xb)/P.Lout,0),1);                  % smooth diffuser
  k = G.x > xb;  h(k) = P.ht + (P.R-P.ht)*(1-cos(pi*s(k)))/2;
end
jh = max(1,round(h/dx)); G.h = jh*dx; G.hs = h;
% cavity depths
if P.N > 0
  if P.Nc > 0   % graded in the converging part, constant in the throat
    xi = min((1:P.N)/P.Nc,1);
  else
    xi = linspace(0,1,P.N);
  end
  G.D = P.d + (P.Dmax-P.d)*xi.^P.m;
else, G.D = []; end
G.xc = xa + ((1:P.N)-0.5)*P.Lam;                      % cavity centres
ny = round((P.R + max([G.D 0]))/dx) + 2; G.y = ((1:ny)-0.5)*dx;
T = zeros(nx,ny);
for i = 1:nx, T(i,1:jh(i)) = 1; end
nd = round(P.d/dx);
for b = 1:P.N
  i0 = round((G.xc(b)-P.d/2)/dx)+1; ii = i0:i0+nd-1;
  jw = max(jh(ii));                                   % mouth of the cavity
  jb = jw + round(G.D(b)/dx);
  for i = ii, T(i,jh(i)+1:min(jb,ny)) = 2; end
end
G.type = T; G.nx = nx; G.ny = ny; G.jh = jh;
G.U = P.gridflow*P.U0*P.R./G.hs;                      % quasi-1D channel velocity
end
