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
if isfield(P,'cav') && strcmp(P.cav,'hilbert'), G = hilbert(G); return, end
nd = round(P.d/dx);
for b = 1:P.N
  i0 = round((G.xc(b)-P.d/2)/dx)+1; ii = i0:i0+nd-1;
  jw = max(jh(ii));                                   % mouth of the cavity
  jb = jw + round(G.D(b)/dx);
  for i = ii, T(i,jh(i)+1:min(jb,ny)) = 2; end
end
G.type = T; G.nx = nx; G.ny = ny; G.jh = jh;
G.U = P.gridflow*P.U0*P.R./G.hs;                      % quasi-1D channel velocity
  function G = hilbert(G)
    % Fractal cavities: a slit of width P.d folded along two stacked Hilbert curves of
    % order 2 (4 x 8 nodes, node pitch P.a).  P.Lam must be 4*P.a.  Path length: 31*P.a.
    c = [0 0;0 1;1 1;1 0;2 0;3 0;3 1;2 1;2 2;3 2;3 3;2 3;1 3;1 2;0 2;0 3]; c = [c; c(:,1) c(:,2)+4];
    n = round(P.d/dx); a = round(P.a/dx); wl = max(1,round((P.a-P.d)/2/dx));
    if P.Nc > 0, g = min((1:P.N)/P.Nc,1); else, g = linspace(0,1,P.N).^P.m; end
    g = P.gmin+(1-P.gmin)*g; ny = max(jh)+8*a+2*wl+2; T = zeros(nx,ny); for i = 1:nx, T(i,1:jh(i)) = 1; end
    for b = 1:P.N
      i0 = round((P.xa+(b-1)*P.Lam)/dx)+wl; jb = max(jh(i0+(1:4*a)-wl))+wl;
      for i = i0+(1:n), T(i,jh(i)+1:jb+1) = 2; end    % mouth
      m = max(2,round(g(b)*32));
      for q = 1:m
        T(i0+c(q,1)*a+(1:n),jb+c(q,2)*a+(1:n)) = 2;
        if q>1, u = sort(c([q-1 q],1)); v = sort(c([q-1 q],2)); T(i0+u(1)*a+1:i0+u(2)*a+n,jb+v(1)*a+1:jb+v(2)*a+n) = 2; end
      end
    end
    G.D = g*31*P.a; G.y = ((1:ny)-.5)*dx; G.type = T; G.nx = nx; G.ny = ny; G.jh = jh; G.U = P.gridflow*P.U0*P.R./G.hs;
  end
end
