function A = agglomerate(S, P0, load_gm3, opt)
% AGGLOMERATE  Particles in the acoustic field S; two particles merge ONLY when
% their surfaces really touch.  There is no attraction and no radiation force.
%   A = agglomerate(S, P0, load_gm3)      P0 incident amplitude (Pa), load in g/m3
%   Forces : Stokes drag with Cunningham slip.
%   Aerosol: log-normal diameters, evenly spread in space at t = 0 over the upper
%            half of the duct (0 to 0.95 R; the field is symmetric) and over
%            opt.nper acoustic periods of travel; a thin sheet, periodic in z,
%            whose thickness is set by the mass load.
%   Contact: closest approach inside each time step (straight relative path).
%   Every contact is counted as sticking (collision efficiency 1: upper bound).
% Output: A.eta    number reduction of the particles that leave the array (%)
%         A.lost   particles that reached a wall or a cavity (%)
%         A.d43    volume-weighted mean diameter at the outlet (um), A.d43in inlet
%         A.xhit   axial position of every contact (m, from the array inlet)
if nargin < 4, opt = struct; end
def = struct('n',40000,'dg',2e-6,'sg',1.6,'nper',2,'ymax',.95,'seed',1,'rhop',600,'steps',240);
f = fieldnames(def); for i = 1:numel(f), if ~isfield(opt,f{i}), opt.(f{i}) = def.(f{i}); end, end
P = S.P; dx = P.dx; w = P.w; N = opt.n;
if exist('OCTAVE_VERSION','builtin'), rand('twister',opt.seed); randn('twister',opt.seed); else, rng(opt.seed); end
% --- initial aerosol
d = opt.dg*exp(log(opt.sg)*randn(1,N));
while any(d<.5e-6 | d>12e-6), k = d<.5e-6 | d>12e-6; d(k) = opt.dg*exp(log(opt.sg)*randn(1,sum(k))); end
Lx = opt.nper*P.U0/P.f0; Ly = opt.ymax*P.R; xs = P.xa-.03; xo = P.xa+P.L+.01;
Lz = sum(opt.rhop*pi/6*d.^3)/(load_gm3*1e-3)/(Lx*Ly); A.Lz = Lz;
if Lz < 2*max(d), warning('sheet thinner than two particles: use more particles or fewer periods'); end
x = xs-Lx*rand(1,N); y = Ly*rand(1,N); z = Lz*rand(1,N);
u = P.U0*ones(1,N); v = zeros(1,N); m = ones(1,N);    % m: primary particles inside
st = zeros(1,N);                                      % 0 flying, 1 out, 2 lost, 3 merged
tau = relax(d); A.din = d; A.numberdensity = N/(Lx*Ly*Lz);
% --- field
nx = size(S.u,1); uu = P0*S.u; vv = P0*[zeros(nx+1,1) S.v]; n1 = size(uu,1); n2 = size(vv,1);
hs = S.G.hs(:); Ux = S.G.U(:); dh = gradient(hs,dx);
dt = 1/P.f0/opt.steps; t = rand/P.f0; xhit = []; cs = 64e-6;  % cs: side of the search cells
while any(st==0)
  g = find(st==0); X=x(g); Y=y(g); a=u(g); b=v(g); T=tau(g);
  [ug,vg] = gas(X,Y,t); e = exp(-dt/2./T);
  am = ug+(a-ug).*e; bm = vg+(b-vg).*e;               % half step, then full step
  [ug,vg] = gas(X+dt/4*(a+am),Y+dt/4*(b+bm),t+dt/2); E = e.^2; q = T.*(1-E);
  x(g) = X+ug*dt+(a-ug).*q;  y(g) = Y+vg*dt+(b-vg).*q;
  u(g) = ug+(a-ug).*E;       v(g) = vg+(b-vg).*E;     t = t+dt;
  hit = contacts(g,X,Y);
  for h = 1:size(hit,2)                               % merge: conserve mass and momentum
    i = hit(1,h); j = hit(2,h); if st(i)||st(j), continue, end
    p = d(i)^3; q = d(j)^3; r = p+q;
    x(i)=(p*x(i)+q*x(j))/r; y(i)=(p*y(i)+q*y(j))/r; u(i)=(p*u(i)+q*u(j))/r; v(i)=(p*v(i)+q*v(j))/r;
    d(i)=r^(1/3); tau(i)=relax(d(i)); m(i)=m(i)+m(j); m(j)=0; st(j)=3; xhit(end+1)=x(i)-P.xa; %#ok<AGROW>
  end
  g = g(st(g)==0); st(g(x(g)>=xo)) = 1;
  g = g(st(g)==0); st(g(abs(y(g))>=interp(hs,x(g)) | x(g)<2*dx)) = 2;
end
out = st==1; A.primaries_out = sum(m(out)); A.particles_out = sum(out); A.contacts = numel(xhit);
A.eta = 100*(1-A.particles_out/max(A.primaries_out,1)); A.lost = 100*sum(m(st==2))/N;
A.inagg = 100*sum(m(out & m>1))/max(A.primaries_out,1); A.largest = max(m(out));
A.d43 = sum(d(out).^4)/sum(d(out).^3)*1e6; A.d43in = sum(A.din.^4)/sum(A.din.^3)*1e6;
A.xhit = xhit; A.dout = d(out); A.mout = m(out); A.P0 = P0; A.load = load_gm3;
  function hit = contacts(g,X,Y)
    % closest approach inside the step, for all pairs in the same or in adjacent cells
    X1 = x(g); Y1 = y(g); Z = z(g); D = d(g); hit = zeros(2,0); n = numel(g);
    cx = floor((X1-min(X1))/cs)+2; cy = floor((Y1-min(Y1))/cs)+2; nc = max(cx)+1; id = cx+(cy-1)*nc;
    [ids,o] = sort(id); cnt = accumarray(ids(:),1,[nc*(max(cy)+1) 1]).'; first = cumsum([1 cnt(1:end-1)]);
    for off = [0 1 nc-1 nc nc+1]
      j0 = first(ids+off); nj = cnt(ids+off); if off==0, j0 = 1:n; nj = first(ids)+nj-j0; end
      k = 1:n; r = double(off==0); k = k(nj>r);
      while ~isempty(k)
        i = o(k); j = o(j0(k)+r); rc = (D(i)+D(j))/2; dz = Z(j)-Z(i); dz = dz-Lz*round(dz/Lz);
        c = abs(dz)<rc; i = i(c); j = j(c); rc = rc(c); dz = dz(c);
        ax = X(j)-X(i); ay = Y(j)-Y(i); bx = X1(j)-X1(i)-ax; by = Y1(j)-Y1(i)-ay;
        s = min(max(-(ax.*bx+ay.*by)./max(bx.^2+by.^2,1e-60),0),1);
        c = (ax+s.*bx).^2+(ay+s.*by).^2+dz.^2 < rc.^2; hit = [hit [g(i(c)); g(j(c))]]; %#ok<AGROW>
        r = r+1; k = k(nj(k)>r);
      end
    end
  end
  function T = relax(D)
    T = opt.rhop*D.^2.*(1+2*66e-9./D.*(1.257+.4*exp(-.55*D/66e-9)))/(18*P.mu);
  end
  function [ug,vg] = gas(X,Y,t)
    e1 = exp(1i*w*t); ya = abs(Y); U = interp(Ux,X);
    ug = real(bil(uu,n1,X/dx,ya/dx+.5)*e1)+U;
    vg = real(bil(vv,n2,X/dx+.5,ya/dx+1)*e1).*(1-2*(Y<0))+U.*Y./interp(hs,X).*interp(dh,X);
  end
  function r = interp(f1,X)
    q1 = min(max(X/dx+.5,1),numel(f1)-.001); i1 = floor(q1); r1 = q1-i1; r = f1(i1).'.*(1-r1)+f1(i1+1).'.*r1;
  end
  function r = bil(F,nr,a1,b1)
    a1=min(max(a1,1),nr-.001); b1=min(max(b1,1),size(F,2)-.001); i1=floor(a1); j1=floor(b1); a1=a1-i1; b1=b1-j1; q1=i1+(j1-1)*nr;
    r = reshape(F(q1),1,[]).*(1-a1).*(1-b1)+reshape(F(q1+1),1,[]).*a1.*(1-b1)+reshape(F(q1+nr),1,[]).*(1-a1).*b1+reshape(F(q1+nr+1),1,[]).*a1.*b1;
  end
end
