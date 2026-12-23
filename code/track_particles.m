function R = track_particles(S, P0, dp, rhop, x0, y0, t0, tend, opt)
% TRACK_PARTICLES  Lagrangian tracking in U(x)+Re(u*exp(i w t)), RK4.
%   dv/dt = (u_gas - v)/tau : Stokes drag with Cunningham slip and nothing else.
%   There is NO particle-particle attraction.  P0: incident amplitude (Pa).
%   dp may be a vector (one diameter per particle); t0 = release times.
if nargin<9, opt = struct; end
P = S.P; w = P.w; dx = P.dx; np = numel(x0);
x0=x0(:).'; y0=y0(:).'; t0=t0(:).'; if isscalar(dp), dp = dp*ones(1,np); end; dp=dp(:).';
if isscalar(t0), t0 = t0*ones(1,np); end
Cc = 1 + 2*66e-9./dp.*(1.257+0.4*exp(-0.55*dp/66e-9));
tau = rhop*dp.^2.*Cc/(18*P.mu);  R.tau = tau;
nx = S.G.nx; [~,ny] = size(S.u);
uu = P0*S.u; vv = P0*[zeros(nx,1) S.v]; ny2 = size(vv,2);
Ux = S.G.U(:)*(P.U0>0); hs = S.G.hs(:); dh = gradient(hs,dx);
dt = 1/P.f0/120; if any(tau < dt*1.2), dt = min(tau)*0.8; end
nt = ceil(tend/dt); ns = max(1,round(1/P.f0/24/dt)); m = floor(nt/ns)+1;
R.t = zeros(m,1); R.x = nan(m,np); R.y = nan(m,np); R.vx = nan(m,np); R.ug = nan(m,np);
X = x0; Y = y0; alive = true(1,np);
[Vx,Vy] = gas(X,Y,t0); k = 0;
for n = 0:nt
  t = n*dt;
  if mod(n,ns)==0
    k=k+1; R.t(k)=t; on = alive & t>=t0; g = gas(X,Y,t);
    R.x(k,on)=X(on); R.y(k,on)=Y(on); R.vx(k,on)=Vx(on); R.ug(k,on)=g(on);
  end
  on = double(alive & t>=t0-1e-12);
  [a1,b1,c1,d1] = rhs(X,Y,Vx,Vy,t);
  [a2,b2,c2,d2] = rhs(X+dt/2*a1,Y+dt/2*b1,Vx+dt/2*c1,Vy+dt/2*d1,t+dt/2);
  [a3,b3,c3,d3] = rhs(X+dt/2*a2,Y+dt/2*b2,Vx+dt/2*c2,Vy+dt/2*d2,t+dt/2);
  [a4,b4,c4,d4] = rhs(X+dt*a3,Y+dt*b3,Vx+dt*c3,Vy+dt*d3,t+dt);
  X=X+on.*dt.*(a1+2*a2+2*a3+a4)/6; Y=Y+on.*dt.*(b1+2*b2+2*b3+b4)/6;
  Vx=Vx+on.*dt.*(c1+2*c2+2*c3+c4)/6; Vy=Vy+on.*dt.*(d1+2*d2+2*d3+d4)/6;
  alive = alive & X>2*dx & X<P.Lx-P.Lpml & abs(Y)<interp1q1(hs,X);
end
R.alive = alive; R.x=R.x(1:k,:); R.y=R.y(1:k,:); R.vx=R.vx(1:k,:); R.ug=R.ug(1:k,:); R.t=R.t(1:k);
  function [a,b,c,d] = rhs(x,y,vx,vy,t)
    [ug,vg] = gas(x,y,t); a = vx; b = vy; c = (ug-vx)./tau; d = (vg-vy)./tau;
  end
  function [ug,vg] = gas(x,y,t)
    sy = sign(y); ya = abs(y); e = exp(1i*w*t);
    fx = min(max(x/dx,1),nx-1.001); fy = min(max(ya/dx+.5,1),ny-.001);
    ug = real(bil(uu,fx,fy).*e);
    fx2 = min(max(x/dx+.5,1),nx-.001); fy2 = min(max(ya/dx+1,1),ny2-.001);
    vg = real(bil(vv,fx2,fy2).*e).*sy;
    U = interp1q1(Ux,x); ug = ug + U; vg = vg + U.*y./interp1q1(hs,x).*interp1q1(dh,x);
  end
  function z = interp1q1(f,x)
    q = min(max(x/dx+.5,1),nx-.001); i = floor(q); r = q-i; z = f(i).'.*(1-r)+f(i+1).'.*r;
  end
  function z = bil(F,a,b)
    i=floor(a); j=floor(b); r=a-i; s=b-j; n1=size(F,1); q=i+(j-1)*n1;
    z = reshape(F(q),1,[]).*(1-r).*(1-s)+reshape(F(q+1),1,[]).*r.*(1-s)+reshape(F(q+n1),1,[]).*(1-r).*s+reshape(F(q+n1+1),1,[]).*r.*s;
  end
end
