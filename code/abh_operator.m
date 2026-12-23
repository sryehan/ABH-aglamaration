function O = abh_operator(P)
% ABH_OPERATOR  Staggered-grid discretisation of the convected linear acoustic
% equations with viscothermal cavities and a matched absorbing layer.
%   C  (d/dt + s + U d/dx) p + du/dx + dv/dy = source
%   rho(d/dt + s + U d/dx + dU/dx) u + dp/dx = 0
%   rho(d/dt + s + U d/dx) v + dp/dy = 0
% s(x) (absorbing layer) damps p, u AND v.  U acts in the main channel only; the
% normal velocity on a cavity mouth is not convected (no slip at the wall).
% The same matrices are used by the time- and frequency-domain solvers.
G = abh_geometry(P); O.G = G; dx = P.dx; T = G.type; nx = G.nx; ny = G.ny;
[re,Ce] = slit_fluid(P,P.w,P.d); C0 = 1/(P.rho0*P.c0^2);
Ip = zeros(nx,ny); f = T>0; np = nnz(f); Ip(f) = 1:np;
fu = f(1:end-1,:) & f(2:end,:); Iu = zeros(nx-1,ny); nu = nnz(fu); Iu(fu) = 1:nu;  % face i+1/2
fv = f(:,1:end-1) & f(:,2:end);                                                % face j+1/2
Iv = zeros(nx,ny-1); nv = nnz(fv); Iv(fv) = 1:nv;
[iu,ju] = find(fu); [iv,jv] = find(fv); [ip,jp] = find(f);
L = @(I,i,j) I(sub2ind(size(I),i,j));
O.Gx = sparse([1:nu 1:nu],[L(Ip,iu+1,ju);L(Ip,iu,ju)],[ones(nu,1);-ones(nu,1)]/dx,nu,np);
O.Gy = sparse([1:nv 1:nv],[L(Ip,iv,jv+1);L(Ip,iv,jv)],[ones(nv,1);-ones(nv,1)]/dx,nv,np);
% material data (complex: slit-equivalent fluid at the working frequency)
tp = T(f); tu = max(L(T,iu,ju),L(T,iu+1,ju));
O.Cp = C0*ones(np,1); O.Cp(tp==2) = Ce;
O.Ru = P.rho0*ones(nu,1); O.Ru(tu==2) = re;
t1 = L(T,iv,jv); t2 = L(T,iv,jv+1);
O.Rv = ((t1==1)+(t2==1))/2*P.rho0 + ((t1==2)+(t2==2))/2*re;
% absorbing layer, quadratic, same s for the three fields
s0 = 3*P.c0*log(1e4)/(2*P.Lpml);
sg = @(x) s0*(max(0,max(P.Lpml-x, x-(P.Lx-P.Lpml)))/P.Lpml).^2;
O.sp = sg((ip-.5)*dx); O.su = sg(iu*dx); O.sv = sg((iv-.5)*dx);
% convection, third-order upwind-biased, main channel only
O.Kp = conv(Ip,T==1,G.U(:)); Uf = (G.U(1:end-1)+G.U(2:end))/2;
O.Ku = conv(Iu,T(1:end-1,:)==1 & T(2:end,:)==1 & fu, Uf(:));
% u*dU/dx (stretching by the converging flow) keeps u = grad(phi); v*dU/dy is omitted
if P.U0>0 && P.gridflow
  dU = diff(G.U(:))/dx; chu = L(T,iu,ju)==1 & L(T,iu+1,ju)==1;
  O.Ku = O.Ku + spdiags(dU(iu).*chu,0,nu,nu);
end
O.Kv = conv(Iv,T(:,1:end-1)==1 & T(:,2:end)==1, G.U(:));
O.Ip=Ip; O.Iu=Iu; O.Iv=Iv; O.np=np; O.nu=nu; O.nv=nv;
is = round(P.xs/dx); O.src = zeros(np,1); O.src(Ip(is,1:G.jh(is))) = 1;
  function K = conv(I,ch,U)
    n = nnz(I); K = sparse(n,n); if P.U0==0 || P.gridflow==0, return, end
    I(~ch) = 0; [i,j] = find(I); m = size(I,1); r = L(I,i,j);
    g = @(s) nb(I,i+s,j,m); a = g(-1); b = g(-2); c = g(1);
    full3 = a>0 & b>0 & c>0; up = a>0 & ~full3; q = U(i)/dx;
    rr = [r(full3);r(full3);r(full3);r(full3);r(up);r(up)];
    cc = [c(full3);r(full3);a(full3);b(full3);r(up);a(up)];
    vv = [q(full3)/3;q(full3)/2;-q(full3);q(full3)/6;q(up);-q(up)];
    K = sparse(rr,cc,vv,n,n);
  end
  function z = nb(I,i,j,m)
    z = zeros(size(i)); ok = i>=1 & i<=m; z(ok) = I(sub2ind(size(I),i(ok),j(ok)));
  end
end
