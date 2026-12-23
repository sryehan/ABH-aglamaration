function S = abh_fields(P,O,p,u,v)
% Map solution vectors to grid arrays, normalise by the incident wave
% (unit pressure amplitude arriving at the ABH inlet) and get R, T.
G = O.G; S.G = G; S.P = P;
S.p = nan(size(O.Ip)); S.p(O.Ip>0) = p; S.u = zeros(size(O.Iu)); S.u(O.Iu>0) = u;
S.v = zeros(size(O.Iv)); S.v(O.Iv>0) = v;
M = P.gridflow*P.U0/P.c0; k0 = P.w/P.c0; kp = k0/(1+M); km = k0/(1-M);
pm = @(i) mean(S.p(i,1:G.jh(i)));                    % plane-wave part
x = G.x; xb = P.xa+P.L+(P.ht<P.R)*P.Lout;
a = fitpm(find(x>P.xs+0.03 & x<P.xa-0.04), P.xa);
b = fitpm(find(x>xb+0.04 & x<P.Lx-P.Lpml-0.01), xb);
S.R = abs(a(2)/a(1))^2*((1-M)/(1+M))^2; S.T = abs(b(1)/a(1))^2; S.A = 1-S.R-S.T;
S.p = S.p/a(1); S.u = S.u/a(1); S.v = S.v/a(1); S.Rout = abs(b(2)/b(1));
  function c = fitpm(ii,xr)
    ii = ii(1:4:end); y = arrayfun(pm,ii).'; X = (x(ii)-xr).';
    c = [exp(-1i*kp*X) exp(1i*km*X)]\y;
  end
end
