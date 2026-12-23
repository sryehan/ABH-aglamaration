function [R,T] = abh_tmm(P)
% ABH_TMM  Planar transfer-matrix model of the straight silencer without flow:
% point side branches (two slits per pitch, upper and lower wall), plane waves.
if ~isfield(P,'dl'), P.dl = 0; end                    % optional end correction (m)
G = abh_geometry(P); [re,Ce] = slit_fluid(P,P.w,P.d); Z0 = P.rho0*P.c0; k0 = P.w/P.c0;
c = cos(k0*P.Lam/2); s = sin(k0*P.Lam/2); H = [c 1i*Z0*s; 1i*s/Z0 c]; T0 = eye(2);
for b = 1:P.N
  Y = P.d/P.R/(sqrt(re/Ce)/(1i*tan(P.w*sqrt(re*Ce)*G.D(b))) + 1i*P.w*P.rho0*P.dl);
  T0 = T0*H*[1 0; Y 1]*H;
end
q = T0*[1; 1/Z0]; a = (q(1)+Z0*q(2))/2; R = abs((q(1)-Z0*q(2))/2/a)^2; T = abs(1/a)^2;
end
