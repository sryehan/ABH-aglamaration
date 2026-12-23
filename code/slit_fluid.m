function [rhoe, Ce] = slit_fluid(P, w, d)
% Exact equivalent density and compressibility of air in a slit of width d
% with viscous and thermal boundary layers, exp(+1i*w*t).
s  = d/2*sqrt(1i*w*P.rho0/P.mu);  st = s*sqrt(P.Pr);
rhoe = P.rho0./(1 - tanh(s)./s);
Ce   = (1 + (P.gam-1)*tanh(st)./st)/(P.rho0*P.c0^2);
end
