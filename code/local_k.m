function [k, q] = local_k(P, h, D, U, bc)
% LOCAL_K  Downstream wavenumber k of a slit-lined channel (half-height h,
%   cavity depth D, uniform velocity U), fields ~ cosh(q*y)*exp(1i*(w*t-k*x)).
%   Homogenised lossy wall admittance.  bc = 'vel'  continuity of normal velocity
%   (no slip at the wall, the case solved by the finite-difference codes),
%   bc = 'disp' continuity of normal displacement (Ingard-Myers).
if nargin < 5, bc = 'vel'; end
w = P.w; [re,Ce] = slit_fluid(P,w,P.d);
if ~isfield(P,'dl'), P.dl = 0; end                    % optional end correction of the slits (m)
Zc = sqrt(re/Ce); Y = P.d/P.Lam/(Zc/(1i*tan(w*sqrt(re*Ce)*D)) + 1i*w*P.rho0*P.dl);
q = sqrt(-1i*w*P.rho0*Y/h);
for it = 1:100
  F = q*tanh(q*h) + 1i*w*P.rho0*Y;  q = q - F/(tanh(q*h)+q*h/cosh(q*h)^2);
end
k = sqrt((w/P.c0)^2 + q^2); if real(k) < 0, k = -k; end
if U > 0
  for u = linspace(0,U,61)
    for it = 1:50
      e = 1e-6*k; F = res(k,u); dk = F*e/(res(k+e,u)-F); k = k - dk;
      if abs(dk) < 1e-11*abs(k), break, end
    end
  end
end
Om = w-U*k; q = sqrt(k^2-(Om/P.c0)^2);
  function F = res(k,u)
    Om = w-u*k; qq = sqrt(k^2-(Om/P.c0)^2); r = -1i*Om*P.rho0*Y;
    if strcmp(bc,'disp'), r = r*Om/w; end
    F = qq*tanh(qq*h) - r;
  end
end
