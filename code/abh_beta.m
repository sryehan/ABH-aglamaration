function B = abh_beta(S, win)
% ABH_BETA  Axis phase speed, acoustic velocity and grouping number.
%   Phase slope fitted over a sliding window (default: 2 pitches in total).
%   B.beta1 = |c-U|/|u| for an incident amplitude of 1 Pa; beta = B.beta1/P0.
P = S.P; if nargin<2, win = 2*P.Lam; end
x = S.G.x(:); n = numel(x); ph = unwrap(angle(S.p(:,1))); h = round(win/2/P.dx);
c = nan(n,1);
j = (-h:h)'; w = j/sum(j.^2)/P.dx;
sl = conv(ph, flipud(w), 'same'); c(h+1:n-h) = -P.w./sl(h+1:n-h);
u = [abs(S.u(:,1)); abs(S.u(end,1))]; u = conv(u, ones(2*h+1,1)/(2*h+1),'same');
B.x = x; B.c = c; B.u = u; B.p = abs(S.p(:,1)); B.U = S.G.U(:); B.beta1 = abs(c-B.U)./u;
end
