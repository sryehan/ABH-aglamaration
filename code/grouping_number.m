function [r, ta] = grouping_number(R, xs, w)
% GROUPING_NUMBER  r = |mean(exp(i*w*t_arrival))| at station xs.
%   0: arrivals spread evenly over the period, 1: one group per period.
ta = nan(1,size(R.x,2));
for j = 1:numel(ta)
  a = find(R.x(:,j) > xs, 1);
  if ~isempty(a) && a>1 && ~isnan(R.x(a-1,j)), ta(j) = interp1(R.x(a-1:a,j),R.t(a-1:a),xs); end
end
g = ~isnan(ta); r = abs(mean(exp(1i*w*ta(g)))); if ~any(g), r = NaN; end
end
