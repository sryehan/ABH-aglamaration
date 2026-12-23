% Grouping of particle trains on the axis: level, size and frequency
n = 48; d0 = [1 2 5 10]*1e-6; lev = [0 100 200 400 632 1000 1500 2000 2800];
cs = {{'throat','f0',1300},{'throat','f0',1320},{'throat','f0',1200},{'straight18','f0',1800,'U0',20},{'convex28','f0',1000,'U0',20}};
for c = 1:numel(cs)
  P = abh_params(cs{c}{:}); S = abh_fdfd(P); T = 1/P.f0; xe = P.xa+P.L+.01;
  t0 = (0:n-1)/n*2*T; x0 = (P.xa-.03)*ones(1,n);
  for q = 1:4, for l = 1:numel(lev)
    R = track_particles(S,lev(l),d0(q),600,x0,0*x0,t0,.032);
    [rr(c,l,q),ta] = grouping_number(R,xe,P.w); na(c,l,q) = sum(~isnan(ta));
  end, end
  fprintf('%s done\n',P.name);
  save('-v7',fullfile('..','res','particles.mat'),'cs','lev','d0','rr','na');
end
f = [1100 1150 1200 1225 1250 1275 1300 1310 1320 1330 1340 1350];
for i = 1:numel(f)
  P = abh_params('throat','f0',f(i)); S = abh_fdfd(P); T=1/P.f0; B=abh_beta(S,4*P.Lam); xe=P.xa+P.L+.01;
  t0 = kron(ones(1,2),(0:n-1)/n*2*T); d = kron([2 5]*1e-6,ones(1,n)); x0=(P.xa-.03)*ones(1,2*n);
  R = track_particles(S,1000,d,600,x0,0*x0,t0,.035);
  for q=1:2, Rq=R; Rq.x=R.x(:,(q-1)*n+(1:n)); rf(i,q)=grouping_number(Rq,xe,P.w); end
  j = find(B.x>P.xa+P.Nc*P.Lam+.01 & B.x<P.xa+P.L-.015); P1f(i)=1/mean(1./B.beta1(j)); 
end
save('-v7',fullfile('..','res','particles.mat'),'cs','lev','d0','rr','na','f','rf','P1f');
