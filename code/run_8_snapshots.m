% RUN_8_SNAPSHOTS  Pressure pictures in the style of the January report.
% 1) Straight ABH, m = 1/2.3, 1200 Hz, no flow: the sound enters a silent duct
%    (time-domain solver, duct of 1 m, ABH from 0.40 to 0.55 m as in January).
ts = [.5 1 1.5 2.5 3.5 6]*1e-3;
P = abh_params('convex23','f0',1200,'dx',1e-3,'d',.003,'xa',.4,'Lx',1);
[S,rec] = abh_fdtd(P,.008,P.xa,ts);
i = S.G.x>P.xs+.03 & S.G.x<P.xa-.04; s = max(max(abs(rec.snap(i,1,end))));      % scale: upstream maximum
Z.snap = single(rec.snap/s); Z.x = S.G.x; Z.dx = P.dx; Z.t = ts; Z.xa = P.xa; Z.L = P.L;
% 2) Converging ABH with particles that fill the duct (2 um), sound off and 2 kPa
P = abh_params('throat','f0',1300); S = abh_fdfd(P); n = 7500; T = 1/P.f0; tend = .0235;
if exist('OCTAVE_VERSION','builtin'), rand('twister',1); else, rng(1); end
x0 = P.xa-.16*rand(1,n); y0 = P.R*.9*(2*rand(1,n)-1); lv = [0 2000];
for k = 1:2
  R = track_particles(S,lv(k),2e-6,600,x0,y0,0,tend); W(k).P0 = lv(k);
  j = find(R.t<=tend-T,1,'last'); W(k).i = j+[0 6 12 18]; W(k).t = R.t(W(k).i); W(k).x = single(R.x(W(k).i,:)-P.xa); W(k).y = single(R.y(W(k).i,:)); W(k).ok = R.x(W(k).i,:)>0;
end
Q.p = single(S.p); Q.dx = P.dx; Q.xa = P.xa; Q.w = P.w; Q.W = W;
save('-v7',fullfile('..','res','snap.mat'),'Z','Q');
