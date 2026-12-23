% How a train of particles closes up, against position.  96 particles, evenly
% spaced over two acoustic periods of travel at t = 0.  Same trains without
% sound = control.
k = 0; n = 96;
for c = {{'throat','f0',1300},{'straight18','f0',1800,'U0',20},{'convex28','f0',1200,'U0',20}}
  P = abh_params(c{1}{:}); S = abh_fdfd(P); x0 = P.xa-.03-(0:n-1)/n*2*P.U0/P.f0;
  for d = [2 5]*1e-6
    for P0 = [0 500 1000 1500 2000]
      R = track_particles(S,P0,d,600,x0,zeros(1,n),0,.034-(P.U0>6)*.014); k = k+1;
      W(k).name=P.name; W(k).d=d; W(k).P0=P0; W(k).t=R.t; W(k).x=R.x-P.xa; W(k).f=P.f0; W(k).L=P.L; W(k).U0=P.U0;
      W(k).r = grouping_number(R,P.xa+P.L+.01,P.w);
    end
  end
end
save('-v7',fullfile('..','res','gap.mat'),'W');
