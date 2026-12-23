% Time-domain runs with a pure sine source, compared with the harmonic solver
list = {{'straight18','f0',1800,'dx',1e-3,'d',.003},{'straight18','f0',1800,'U0',20,'dx',1e-3,'d',.003},{'throat','f0',1300,'dx',1e-3}};
tend = [.02 .02 .025];
for k = 1:3
  P = abh_params(list{k}{:}); F = abh_fdfd(P); tic;
  [S,rec] = abh_fdtd(P,tend(k),P.xa+[-.05 .4*P.L P.L+.05+(P.ht<P.R)*P.Lout]);
  g = ~isnan(F.p); D(k).name=P.name; D(k).f0=P.f0; D(k).U0=P.U0; D(k).t=rec.t; D(k).p=rec.p; D(k).dt=rec.dt; D(k).nt=rec.nt;
  D(k).x=S.G.x-P.xa; D(k).pt=S.p(:,1); D(k).pf=F.p(:,1); D(k).err=norm(S.p(g)-F.p(g))/norm(F.p(g)); D(k).RT=[S.R S.T F.R F.T];
  fprintf('%s U%g err %.4f R %.4f %.4f T %.5f %.5f  %.0fs\n',P.name,P.U0,D(k).err,S.R,F.R,S.T,F.T,toc);
  save('-v7',fullfile('..','res','fdtd.mat'),'D');
end
