% RUN_7_AGGLOMERATION  Sticking simulations: level, geometry, sound off, dust load.
% 40 000 particles per run.  Finished runs are kept in ../res/agg and skipped, so
% the script can be stopped and restarted.
cs = {{'throat','f0',1300},{'throat','f0',1200},{'throat','f0',1100},{'straight18','f0',1800,'U0',20},{'convex28','f0',1200,'U0',20}};
J = [];                                               % case, level (Pa), load (g/m3)
for P0 = [0 2000 1000 1500 500], for c = 1:5, J(end+1,:) = [c P0 4]; end, end
for l = [1 16], for c = [1 3 4], J(end+1,:) = [c 2000 l]; end, end
for c = [1 4], J(end+1,:) = [c 0 16]; end
od = fullfile('..','res','agg'); if ~exist(od,'dir'), [ok,msg] = mkdir(od); end %#ok
if ~exist('order','var'), order = 1:size(J,1); end
for i = order
  file = fullfile(od,sprintf('c%d_p%04d_l%02d.mat',J(i,:))); if exist(file,'file'), continue, end
  q = J(i,:); save('-v7',file,'q');                   % reserve the job
  P = abh_params(cs{q(1)}{:}); S = abh_fdfd(P); A = agglomerate(S,q(2),q(3),struct('seed',i,'nper',1+(q(1)<4)));
  A.name = P.name; A.f0 = P.f0; A.U0 = P.U0; A.L = P.L; save('-v7',file,'q','A');
  fprintf('%-10s %4d Hz %4d Pa %2d g/m3 : number -%.2f %%  lost %.1f %%  d43 %.2f -> %.2f um\n',P.name,P.f0,q(2),q(3),A.eta,A.lost,A.d43in,A.d43);
end
