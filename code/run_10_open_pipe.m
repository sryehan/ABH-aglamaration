% RUN_10_OPEN_PIPE  Agglomeration in the fully open 94 mm pipe at U0 = 5 m/s, 4 g/m3.
% case 1: ordinary slits, m = 1/2.8, 1200 Hz (five levels);  case 2: no cavities, same sound (control).
% Finished runs are kept in ../res/open and skipped.
J = [1 0;1 500;1 1000;1 1500;1 2000;2 1000;2 2000]; od = fullfile('..','res','open'); if ~exist(od,'dir'), [ok,msg] = mkdir(od); end %#ok
if ~exist('order','var'), order = 1:size(J,1); end
for i = order
  file = fullfile(od,sprintf('o%d_p%04d.mat',J(i,:))); if exist(file,'file'), continue, end
  q = J(i,:); save('-v7',file,'q');
  P = abh_params('convex28','f0',1200,'U0',5); if q(1)==2, P.N = 0; end
  S = abh_fdfd(P); S.P.L = .15; A = agglomerate(S,q(2),4,struct('n',40000,'nper',2,'seed',20+i));
  n = 48; R = track_particles(S,q(2),2e-6,600,P.xa-.03-(0:n-1)/n*2*P.U0/P.f0,zeros(1,n),0,.05); A.r = grouping_number(R,P.xa+.16,P.w); save('-v7',file,'q','A');
  fprintf('open pipe case %d, %4d Pa: number -%.2f %%  lost %.1f %%  r = %.2f\n',q,A.eta,A.lost,A.r);
end
