% RUN_9_FRACTAL  Straight pipe with Hilbert-curve (fractal) cavities on both sides.
% Question: does it group or agglomerate particles while leaving the gas free to pass?
v = [20 5]; 
for i = 1:2
  P = abh_params('hilbert','f0',350,'U0',v(i)); S = abh_fdfd(P); lv = [0 2000];
  for k = 1:2
    n = 48; x0 = P.xa-.03-(0:n-1)/n*2*P.U0/P.f0; R = track_particles(S,lv(k),2e-6,600,x0,zeros(1,n),0,(P.L+.12+2*P.U0/P.f0)/P.U0);
    r = grouping_number(R,P.xa+P.L+.01,P.w); A = agglomerate(S,lv(k),4,struct('n',40000,'nper',1));
    F(i).r(k) = r; F(i).eta(k) = A.eta; F(i).lost(k) = A.lost; F(i).U0 = v(i);
    fprintf('fractal pipe 350 Hz, U0 = %2d m/s, %4d Pa: r = %.2f, number reduction %.2f %%, lost %.1f %%\n',v(i),lv(k),r,A.eta,A.lost);
  end
end
P = abh_params('hilbert','f0',350,'U0',20); S = abh_fdfd(P); n = 6000; rng_ = 1;
if exist('OCTAVE_VERSION','builtin'), rand('twister',rng_); else, rng(rng_); end
R = track_particles(S,2000,2e-6,600,P.xa+.32-.47*rand(1,n)-.15,P.R*.9*(2*rand(1,n)-1),0,.008);
p = single(S.p); x = single(R.x(end,:)-P.xa); y = single(R.y(end,:)); t = R.t(end); dx = P.dx; xa = P.xa; w = P.w; T = [S.R S.T S.A];
save('-v7',fullfile('..','res','fractal.mat'),'F','p','x','y','t','dx','xa','w','T');
