% DEMO_QUICK  Two-minute check: converging ABH, phase speed, beta and 12 particles.
P = abh_params('throat','f0',1300);          % try 'straight18', 'convex28', ...
P0 = 2000;                                   % incident amplitude, Pa
S = abh_fdfd(P); B = abh_beta(S,4*P.Lam);
j = B.x>P.xa+P.Nc*P.Lam+.01 & B.x<P.xa+P.L-.015;
q = polyfit(B.x(j),unwrap(angle(S.p(j,1))),1);
fprintf('R = %.4f  T = %.5f  c(throat) = %.2f m/s  U(throat) = %.2f m/s\n',S.R,S.T,-P.w/q(1),mean(B.U(j)));
fprintf('incident amplitude for mean beta = 1 : %.0f Pa\n',1/mean(1./B.beta1(j)));
R = track_particles(S,P0,2e-6,600,(P.xa-.03)*ones(1,12),zeros(1,12),(0:11)/3/P.f0,.034);
r = grouping_number(R,P.xa+P.L+.01,P.w); fprintf('grouping number r = %.3f\n',r);
figure; subplot(2,1,1); imagesc(S.G.x*1e3,S.G.y*1e3,real(S.p).'); axis xy; caxis([-1.3 1.3]); colorbar
xlabel('x (mm)'); ylabel('y (mm)'); title('p / incident amplitude');
subplot(2,1,2); plot(R.t*1e3,(R.x-P.xa)*1e3); xlabel('time (ms)'); ylabel('x (mm)'); title(sprintf('12 particles, r = %.2f',r));
if exist('demo_out','var'), print('-dpng',demo_out); end
