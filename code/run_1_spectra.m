% R, T, A spectra without flow: finite differences against the transfer matrix
f = 400:25:2000; cs = {'straight18','straight2','convex28','convex23'};
for c = 1:4, for i = 1:numel(f)
  P = abh_params(cs{c},'f0',f(i)); S = abh_fdfd(P); [r,t] = abh_tmm(P);
  RT(i,:,c) = [S.R S.T r t];
end, end
save('-v7',fullfile('..','res','spectra.mat'),'f','cs','RT');
