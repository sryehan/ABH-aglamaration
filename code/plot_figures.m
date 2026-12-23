function plot_figures(list)
% PLOT_FIGURES  All figures, from the results in ../res.
%   1-10 main text, 11-15 appendix (converging ABH), 16-20 extra, not in the paper.
%   plot_figures        draws all figures          plot_figures(14)  only figure 14
% Each figure is saved in ../figures as .pdf, .png and (in MATLAB) .fig, so that
% it can be opened and edited later with openfig('fig14.fig').
if nargin < 1, list = 1:20; end
here = fileparts(mfilename('fullpath')); cd(here);
if ~exist(fullfile('..','figures'),'dir'), mkdir(fullfile('..','figures')); end
all = {@fig_flow_locking,@fig_geometry,@fig_validation,@fig_time_domain,@fig_energy,@fig_snapshots,@fig_phase_straight,@fig_field_maps,@fig_open_pipe,@fig_fractal,...  % main text
       @fig_throat_design,@fig_throat_axis,@fig_snap_particles,@fig_closing,@fig_agglomeration,...      % appendix A: converging ABH
       @fig_throat_spectrum,@fig_trajectories,@fig_grouping,@fig_concentration,@fig_kernel_size};      % extra, not in the paper
for k = list
  try, all{k}(k); fprintf('figure %d done\n',k);
  catch e, fprintf('figure %d NOT drawn: %s\n',k,e.message); end
end
end
% ======================= flow locking of the slow wave =======================
function fig_flow_locking(k)
newfig(k,18,7.2); C = colours; U = [0 20 47 80]; cs = linspace(1,120,300); co = [C.grey;C.blue;C.green;C.red];
panel(1,2,1); for i = 1:4, h(i) = plot(cs,U(i)/2+sqrt(U(i)^2/4+cs.^2),'Color',co(i,:)); t{i} = sprintf('U = %d m/s',U(i)); end
xlabel('No-flow phase speed c_s (m/s)'); ylabel('Phase speed with flow c (m/s)'); axis([0 120 0 180]); key(h,t,'northwest'); letter('a');
panel(1,2,2); for i = 1:4, semilogy(cs,1.21*(sqrt(U(i)^2/4+cs.^2)-U(i)/2).^2,'Color',co(i,:)); end
h = semilogy(cs,1.21*cs.^2,'k--'); set(gca,'YScale','log'); axis([0 120 20 2e4]);
xlabel('No-flow phase speed c_s (m/s)'); ylabel('Local pressure for \beta = 1 (Pa)'); key(h,{'displacement continuity (any U)'},'southeast'); letter('b');
finish(k);
end
% ======================= geometry =============================================
function fig_geometry(k)
newfig(k,18,15.2); C = colours; tt = {'Slits, concave profile, m = 1.8','Slits, convex profile, m = 1/2.8','Hilbert-curve cavities'}; nm = {'straight18','convex28','hilbert'};
for i = 1:3
  P = abh_params(nm{i}); G = abh_geometry(P); T = double(G.type.'); x = (G.x-P.xa)*1e3; y = G.y*1e3; panel(3,1,i);
  T = [flipud(T);T]; imagesc(x,[-fliplr(y) y],T); axis xy; caxis([0 2]); colormap(gca,[.72 .74 .78;.80 .90 1;1 .87 .55]); axis([-60 320 -125 125]);
  set(gca,'Color',[.72 .74 .78]); ylabel('y (mm)'); title(tt{i},'FontWeight','normal'); letter(char('a'+i-1));
  text(-55,0,'gas + sound \rightarrow','FontSize',8); text(255,0,'free opening 94 mm','HorizontalAlignment','center','FontSize',8);
end
xlabel('x (mm)'); finish(k);
end
% ======================= design map ===========================================
function fig_throat_design(k)
newfig(k,18,13); P = abh_params('throat'); G = abh_geometry(P); T = double(G.type.'); T = [flipud(T);T]; x = (G.x-P.xa)*1e3; y = G.y*1e3;
panel(2,1,1); imagesc(x,[-fliplr(y) y],T); axis xy; caxis([0 2]); colormap(gca,[.72 .74 .78;.80 .90 1;1 .87 .55]); axis([-60 320 -112 112]); ylabel('y (mm)'); text(-55,0,'gas + sound \rightarrow','FontSize',8); letter('a');
design_map; finish(k);
end
function design_map
f = linspace(600,1500,46); D = linspace(.03,.09,46);
h = [.047 .005 .005]; U = [20 0 47]; tt = {{'half-height 47 mm','U = 20 m/s'},{'throat 5 mm','U = 0'},{'throat 5 mm','U = 47 m/s'}};
for q = 1:3
  Z = nan(46);
  for a = 1:46, for b = 1:46
    if D(a) < .985*343/f(b)/4
      P = abh_params('throat','f0',f(b)); c = P.w/real(local_k(P,h(q),D(a),U(q))); if c > 0, Z(a,b) = 1.21*(c-U(q))^2; end
    end
  end, end
  panel(2,3,3+q); L = min(max(log10(Z),1.5),5.25); L(isnan(Z)) = 1.4; imagesc(f,D*1e3,L); axis xy; Zc = Z; Zc(isnan(Z)) = 0; [c,hh] = contour(f,D*1e3,Zc/1e3,[1 4 16],'k','LineWidth',.7); clabel(c,hh,'FontSize',7);
  caxis([1.4 5.25]); colormap(gca,[1 1 1; parula_safe]); axis([600 1500 30 90]); title(tt{q},'FontWeight','normal'); xlabel('Frequency (Hz)'); if q==1, ylabel('Cavity depth (mm)'); end; letter(char('b'+q-1));
  text(1180,84,{'past','resonance'},'FontSize',7,'Color',[.4 .4 .4]);
end
plot(1300,64,'o','MarkerFaceColor',[.84 .37 0],'MarkerEdgeColor','k','MarkerSize',6);
end
% ======================= finite differences against transfer matrix ===========
function fig_validation(k)
S = load(fullfile('..','res','spectra.mat')); f = S.f; C = colours; newfig(k,18,11.2); setappdata(gcf,'bottom',.75); r = [2 3]; nm = {'m = 2','m = 1/2.8'}; cs = {'straight2','convex28'}; tt = {'Reflected power','Transmitted power','Dissipated power'};
for i = 1:2
  A = zeros(numel(f),3); B = A;
  for j = 1:numel(f)
    P = abh_params(cs{i},'f0',f(j)); [a,b] = abh_tmm(P); A(j,:) = [a b 1-a-b]; P.dl = .0033; [a,b] = abh_tmm(P); B(j,:) = [a b 1-a-b];
  end
  F = S.RT(:,1:2,r(i)); F(:,3) = 1-sum(F,2);
  for j = 1:3
    panel(2,3,(i-1)*3+j); h(1) = plot(f,F(:,j),'Color',C.blue); h(2) = plot(f,B(:,j),'--','Color',C.red,'LineWidth',1); h(3) = plot(f,A(:,j),':','Color',C.grey,'LineWidth',1);
    axis([400 2000 0 1.03]); if i==1, title(tt{j},'FontWeight','normal'); else, xlabel('Frequency (Hz)'); end; if j==1, ylabel(nm{i}); end
  end
end
below(h,{'finite differences','transfer matrix, end correction 3.3 mm','transfer matrix, no end correction'}); finish(k);
end
% ======================= time domain against harmonic =========================
function fig_time_domain(k)
S = load(fullfile('..','res','fdtd.mat')); D = S.D; C = colours; newfig(k,18,11.8); setappdata(gcf,'bottom',.75); setappdata(gcf,'top',.5); tt = {{'straight, m = 1.8','1800 Hz, U_0 = 0'},{'straight, m = 1.8','1800 Hz, U_0 = 20 m/s'},{'converging ABH','1300 Hz, U_0 = 5 m/s'}};
for i = 1:3
  x = D(i).x*1e3; panel(2,3,i); g(1) = plot(x,abs(D(i).pf),'Color',C.blue); g(2) = plot(x(1:14:end),abs(D(i).pt(1:14:end)),'o','MarkerSize',2.5,'MarkerFaceColor',C.red,'Color',C.red);
  xlim([-140 max(x)-80]); ylim([0 1.5]); xlabel('x (mm)'); title(tt{i},'FontWeight','normal'); if i==1, ylabel('|p| on axis / incident'); key(g,{'harmonic','time domain'},'southwest'); end
  t = D(i).t*1e3; s = interp1(x,abs(D(i).pf),-50)/max(abs(D(i).p(1,end-400:end))); panel(2,3,3+i); co = [C.grey;C.blue;C.orange];
  for q = 1:3, h(q) = plot(t,D(i).p(q,:)*s,'Color',co(q,:),'LineWidth',.6); end; xlim([0 t(end)]); xlabel('Time (ms)'); if i==1, ylabel('p / incident'); end
end
below(h,{'upstream','in the array','downstream'}); finish(k);
end
% ======================= phase speed, straight silencers ======================
function fig_phase_straight(k)
S = load(fullfile('..','res','axis.mat')); A = S.A; C = colours; newfig(k,18,12);
q = {'straight18',1000,1.8,'m = 1.8, 1000 Hz (below cavity resonance)';'straight18',1800,1.8,'m = 1.8, 1800 Hz (deep cavities above resonance)';'convex28',1000,1/2.8,'m = 1/2.8, 1000 Hz';'convex28',1200,1/2.8,'m = 1/2.8, 1200 Hz'};
for i = 1:4
  panel(2,2,i); U = [0 20]; for z = [0 150], plot([z z],[0 900],'--','Color',[1 0 1],'LineWidth',.8); end; co = [0 0 1;1 0 0];
  for j = 1:2
    a = pick(A,q{i,1},q{i,2},U(j)); x = a.x*1e3; n = x>4 & x<146; h(j) = plot(x(n),a.c(n),'Color',co(j,:));
    for s = 1:2, if s==1, o = x>-130 & x<-20; else, o = x>180 & x<310; end; plot(x,incident(a,o),'Color',co(j,:)); end
  end
  X = linspace(0,1,120); D = .0035+.0665*X.^q{i,3}; o = D+.0033 < .97*343/q{i,2}/4; P = abh_params(q{i,1},'f0',q{i,2}); P.dl = .0033; c = arrayfun(@(d) P.w/real(local_k(P,.047,d,0)),D(o));
  h(3) = plot(X(o)*150,c,'k--','LineWidth',.9); plot([-130 310],[343 343],':','Color',C.grey,'LineWidth',.6);
  axis([-130 310 0 900]); title(q{i,4},'FontWeight','normal'); letter(char('a'+i-1)); if i>2, xlabel('x (mm)'); end; if mod(i,2), ylabel('Phase speed (m/s)'); end
  if i==1, key(h,{'U_0 = 0','U_0 = 20 m/s','local relation, U_0 = 0'},'northeast'); end
end
finish(k);
end
% ======================= field maps ===========================================
function fig_field_maps(k)
newfig(k,18,9.6); n = [4 12]; tt = {'Straight, m = 1.8, 1800 Hz, U_0 = 20 m/s','Straight, m = 1/2.8, 1200 Hz, U_0 = 20 m/s'};
for i = 1:2
  M = load(fullfile('..','res',sprintf('map%d.mat',n(i)))); p = real(M.pm); lim = 1.3; w = isnan(p); p = max(min(p,lim),-lim); p(w) = -lim*1.05;   % walls: white
  y = ((1:size(p,2))-.5)*M.dx*1e3; x = (((1:size(p,1))-.5)*M.dx-M.xa)*1e3; panel(2,1,i); imagesc(x,[-fliplr(y) y],[fliplr(p) p].'); axis xy
  caxis([-lim*1.05 lim]); colormap(gca,[1 1 1; jet(63)]); axis([-130 320 -118 118]); ylabel('y (mm)'); title(tt{i},'FontWeight','normal'); letter(char('a'+i-1));
  c = colorbar; set(c,'YTick',[-1 0 1]); ylabel(c,'p / incident');
end
xlabel('x (mm)'); finish(k);
end
% ======================= pictures in the style of the January report =============
function fig_energy(k)
S = load(fullfile('..','res','spectra.mat')); newfig(k,18,7.8); setappdata(gcf,'bottom',.75); id = [4 1]; tt = {'m = 1/2.3','m = 1.8'};
for i = 1:2
  panel(1,2,i); F = S.RT(:,1:2,id(i)); h(1) = plot(S.f,F(:,2),'b--'); h(2) = plot(S.f,1-sum(F,2),'g-'); h(3) = plot(S.f,F(:,1),'r:'); axis([400 2000 0 1.03]); grid on
  xlabel('Frequency (Hz)'); title(tt{i},'FontWeight','normal'); letter(char('a'+i-1)); if i==1, ylabel('Energy coefficients'); end
end
below(h,{'transmission','dissipation','reflection'}); finish(k);
end
function fig_snapshots(k)
S = load(fullfile('..','res','snap.mat')); Z = S.Z; newfig(k,18,14.5);
for i = 1:6
  panel(3,2,i); jetmap(double(Z.snap(:,:,i)),Z.dx,0,1); axis([.02 .9 -.12 .12]); title(sprintf('t = %.1f ms',Z.t(i)*1e3),'FontWeight','normal');
  if i>4, xlabel('x (m)'); end; if mod(i,2), ylabel('y (m)'); end
end
finish(k);
end
function fig_snap_particles(k)
S = load(fullfile('..','res','snap.mat')); Q = S.Q; W = Q.W; newfig(k,18,15); c = [1 1;2 1;2 3]; tt = {'sound off','2 kPa','2 kPa, half a period later'};
for i = 1:3
  w = W(c(i,1)); q = c(i,2); p = real(double(Q.p)*exp(1i*Q.w*w.t(q))); if w.P0==0, p = 0*p; end; x = double(w.x(q,:)); y = double(w.y(q,:));
  for z = 1:2
    panel(3,2,2*(i-1)+z); jetmap(p,Q.dx,Q.xa,1.3); if z==1, plot(x,y,'k.','MarkerSize',2); axis([-.06 .24 -.08 .08]); else, plot(x,y,'k.','MarkerSize',5); axis([.05 .175 -.0055 .0055]); end
    title(tt{i},'FontWeight','normal'); if z==1, ylabel('y (m)'); else, title([tt{i} ', throat enlarged'],'FontWeight','normal'); end; if i==3, xlabel('x (m)'); end; letter(char('a'+2*(i-1)+z-1));
  end
end
finish(k);
end
function jetmap(p,dx,xa,lim)                          % pressure picture, jet, white walls
w = isnan(p); p = max(min(p,lim),-lim); p(w) = -lim*1.05; y = ((1:size(p,2))-.5)*dx; x = ((1:size(p,1))-.5)*dx-xa;
imagesc(x,[-fliplr(y) y],[fliplr(p) p].'); axis xy; caxis([-lim*1.05 lim]); colormap(gca,[1 1 1; jet(63)]);
end
% ======================= converging ABH, axis =================================
function fig_throat_axis(k)
S = load(fullfile('..','res','axis.mat')); A = S.A; C = colours; newfig(k,17,15); f = [1200 1280 1300 1320]; co = [C.grey;C.orange;C.blue;C.red];
panel(3,1,1); shade(52.5,172.5,0,300);
for i = 1:4, a = pick(A,'throat',f(i),5); x = a.x*1e3; n = x>10 & x<150; h(i) = plot(x(n),a.c(n),'Color',co(i,:)); t{i} = sprintf('%d Hz',f(i)); end
h(5) = plot(x,a.U,'k--'); t{5} = 'mean flow U(x)'; axis([-60 200 0 300]); ylabel('Phase speed (m/s)'); key(h,t,'northeast'); letter('a');
panel(3,1,2); shade(52.5,172.5,0,5.5);
for i = 1:4, a = pick(A,'throat',f(i),5); plot(x,a.u*1.21*343,'Color',co(i,:)); end
axis([-60 200 0 5.5]); ylabel({'|u| on axis','/ incident velocity'}); letter('b');
panel(3,1,3); shade(52.5,172.5,1e-2,1e3); clear h
for i = 1:4, a = pick(A,'throat',f(i),5); semilogy(x(n),a.beta1(n)/1e3,'Color',co(i,:)); end
b = pick(A,'convex28',1200,20); z = b.x*1e3; m = z>4 & z<146; h(1) = semilogy(z(m),b.beta1(m)/1e3,'-.','Color',C.purple); b = pick(A,'straight18',1800,20); h(2) = semilogy(z(m),b.beta1(m)/1e3,':','Color',C.purple);
set(gca,'YScale','log','YTick',10.^(-2:3)); plot([-60 200],[1 1],'k:','LineWidth',.7); axis([-60 200 1e-2 1e3]); text(-57,1.7,'\beta = 1'); ylabel('\beta at 1 kPa incident'); xlabel('x (mm)');
key(h,{'straight, m = 1/2.8','straight, m = 1.8'},'northeast'); letter('c'); finish(k);
end
% ======================= converging ABH, spectrum =============================
function fig_throat_spectrum(k)
S = load(fullfile('..','res','axis.mat')); A = S.A; C = colours; newfig(k,18,7.4); f = [1000 1100 1200 1250 1280 1300 1320 1340]; F = linspace(1000,1338,50);
for i = 1:8, a = pick(A,'throat',f(i),5); c(i) = a.ct; R(i) = a.R; T(i) = a.T; end
for i = 1:50, P = abh_params('throat','f0',F(i)); q(i,:) = P.w./real([local_k(P,.005,.064,47) local_k(P,.005,.064,47,'disp') local_k(P,.005,.064,0)]); end
q(F>1322,1) = NaN; q(F>1318,2:3) = NaN;
panel(1,2,1); h(1) = plot(f,c,'s','Color',C.blue,'MarkerFaceColor',C.blue,'MarkerSize',5); h(2) = plot(F,q(:,1),'k'); h(3) = plot(F,q(:,2),'--','Color',C.red); h(4) = plot(F,q(:,3),':','Color',C.grey); plot([980 1360],[47 47],'Color',C.green); text(990,40,'U in the throat','Color',C.green,'FontSize',7.5);
axis([980 1360 0 215]); xlabel('Frequency (Hz)'); ylabel('Phase speed in the throat (m/s)'); key(h,{'finite differences','theory, velocity continuity','theory, displacement cont.','theory, no flow'},'northeast'); letter('a');
panel(1,2,2); clear h; h(1) = plot(f,-10*log10(T),'-s','Color',C.blue,'MarkerFaceColor',C.blue,'MarkerSize',4); h(2) = plot(f,100*(1-R-T),'-d','Color',C.orange,'MarkerFaceColor',C.orange,'MarkerSize',4); h(3) = plot(f,100*R,'-o','Color',C.grey,'MarkerFaceColor',C.grey,'MarkerSize',4);
axis([980 1360 0 130]); xlabel('Frequency (Hz)'); ylabel('dB or %'); key(h,{'transmission loss (dB)','dissipated power (%)','reflected power (%)'},'northwest'); letter('b'); finish(k);
end
% ======================= trajectories ========================================
function fig_trajectories(k)
S = load(fullfile('..','res','gap.mat')); W = S.W; C = colours; newfig(k,18,16); cs = {'straight18','convex28','throat'}; nm = {'straight, m = 1.8','straight, m = 1/2.8','converging ABH'}; P0 = [0 1000 2000];
for i = 1:3, for j = 1:3
  a = pickw(W,cs{i},2e-6,P0(j)); panel(3,3,(i-1)*3+j); x = a.x(:,1:8:end)*1e3; L = a.L*1e3; t = a.t*1e3; tc = zeros(1,size(x,2));
  for q = 1:numel(tc), n = ~isnan(x(:,q)); tc(q) = interp1(x(n,q),t(n),L); end
  tl = [min(tc)-5-3*(i==3) max(tc)+2]; shade2(tl,0,L); n = 6; co = {C.blue,C.red};
  for q = 1:size(x,2), plot(t,x(:,q),'Color',co{1+(q>n)},'LineWidth',.7); end
  xlim(tl); ylim([-30 L+60]); if i==1, if P0(j), title(sprintf('%g kPa (%.0f dB)',P0(j)/1e3,20*log10(P0(j)/sqrt(2)/2e-5)),'FontWeight','normal'); else, title('sound off','FontWeight','normal'); end, end
  if j==1, ylabel({nm{i},'x (mm)'}); end; if i==3, xlabel('Time (ms)'); end
end, end
finish(k);
end
% ======================= particles closing up ================================
function fig_closing(k)
S = load(fullfile('..','res','gap.mat')); W = S.W; C = colours; newfig(k,18,13.5); P0 = [0 500 1000 1500 2000]; co = [0 0 0;C.grey;C.green;C.orange;C.red]; cs = {'throat','straight18'}; nm = {'Converging ABH, 1300 Hz','Straight ABH (m = 1.8), 1800 Hz'};
for i = 1:2
  panel(2,2,i); L = 172.5*(i==1)+150*(i==2); shade(0,L,.01,1);
  for j = 1:5, a = pickw(W,cs{i},2e-6,P0(j)); X = linspace(-.028,a.L+.06*(i==1)+.03,70); g = arrayfun(@(s) bunch(a,s),X); h(j) = semilogy(X*1e3,g,'Color',co(j,:)); if j==1, t{j} = 'sound off'; else, t{j} = sprintf('%g kPa',P0(j)/1e3); end, end
  set(gca,'YScale','log','YTick',[.02 .05 .1 .2 .5],'YTickLabel',{'0.02','0.05','0.1','0.2','0.5'}); axis([-30 X(end)*1e3 .02 .7]); xlabel('x (mm)'); title(nm{i},'FontWeight','normal'); letter(char('a'+i-1));
  if i==1, ylabel({'Time window that holds half of the','particles (acoustic periods)'}); key(h,t,'southwest'); end
end
pp = [0 2000]; for i = 1:2
  a = pickw(W,'throat',2e-6,pp(i)); panel(2,2,2+i); X = linspace(.04,.24,60); n = 48; Y = nan(60,n);
  for q = 1:60, Y(q,:) = cross_time(a,X(q),1:n)*a.f; end; v = Y(end,:); s = mod(angle(mean(exp(2i*pi*v)))/2/pi,1);
  shade(40,172.5,-.7,.7); for q = 1:2:n, z = Y(:,q)-Y(end,q)+mod(Y(end,q)-s+.5,1)-.5; plot(X*1e3,z-ref(Y,s),'Color',C.blue,'LineWidth',.6); end
  axis([40 240 -.7 .7]); xlabel('x (mm)'); if i==1, ylabel({'Arrival time relative to the','group centre (periods)'}); title('Converging ABH, sound off','FontWeight','normal'); else, title('Converging ABH, 2 kPa','FontWeight','normal'); end; letter(char('b'+i));
end
finish(k);
end
function r = ref(Y,s)                                 % arrival curve of the group centre
z = Y-repmat(Y(end,:),size(Y,1),1); e = mod(Y(end,:)-s+.5,1)-.5; [~,q] = min(abs(e)); r = z(:,q);
end
function t = cross_time(a,X,n)                       % time of the last passage at X
t = zeros(1,numel(n)); for q = 1:numel(n), x = a.x(:,n(q)); g = find(x<X,1,'last'); t(q) = NaN; if ~isempty(g) && g<numel(x), t(q) = a.t(g)+(X-x(g))/(x(g+1)-x(g))*(a.t(g+1)-a.t(g)); end, end
end
function g = bunch(a,X)                               % shortest window holding half of one period's particles
n = size(a.x,2); p = sort(mod(cross_time(a,X,1:n)*a.f,1)); q = [p p+1]; m = n/2; g = min(q((1:n)+m)-q(1:n));
end
% ======================= grouping number =====================================
function fig_grouping(k)
S = load(fullfile('..','res','particles.mat')); C = colours; newfig(k,18,7.2); l = S.lev/1e3; co = [C.grey;C.blue;C.orange;C.red]; mk = 'osd^'; d = [1 2 5 10];
panel(1,3,1); for q = 1:4, h(q) = plot(l,S.rr(1,:,q),['-' mk(q)],'Color',co(q,:),'MarkerFaceColor',co(q,:),'MarkerSize',3.5); t{q} = sprintf('%d \\mum',d(q)); end
axis([0 2.9 0 1.05]); xlabel('Incident amplitude (kPa)'); ylabel('Grouping number r'); title('converging, 1300 Hz','FontWeight','normal'); key(h,t,'southeast'); letter('a');
panel(1,3,2); c = [1 3 4 5]; co2 = [C.blue;C.green;C.purple;C.grey]; for q = 1:4, h(q) = plot(l,S.rr(c(q),:,2),['-' mk(q)],'Color',co2(q,:),'MarkerFaceColor',co2(q,:),'MarkerSize',3.5); end
axis([0 2.9 0 1.6]); set(gca,'YTick',0:.2:1); xlabel('Incident amplitude (kPa)'); title('2 \mum particles','FontWeight','normal'); key(h,{'converging, 1300 Hz','converging, 1200 Hz','straight, m = 1.8','straight, m = 1/2.8'},'northwest'); letter('b');
panel(1,3,3); clear h; h(1) = plot(S.f,S.rf(:,1),'-s','Color',C.blue,'MarkerFaceColor',C.blue,'MarkerSize',3.5); h(2) = plot(S.f,S.rf(:,2),'-d','Color',C.orange,'MarkerFaceColor',C.orange,'MarkerSize',3.5); h(3) = plot(S.f,1e3./S.P1f,'k--');
axis([1090 1360 0 2.2]); xlabel('Frequency (Hz)'); title('converging, 1 kPa','FontWeight','normal'); key(h,{'r, 2 \mum','r, 5 \mum','1/<\beta>'},'northwest'); letter('c'); finish(k);
end
% ======================= concentration and wall loss =========================
function fig_concentration(k)
S = load(fullfile('..','res','controls.mat')); C = colours; newfig(k,18,7.4); co = [C.grey;C.blue;C.orange;C.red]; mk = 'osd^'; l = S.lev/1e3; d = [1 2 5 10];
for q = 1:4, for j = 1:5, z = S.CC(:,:,q,j,1); g = sort(z(~isnan(z))); m(j,q) = median(g); lo(j,q) = g(ceil(.25*numel(g))); hi(j,q) = g(ceil(.75*numel(g))); ls(j,q) = 100*mean(isnan(z(:))); end, end
panel(1,2,1); for q = 1:4, x = l+.02*(q-2.5); for j = 1:5, plot(x([j j]),[lo(j,q) hi(j,q)],'Color',co(q,:),'LineWidth',.8); end; h(q) = semilogy(x,m(:,q),['-' mk(q)],'Color',co(q,:),'MarkerFaceColor',co(q,:),'MarkerSize',4); t{q} = sprintf('%d \\mum',d(q)); end
set(gca,'YScale','log','YTick',[1 2 5 10 20 50 100],'YTickLabel',{'1','2','5','10','20','50','100'}); axis([-.1 2.1 .7 600]); plot([-.1 2.1],[1 1],'k:','LineWidth',.6); xlabel('Incident amplitude (kPa)'); ylabel({'Concentration at throat outlet','/ inlet concentration'}); key(h,t,'northwest'); letter('a');
panel(1,2,2); for q = 1:4, plot(l,ls(:,q),['-' mk(q)],'Color',co(q,:),'MarkerFaceColor',co(q,:),'MarkerSize',4); end; axis([-.1 2.1 0 100]); xlabel('Incident amplitude (kPa)'); ylabel({'Particles reaching the walls','or cavities (%)'}); letter('b'); finish(k);
end
% ======================= agglomeration by real contact =======================
function fig_agglomeration(k)
C = colours; newfig(k,18,13.5); nm = {'converging, 1300 Hz','converging, 1200 Hz','converging, 1100 Hz','straight, m = 1.8','straight, m = 1/2.8'}; co = [C.blue;C.green;C.orange;C.purple;C.grey]; mk = 'sv^od';
panel(2,2,1); shade(0,172.5,0,6); lv = [0 500 1000 1500 2000]; cc = [0 0 0;C.grey;C.green;C.orange;C.red];
for j = 1:5, A = agg(1,lv(j),4); X = sort(A.xhit)*1e3; h(j) = plot([-30 X 182],100*[0 1:numel(X) numel(X)]/40000,'Color',cc(j,:)); if j==1, t{j}='sound off'; else, t{j}=sprintf('%g kPa',lv(j)/1e3); end, end
axis([-30 182 0 6]); ylabel({'Contacts so far','(% of the particles)'}); xlabel('x (mm)'); title(nm{1},'FontWeight','normal'); key(h,t,'northwest'); letter('a');
panel(2,2,2); shade(0,150,0,6); for j = 1:5, A = agg(4,lv(j),4); X = sort(A.xhit)*1e3; plot([-30 X 160],100*[0 1:numel(X) numel(X)]/40000,'Color',cc(j,:)); end
axis([-30 182 0 6]); xlabel('x (mm)'); title(nm{4},'FontWeight','normal'); letter('b');
panel(2,2,3); clear h; for c = 1:5, for j = 1:5, A = agg(c,lv(j),4); e(j) = A.eta; n = max(A.contacts,1); s(j) = A.eta/sqrt(n); end
  for j = 1:5, plot(lv([j j])/1e3,e(j)+[-1 1]*s(j),'Color',co(c,:),'LineWidth',.8); end; h(c) = plot(lv/1e3,e,['-' mk(c)],'Color',co(c,:),'MarkerFaceColor',co(c,:),'MarkerSize',4); end
axis([-.1 2.1 0 10]); xlabel('Incident amplitude (kPa)'); ylabel('Number reduction in one pass (%)'); title('dust load 4 g/m^3','FontWeight','normal'); key(h,nm,'northwest'); letter('c');
panel(2,2,4); clear h; ld = [1 4 16]; q = 0; for c = [1 3 4], q = q+1; for j = 1:3, A = agg(c,2000,ld(j)); y(j) = A.eta; end; h(q) = loglog(ld,y,['-' mk(c)],'Color',co(c,:),'MarkerFaceColor',co(c,:),'MarkerSize',4); end
for j = 1:2, l0 = [4 16]; A = agg(1,0,l0(j)); y0(j) = A.eta; end; h(4) = loglog(l0,y0,'--sk','MarkerSize',4);
set(gca,'XScale','log','YScale','log','XTick',ld,'XTickLabel',{'1','4','16'},'YTick',[.1 .3 1 3 10 30],'YTickLabel',{'0.1','0.3','1','3','10','30'}); axis([.8 20 .1 500]); xlabel('Dust load (g/m^3)'); ylabel('Number reduction in one pass (%)'); title('2 kPa','FontWeight','normal'); key(h,[nm([1 3 4]) {'converging, 1300 Hz, sound off'}],'northwest'); letter('d'); finish(k);
end
function A = agg(c,P0,l), q = load(fullfile('..','res','agg',sprintf('c%d_p%04d_l%02d.mat',c,P0,l))); A = q.A; end
% ======================= why: kernel, and size distribution ==================
function fig_kernel_size(k)
S = load(fullfile('..','res','axis.mat')); A = S.A; C = colours; newfig(k,18,7.4); q = {'throat',1100,5;'throat',1300,5;'straight18',1800,20;'convex28',1200,20}; co = [C.orange;C.blue;C.purple;C.grey]; st = {'-','-',':','--'};
panel(1,2,1); for i = 1:4, a = pick(A,q{i,:}); x = a.x*1e3; n = x>10 & x<146; d = [1e-6 5e-6]; tau = 600*d.^2/(18*1.81e-5); w = 2*pi*q{i,2}; wd = w*abs(1-a.U./a.c); K = pi/4*sum(d)^2*(2/pi)*1e3*a.u.*abs(1./(1+1i*wd*tau(1))-1./(1+1i*wd*tau(2))); h(i) = plot(x(n),K(n)*1e12,st{i},'Color',co(i,:)); end
axis([0 150 0 72]); xlabel('x (mm)'); ylabel({'Collision kernel, 1 and 5 \mum','(10^{-12} m^3/s), 1 kPa'}); key(h,{'converging, 1100 Hz','converging, 1300 Hz','straight, m = 1.8','straight, m = 1/2.8'},'northeast'); letter('a');
B = agg(1,2000,16); B0 = agg(1,0,16); e = linspace(0,14,29); x = (e(1:end-1)+e(2:end))/2; panel(1,2,2); clear h
v = @(d) hist(d*1e6,x); w3 = @(d) wt(d*1e6,x); h(1) = plot(x,w3(B0.dout),'k--'); h(2) = plot(x,w3(B.dout),'Color',C.blue); xlabel('Particle diameter (\mum)'); ylabel('Share of particle volume (%)'); xlim([0 14]); ylim([0 16]); key(h,{'outlet, sound off','outlet, 2 kPa'},'northeast'); title('converging, 1300 Hz, 16 g/m^3','FontWeight','normal'); letter('b'); finish(k);
end
function r = wt(d,x), s = x(2)-x(1); i = min(max(round((d-x(1))/s)+1,1),numel(x)); r = 100*accumarray(i(:),d(:).^3,[numel(x) 1]).'/sum(d.^3); end
% ======================= test: straight pipe with fractal cavities ===============
function fig_fractal(k)
S = load(fullfile('..','res','fractal.mat')); C = colours; newfig(k,18,6.4);
panel(1,1,1); q = get(gca,'Position'); set(gca,'Position',[q(1) q(2) 10.4 q(4)]);
jetmap(real(double(S.p)*exp(1i*S.w*S.t)),S.dx,S.xa,1.3); plot(double(S.x),double(S.y),'k.','MarkerSize',2); axis([-.12 .3 -.125 .125]); xlabel('x (m)'); ylabel('y (m)'); title('Hilbert-curve cavities, 350 Hz, U_0 = 20 m/s, 2 kPa','FontWeight','normal'); letter('a');
axes('Units','centimeters','Position',[13.7 q(2) 3.9 q(4)]); set(gca,'TickDir','out','Box','off'); hold on
a = oload(1,2000); b = oload(2,2000); bar([b.eta S.F(2).eta(2) a.eta],.6,'FaceColor',C.blue); set(gca,'XTick',1:3,'XTickLabel',{'none','Hilbert','slits'}); axis([.4 3.6 0 6]); ylabel('Number reduction (%)'); xlabel('Cavities, U_0 = 5 m/s'); letter('b'); finish(k);
end
function A = oload(c,P0), q = load(fullfile('..','res','open',sprintf('o%d_p%04d.mat',c,P0))); A = q.A; end
% ======================= open pipe: agglomeration without blocking the gas ======
function fig_open_pipe(k)
C = colours; newfig(k,18,13.5); lv = [0 500 1000 1500 2000]; cc = [0 0 0;C.grey;C.green;C.orange;C.red];
panel(2,2,1); shade(0,150,0,6);
for j = 1:5, A = oload(1,lv(j)); X = sort(A.xhit)*1e3; h(j) = plot([-30 X 160],100*[0 1:numel(X) numel(X)]/40000,'Color',cc(j,:)); if j==1, t{j}='sound off'; else, t{j}=sprintf('%g kPa',lv(j)/1e3); end; e(j) = A.eta; ne(j) = numel(X); end
axis([-30 160 0 6]); xlabel('x (mm)'); ylabel({'Contacts so far','(% of the particles)'}); title('m = 1/2.8, U_0 = 5 m/s','FontWeight','normal'); key(h,t,'northwest'); letter('a');
panel(2,2,2); clear h; for j = 1:5, A = agg(5,lv(j),4); f(j) = A.eta; A = agg(4,lv(j),4); g(j) = A.eta; end; a = oload(2,1000); b = oload(2,2000);
h(1) = plot(lv/1e3,e,'-o','Color',C.blue,'MarkerFaceColor',C.blue,'MarkerSize',4); h(2) = plot(lv/1e3,f,'-d','Color',C.green,'MarkerFaceColor',C.green,'MarkerSize',4); h(3) = plot(lv/1e3,g,'-s','Color',C.orange,'MarkerFaceColor',C.orange,'MarkerSize',4); h(4) = plot([0 1 2],[0 a.eta b.eta],'--k','LineWidth',1);
axis([-.1 2.1 0 8]); xlabel('Incident amplitude (kPa)'); ylabel('Number reduction in one pass (%)'); key(h,{'m = 1/2.8, 5 m/s','m = 1/2.8, 20 m/s','m = 1.8, 20 m/s','no cavities, 5 m/s'},'northwest'); letter('b');
panel(2,2,3); clear h; for j = 1:5, A = agg(5,lv(j),4); l(j) = A.lost; A = agg(4,lv(j),4); s(j) = A.lost; A = oload(1,lv(j)); w(j) = A.lost; end
h(1) = plot(lv/1e3,w,'-o','Color',C.blue,'MarkerFaceColor',C.blue,'MarkerSize',4); h(2) = plot(lv/1e3,l,'-d','Color',C.green,'MarkerFaceColor',C.green,'MarkerSize',4); h(3) = plot(lv/1e3,s,'-s','Color',C.orange,'MarkerFaceColor',C.orange,'MarkerSize',4);
axis([-.1 2.1 0 5]); xlabel('Incident amplitude (kPa)'); ylabel('Particles lost on the walls (%)'); letter('c');
panel(2,2,4); ld = [1 4 16]; for j = 1:3, A = agg(4,2000,ld(j)); y(j) = A.eta; end; loglog(ld,y,'-s','Color',C.orange,'MarkerFaceColor',C.orange,'MarkerSize',4); plot(ld,y(2)*ld/4,'k:');
set(gca,'XScale','log','YScale','log','XTick',ld,'XTickLabel',{'1','4','16'},'YTick',[.3 1 3 10],'YTickLabel',{'0.3','1','3','10'}); axis([.8 20 .2 10]); xlabel('Dust load (g/m^3)'); ylabel('Number reduction in one pass (%)'); title('m = 1.8, 20 m/s, 2 kPa','FontWeight','normal'); letter('d'); finish(k);
end
% ======================= helpers =================================================
function C = colours, C.blue=[0 .45 .70]; C.orange=[.90 .62 0]; C.green=[0 .62 .45]; C.red=[.84 .37 0]; C.purple=[.48 .31 .64]; C.grey=[.42 .42 .42]; end
function newfig(k,w,h)
f = figure(k); clf(f); set(f,'Units','centimeters','Position',[2 2 w h],'Color','w','PaperUnits','centimeters','PaperSize',[w h],'PaperPosition',[0 0 w h]);
set(f,'DefaultAxesFontSize',8,'DefaultTextFontSize',8,'DefaultLineLineWidth',1.3,'DefaultAxesFontName','Helvetica','DefaultTextFontName','Helvetica');
end
function a = panel(m,n,i)
f = gcf; p = get(f,'Position'); W = p(3); H = p(4); r = ceil(i/n); c = i-(r-1)*n; l = 1.65; b = 1.15; g = 1.55; v = 1.75; tp = .85; rt = .35; bt = getappdata(f,'bottom'); if isempty(bt), bt = 0; end; q = getappdata(f,'top'); if ~isempty(q), tp = tp+q; end
w = (W-l-rt-(n-1)*g)/n; h = (H-b-bt-tp-(m-1)*v)/m; a = axes('Units','centimeters','Position',[l+(c-1)*(w+g) b+bt+(m-r)*(h+v) w h]); hold(a,'on'); box(a,'off'); set(a,'TickDir','out','Layer','top');
end
function letter(s), p = get(gca,'Position'); text(-1.25/p(3),1+.32/p(4),['(' s ')'],'Units','normalized','FontWeight','bold','FontSize',9); end
function key(h,t,loc), l = legend(h,t,'Location',loc); set(l,'Box','off','FontSize',7); end
function below(h,t), l = legend(h,t,'Orientation','horizontal'); set(l,'Box','off','FontSize',7.5,'Units','normalized'); q = get(l,'Position'); set(l,'Position',[.5-q(3)/2 .002 q(3) q(4)]); end
function shade(a,b,c,d), patch([a b b a],[c c d d],[.93 .93 .93],'EdgeColor','none','HandleVisibility','off'); end
function shade2(t,a,b), patch(t([1 2 2 1]),[a a b b],[.93 .93 .93],'EdgeColor','none'); end
function a = pick(A,n,f,U), i = find(strcmp({A.name},n) & [A.f]==f & abs([A.U0]-U)<1e-9,1); a = A(i); end
function a = pickw(W,n,d,P0), i = find(strcmp({W.name},n) & abs([W.d]-d)<1e-9 & [W.P0]==P0,1); a = W(i); end
function c = incident(a,o)                            % phase speed of the incident plane wave in a uniform duct
x = a.x(:); p = a.p(:).*exp(1i*a.ph(:)); M = a.U0/343; k = 2*pi*a.f/343; A = nan(size(x)); c = A; n = 24; i = find(o(:).'); N = numel(x);
for q = i, j = max(q-n,1):min(q+n,N); X = x(j)-x(q); z = [exp(-1i*k/(1+M)*X) exp(1i*k/(1-M)*X)]\p(j); A(q) = z(1); end
for q = i(13:end-12), j = q-12:q+12; s = polyfit(x(j),unwrap(angle(A(j))),1); c(q) = -2*pi*a.f/s(1); end
end
function m = redblue(n), a = linspace(0,1,ceil(n/2)).'; m = [a*[.95 .9 .85]+(1-a)*[.02 .19 .38]; flipud(a(1:end-1))*[.95 .9 .85]+(1-flipud(a(1:end-1)))*[.55 0 .1]]; end
function m = parula_safe, if exist('parula','file') || exist('parula','builtin'), m = parula(64); else, m = viridis(64); end, end
function finish(k)
f = gcf; n = fullfile('..','figures',sprintf('fig%02d',k)); set(findall(f,'Type','axes'),'FontSize',8);
if exist('OCTAVE_VERSION','builtin'), print(f,[n '.pdf'],'-dpdf'); print(f,[n '.png'],'-dpng','-r300');
else, savefig(f,[n '.fig']); exportgraphics(f,[n '.pdf'],'ContentType','vector'); exportgraphics(f,[n '.png'],'Resolution',300); end
end
