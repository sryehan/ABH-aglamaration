% Small trains (12 particles, three per acoustic period) for the x-t diagrams
k = 0;
for c = {{'straight18','f0',1800,'U0',20},{'convex28','f0',1200,'U0',20},{'throat','f0',1300}}
  P = abh_params(c{1}{:}); S = abh_fdfd(P);
  for P0 = [0 1000 2000]
    t0 = (0:11)/3/P.f0; k=k+1;
    R = track_particles(S,P0,2e-6,600,(P.xa-.03)*ones(1,12),zeros(1,12),t0,.034);
    Q(k).name=P.name; Q(k).P0=P0; Q(k).t=R.t; Q(k).x=R.x-P.xa; Q(k).f=P.f0; Q(k).L=P.L;
  end
end
% two-dimensional check: small triangles released over the channel height
P = abh_params('throat','f0',1300); S = abh_fdfd(P); n=24; T=1/P.f0; e=2e-5; ys=[0 .15 .3 .45 .6 .75]*P.R; 
for P0=[1000 2000], for q=1:numel(ys)
  t0=kron((0:n-1)/n*T,[1 1 1]); x0=(P.xa-.03)+repmat([0 e 0],1,n); y0=ys(q)+repmat([0 0 e],1,n);
  for dd=1:2, dv=[2e-6 5e-6];
  R=track_particles(S,P0,dv(dd),600,x0,y0,t0,.035); 
  a=1:3:3*n; X=R.x; Y=R.y; ar=((X(:,a+1)-X(:,a)).*(Y(:,a+2)-Y(:,a))-(X(:,a+2)-X(:,a)).*(Y(:,a+1)-Y(:,a)))/e^2;
  conc{P0/1000,q,dd}=1./abs(ar); xc{P0/1000,q,dd}=X(:,a)-P.xa; dep(P0/1000,q,dd)=1-mean(R.alive(a) | max(X(:,a))>P.xa+P.L+.01);
  [r2(P0/1000,q,dd)]=grouping_number(struct('x',X(:,a),'t',R.t),P.xa+P.L+.01,P.w); end
end, end
save('-v7',fullfile('..','res','trains.mat'),'Q','conc','xc','dep','r2','ys');
