% Grid refinement, and concentration / wall loss with controls (no sound, straight duct)
k=0;
for dx=[1e-3 5e-4 2.5e-4]
  P=abh_params('throat','f0',1300,'dx',dx); S=abh_fdfd(P); B=abh_beta(S,4*P.Lam);
  j=find(B.x>P.xa+P.Nc*P.Lam+.01 & B.x<P.xa+P.L-.015); q=polyfit(B.x(j),unwrap(angle(S.p(j,1))),1); k=k+1;
  gr(k,:)=[dx S.R S.T -P.w/q(1) 1/mean(1./B.beta1(j))]; disp(gr(k,:));
end
n=24; e=2e-5; dv=[1 2 5 10]*1e-6; ny=12;
cs={{'throat','f0',1300},{'straight18','f0',1800,'U0',20}}; lev=[0 500 1000 1500 2000];
for c=1:2
  P=abh_params(cs{c}{:}); S=abh_fdfd(P); T=1/P.f0; ys=((1:ny)-.5)/ny*P.R*.9; xe=P.xa+P.L+.01;
  [tt,yy,dd]=ndgrid((0:n-1)/n*T,ys,dv); m=numel(tt); r3=@(a) reshape(repmat(a(:).',3,1),1,[]);
  x0=(P.xa-.03)+repmat([0 e 0],1,m); y0=r3(yy)+repmat([0 0 e],1,m);
  for l=1:numel(lev)
    R=track_particles(S,lev(l),r3(dd),600,x0,y0,r3(tt),.035-(c==2)*.012);
    a=1:3:3*m; X=R.x; Y=R.y; ar=((X(:,a+1)-X(:,a)).*(Y(:,a+2)-Y(:,a))-(X(:,a+2)-X(:,a)).*(Y(:,a+1)-Y(:,a)))/e^2;
    C=nan(1,m); TA=C; for i=1:m, b=find(X(:,a(i))>xe,1); if ~isempty(b), C(i)=1/abs(ar(b,i)); TA(i)=interp1(X(b-1:b,a(i)),R.t(b-1:b),xe); end, end
    CC(:,:,:,l,c)=reshape(C,n,ny,[]); TT(:,:,:,l,c)=reshape(TA,n,ny,[]);
    fprintf('%d %d\n',c,l);
  end
end
f0s=[1300 1800];
save('-v7',fullfile('..','res','controls.mat'),'gr','CC','TT','lev','dv','f0s');
