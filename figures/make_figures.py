"""Figures of the paper, from the .mat files written by run_1..run_6 (Python 3, numpy, scipy, matplotlib)."""
import sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.io import loadmat
H=Path(__file__).resolve().parent; RES=Path(sys.argv[1]) if len(sys.argv)>1 else H.parent/'res'; OUT=H
plt.rcParams.update({'font.size':8.5,'axes.labelsize':8.5,'axes.titlesize':8.5,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.5,
 'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'axes.titlelocation':'left','lines.linewidth':1.4,'savefig.dpi':300,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','pdf.fonttype':42})
BL,OR,GN,RD,PU,GY='#0072B2','#E69F00','#009E73','#D55E00','#7B4FA3','#6B6B6B'
c0,rho,mu,gam,Pr=343.,1.21,1.81e-5,1.4,.707; Lam=.0075
def L(n): return loadmat(RES/n,squeeze_me=True)
def slit(w,d):
    s=d/2*np.sqrt(1j*w*rho/mu); t=s*np.sqrt(Pr)
    r=rho/(1-np.tanh(s)/s); C=(1+(gam-1)*np.tanh(t)/t)/(rho*c0**2)
    return w*np.sqrt(r*C),np.sqrt(r/C)
def adm(f,D,d,dl=0): 
    w=2*np.pi*f; k,Z=slit(w,d); return d/Lam/(Z/(1j*np.tan(k*D))+1j*w*rho*dl)
def kloc(f,h,D,d,U=0,bc='vel',dl=0):
    """downstream wavenumber, same relation as local_k.m"""
    w=2*np.pi*f; Y=adm(f,D,d,dl); q=np.sqrt(-1j*w*rho*Y/h+0j)
    for _ in range(100):
        F=q*np.tanh(q*h)+1j*w*rho*Y; q=q-F/(np.tanh(q*h)+q*h/np.cosh(q*h)**2)
    k=np.sqrt((w/c0)**2+q*q); k=k if k.real>0 else -k
    def res(k,u):
        O=w-u*k; Q=np.sqrt(k*k-(O/c0)**2+0j); r=-1j*O*rho*Y*(O/w if bc=='disp' else 1); return Q*np.tanh(Q*h)-r
    if U:
        for u in np.linspace(0,U,41):
            for _ in range(40):
                e=1e-6*k; F=res(k,u); dk=F*e/(res(k+e,u)-F); k=k-dk
                if abs(dk)<1e-11*abs(k): break
    return k
def lab(ax,s,dx=-.14,dy=1.04): ax.text(dx,dy,'('+s+')',transform=ax.transAxes,fontweight='bold',fontsize=9.5,va='bottom')
def save(fig,n): fig.savefig(OUT/(n+'.pdf'),bbox_inches='tight'); fig.savefig(OUT/(n+'.png'),bbox_inches='tight',dpi=200); plt.close(fig)
def spl(p): return 20*np.log10(np.asarray(p)/np.sqrt(2)/2e-5)
def abh(ax,L0,L1=0,**k): ax.axvspan(L1,L0,color='#EDEDED',zorder=0,lw=0,**k)

def f01():
    fig,ax=plt.subplots(2,1,figsize=(7,4.6),sharex=True)
    def duct(a,h,D,xc,d,x):
        y=h(x); a.fill_between(x,y,125,color='#C9CDD2',lw=0); a.fill_between(x,-125,-y,color='#C9CDD2',lw=0)
        for X,Q in zip(xc,D):
            t=h(np.array([X-d/2,X+d/2])).max()
            for s in(1,-1): a.add_patch(Rectangle((X-d/2,s*(t-.5) if s>0 else -t-Q),d,Q+.5,color='white',lw=0))
        a.plot(x,y,'k',lw=.8); a.plot(x,-y,'k',lw=.8); a.set_ylim(-125,125); a.set_ylabel('y (mm)'); a.axhline(0,color=GY,lw=.6,ls=(0,(8,3,2,3)))
    x=np.linspace(-60,340,3000); N=20; xi=np.linspace(0,1,N)
    duct(ax[0],lambda x:47+0*x,3.5+66.5*xi**(1/2.8),(np.arange(N)+.5)*7.5,3.5,x); ax[0].set_title('(a) Straight silencer, m = 1/2.8 (d = 3.5 mm, L = 150 mm)')
    def h(x):
        s=np.clip(x/52.5,0,1); y=47-42*(1-np.cos(np.pi*s))/2; q=np.clip((x-172.5)/120,0,1); return np.where(x>172.5,5+42*(1-np.cos(np.pi*q))/2,y)
    n=23; xi=np.minimum((np.arange(n)+1)/7,1); duct(ax[1],h,6+58*xi,(np.arange(n)+.5)*7.5,6,x); ax[1].set_title('(b) Converging ABH with slow-sound throat (d = 6 mm, throat half-height 5 mm)')
    for a,U in zip(ax,('$U_0$','$U_0$')): a.annotate('',(-22,0),(-52,0),arrowprops=dict(arrowstyle='->',color=BL,lw=1.6)); a.text(-50,8,U+' , sound',color=BL,fontsize=7.5)
    for x0,x1,t in((0,52.5,'graded inlet'),(52.5,172.5,'throat: $U_t$ = 9.4 $U_0$'),(172.5,292.5,'diffuser')):
        ax[1].annotate('',(x0,-104),(x1,-104),arrowprops=dict(arrowstyle='<->',lw=.8)); ax[1].text((x0+x1)/2,-119,t,ha='center',fontsize=7.5)
    ax[1].set_xlabel('Axial position x (mm)'); ax[0].set_xlim(-60,340); fig.tight_layout(); save(fig,'fig01_geometry')

def f02():
    s=L('spectra.mat'); f=s['f']; RT=s['RT']; fig,ax=plt.subplots(2,3,figsize=(7.2,4.1),sharex=True,sharey=True)
    def tm(F,m,dl):
        w=2*np.pi*F;k=w/c0;Z=rho*c0;c,q=np.cos(k*Lam/2),np.sin(k*Lam/2);A=np.array([[c,1j*Z*q],[1j*q/Z,c]]);T=np.eye(2)
        for x in np.linspace(0,1,20): T=T@A@np.array([[1,0],[adm(F,.0035+.0665*x**m,.0035,dl)*Lam/.047,1]])@A
        v=T@np.array([1,1/Z]);a=(v[0]+Z*v[1])/2;r,t=abs((v[0]-Z*v[1])/2/a)**2,abs(1/a)**2;return r,t,1-r-t
    for i,(c,m,n) in enumerate(((1,2,'m = 2'),(2,1/2.8,'m = 1/2.8'))):
        a0=np.array([tm(F,m,0) for F in f]);a1=np.array([tm(F,m,.0033) for F in f]);d=np.c_[RT[:,0,c],RT[:,1,c],1-RT[:,0,c]-RT[:,1,c]]
        for j,t in enumerate(('Reflected power','Transmitted power','Dissipated power')):
            a=ax[i,j];a.plot(f,d[:,j],color=BL,label='finite differences');a.plot(f,a1[:,j],'--',color=RD,lw=1.1,label='transfer matrix, end correction 3.3 mm');a.plot(f,a0[:,j],':',color=GY,lw=1.1,label='transfer matrix, none')
            a.set_ylim(-.02,1.03);a.set_xlim(400,2000)
            if i==0:a.set_title(t)
            if j==0:a.set_ylabel(n)
            if i==1:a.set_xlabel('Frequency (Hz)')
    h,l=ax[0,0].get_legend_handles_labels();fig.tight_layout(rect=(0,.06,1,1));fig.legend(h,l,ncol=3,loc='lower center');save(fig,'fig02_validation')

def f03():
    D=L('fdtd.mat')['D'];D=np.atleast_1d(D);fig,ax=plt.subplots(2,len(D),figsize=(7.2,4.2))
    nm={'straight18':'straight, m = 1.8'};
    for i,d in enumerate(D):
        a=ax[0,i];x=d['x']*1e3;a.plot(x,abs(d['pf']),color=BL,label='harmonic');a.plot(x[::14],abs(d['pt'])[::14],'o',ms=2.6,color=RD,label='time domain');a.set_xlim(-140,x.max()-80);a.set_ylim(0)
        a.set_title(f"{nm.get(str(d['name']),'throat')}\n{int(d['f0'])} Hz, $U_0$ = {int(d['U0'])} m/s");a.set_xlabel('x (mm)')
        b=ax[1,i];t=d['t']*1e3;q=abs(d['pf']);s=np.interp(-50,x,q)/abs(d['p'][0][-400:]).max()
        for k,(n,c) in enumerate((('upstream',GY),('in the array',BL),('downstream',OR))): b.plot(t,d['p'][k]*s,color=c,lw=.8,label=n)
        b.set_xlabel('Time (ms)');b.set_xlim(0,t[-1])
    ax[0,0].set_ylabel('|p| on axis / incident');ax[1,0].set_ylabel('p / incident');ax[0,0].legend(loc='lower left');fig.tight_layout(rect=(0,.05,1,1));h,l=ax[1,0].get_legend_handles_labels();fig.legend(h,l,ncol=3,loc='lower center');save(fig,'fig03_time_domain')

AX=None
def case(n,f,U):
    global AX
    if AX is None: AX=L('axis.mat')['A']
    return [a for a in AX if a['name']==n and a['f']==f and a['U0']==U][0]
def split(a,out):
    """incident-wave phase speed in the uniform ducts by two-wave fits"""
    x=a['x'];p=a['p']*np.exp(1j*a['ph']);M=a['U0']/c0;k=2*np.pi*a['f']/c0;kp,km=k/(1+M),k/(1-M);n=24;c=np.full(x.size,np.nan);A=c+0j
    for i in np.where(out)[0]:
        j=slice(max(i-n,0),i+n+1);X=x[j]-x[i];A[i]=np.linalg.lstsq(np.c_[np.exp(-1j*kp*X),np.exp(1j*km*X)],p[j],rcond=None)[0][0]
    ii=np.where(out)[0]
    for i in ii[12:-12]:
        j=np.arange(i-12,i+13)
        if out[j].all(): c[i]=-2*np.pi*a['f']/np.polyfit(x[j],np.unwrap(np.angle(A[j])),1)[0]
    return c
def f04():
    fig,ax=plt.subplots(2,2,figsize=(7.2,4.8),sharex=True,sharey=True)
    for i,(n,f,t,m) in enumerate((('straight18',1000,'m = 1.8, 1000 Hz (below cavity resonance)',1.8),('straight18',1800,'m = 1.8, 1800 Hz (above resonance of the deep cavities)',1.8),('convex28',1000,'m = 1/2.8, 1000 Hz',1/2.8),('convex28',1200,'m = 1/2.8, 1200 Hz',1/2.8))):
        a=ax.flat[i];abh(a,150)
        for U,c in((0,BL),(20,RD)):
            q=case(n,f,U);x=q['x'];ins=(x>.004)&(x<.146);a.plot(x[ins]*1e3,q['c'][ins],color=c,label=f'$U_0$ = {U} m/s')
            for o in((x>-.13)&(x<-.02),(x>.18)&(x<.31)): a.plot(x*1e3,split(q,o),color=c)
        X=np.linspace(0,1,120);DD=.0035+.0665*X**m;ok=DD+.0033<.97*c0/f/4;a.plot(X[ok]*150,[2*np.pi*f/kloc(f,.047,z,.0035,0,dl=.0033).real for z in DD[ok]],'k--',lw=.9,label='local relation, $U_0$ = 0')
        a.axhline(c0,color=GY,lw=.6,ls=':');a.set_ylim(0,900);a.set_xlim(-130,310);a.set_title(t);lab(a,'abcd'[i],-.1)
        if i>1:a.set_xlabel('x (mm)')
        if i%2==0:a.set_ylabel('Phase speed (m/s)')
    ax[0,0].legend(loc='upper right');fig.tight_layout();save(fig,'fig04_phase_speed_straight')

def f05():
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.9));cs=np.linspace(1,120,300)
    for U,c in((0,GY),(20,BL),(47,GN),(80,RD)): ax[0].plot(cs,U/2+np.sqrt(U*U/4+cs**2),color=c,label=f'U = {U} m/s'); ax[0].plot(cs[:3],[U]*3,color=c,marker='<',ms=3,lw=0) if U else None
    ax[0].set_xlabel('No-flow phase speed $c_s$ (m/s)');ax[0].set_ylabel('Phase speed with flow c (m/s)');ax[0].legend();ax[0].set_xlim(0,120);ax[0].set_ylim(0,180);lab(ax[0],'a')
    for U,c in((0,GY),(20,BL),(47,GN),(80,RD)): ax[1].semilogy(cs,rho*(np.sqrt(U*U/4+cs**2)-U/2)**2,color=c)
    ax[1].semilogy(cs,rho*cs**2,'k--',lw=.9);ax[1].text(62,6500,'continuity of displacement\n(any U) = no flow',fontsize=7,ha='right');ax[1].set_ylim(20,2e4);ax[1].set_xlim(0,120)
    ax[1].set_xlabel('No-flow phase speed $c_s$ (m/s)');ax[1].set_ylabel(r'Local pressure for $\beta$ = 1 (Pa)');b=ax[1].twinx();b.set_ylim(spl(20),spl(2e4));b.set_ylabel('dB re 20 µPa');b.spines['right'].set_visible(True);lab(ax[1],'b')
    fig.tight_layout();save(fig,'fig05_flow_locking')

def f06():
    fig,ax=plt.subplots(1,3,figsize=(7.2,2.9),sharey=True);f=np.linspace(600,1500,46);D=np.linspace(.03,.09,46)
    for i,(h,U,t) in enumerate(((.047,20,'duct half-height 47 mm\nU = 20 m/s'),(.005,0,'throat 5 mm\nU = 0'),(.005,47,'throat 5 mm\nU = 47 m/s'))):
        Z=np.full((D.size,f.size),np.nan)
        for a in range(D.size):
            for b in range(f.size):
                if D[a]+.0033<.985*c0/f[b]/4: 
                    k=kloc(f[b],h,D[a],.006,U,dl=.0033*0); c=2*np.pi*f[b]/k.real; Z[a,b]=rho*(c-U)**2 if c>0 else np.nan
        m=ax[i].contourf(f,D*1e3,np.log10(Z),levels=np.arange(1.5,5.3,.25),cmap='viridis',extend='both');cc=ax[i].contour(f,D*1e3,Z,levels=[1000,4000,16000],colors='w',linewidths=.8);ax[i].clabel(cc,fmt=lambda v:f'{v/1e3:g} kPa',fontsize=6.5)
        ax[i].set_title(t);ax[i].set_xlabel('Frequency (Hz)');ax[i].text(1130,83,'past\nresonance',fontsize=7,color=GY)
        if i==2: ax[i].plot(1300,64,'o',mfc=RD,mec='w',ms=6)
    ax[0].set_ylabel('Cavity depth (mm)');fig.tight_layout(rect=(0,0,.9,1));cb=fig.colorbar(m,cax=fig.add_axes([.915,.2,.015,.62]),ticks=[2,3,4,5]);cb.ax.set_yticklabels(['0.1','1','10','100']);cb.set_label(r'$\rho_0(c-U)^2$ (kPa)');save(fig,'fig06_design_map')

def f07():
    fig,ax=plt.subplots(3,1,figsize=(7.2,5.6),sharex=True)
    for a,(n,t) in zip(ax,((4,'Straight, m = 1.8, 1800 Hz, $U_0$ = 20 m/s'),(12,'Straight, m = 1/2.8, 1200 Hz, $U_0$ = 20 m/s'),(18,'Throat, 1300 Hz, $U_0$ = 5 m/s'))):
        m=L(f'map{n}.mat');p=np.ma.masked_invalid(m['pm']).real;dx=float(m['dx']);nx,ny=p.shape;y=(np.arange(ny)+.5)*dx*1e3;x=((np.arange(nx)+.5)*dx-float(m['xa']))*1e3
        a.set_facecolor('#C9CDD2');im=a.pcolormesh(x,np.r_[-y[::-1],y],np.ma.concatenate([p[:,::-1],p],1).T,cmap='RdBu_r',vmin=-1.3,vmax=1.3,shading='nearest',rasterized=True);a.set_title(t);a.set_ylabel('y (mm)');a.set_xlim(-130,320);a.set_ylim(-118,118)
    ax[2].set_xlabel('x (mm)');fig.tight_layout(rect=(0,0,.92,1));cb=fig.colorbar(im,cax=fig.add_axes([.93,.3,.013,.4]));cb.set_label('p / incident amplitude');save(fig,'fig07_field_maps')

def f08():
    fig,ax=plt.subplots(3,1,figsize=(7.0,6.0),sharex=True);fs=((1200,GY,'-'),(1280,OR,'-'),(1300,BL,'-'),(1320,RD,'-'))
    for f,c,s in fs:
        q=case('throat',f,5);x=q['x']*1e3;i=(x>10)&(x<158);ax[0].plot(x[i],q['c'][i],color=c,label=f'{f} Hz');ax[1].plot(x[(x>-60)&(x<200)],q['u'][(x>-60)&(x<200)]*rho*c0,color=c);ax[2].semilogy(x[i],q['beta1'][i]/1e3,color=c)
    q=case('throat',1300,5);x=q['x']*1e3;ax[0].plot(x,q['U'],'k--',lw=1.2,label='mean flow U(x)');ax[0].set_ylim(0,300);ax[0].set_ylabel('Phase speed (m/s)');ax[0].legend(ncol=3,loc='upper right')
    s=case('convex28',1200,20);z=s['x']*1e3;i=(z>4)&(z<146);ax[2].semilogy(z[i],s['beta1'][i]/1e3,color=PU,ls='-.',label='straight, m = 1/2.8, 1200 Hz');s=case('straight18',1800,20);ax[2].semilogy(z[i],s['beta1'][i]/1e3,color=PU,ls=':',label='straight, m = 1.8, 1800 Hz')
    ax[1].set_ylabel('|u| on axis\n/ incident velocity');ax[1].set_ylim(0);ax[2].axhline(1,color='k',lw=.7,ls=':');ax[2].set_ylabel(r'$\beta$ at 1 kPa incident');ax[2].legend(loc='center right',bbox_to_anchor=(1,.62));ax[2].set_xlabel('x (mm)');ax[2].set_xlim(-60,200);ax[2].set_ylim(.01,1e3);ax[2].text(-58,1.25,r'$\beta$ = 1',fontsize=7.5)
    for a,l in zip(ax,'abc'): abh(a,172.5,52.5);lab(a,l,-.1,1.0)
    fig.tight_layout();save(fig,'fig08_throat_axis')

def f09():
    Q=L('trains.mat')['Q'];fig,ax=plt.subplots(3,3,figsize=(7.2,6.8),sharey='row')
    for i,q in enumerate(Q):
        a=ax[i//3,i%3];t=q['t']*1e3;x=q['x']*1e3;L0=q['L']*1e3
        for j in range(x.shape[1]): a.plot(t,x[:,j],color=[BL,OR,GN][j%3],lw=.8)
        a.axhspan(0,L0,color='#EDEDED',zorder=0,lw=0);a.set_ylim(-30,L0+90)
        T=1e3/q['f'];tc=np.array([np.interp(L0,x[:,j][~np.isnan(x[:,j])],t[~np.isnan(x[:,j])]) for j in range(12)]);w=12*T/3*1.0;a.set_xlim(tc.min()-(10 if i>5 else 7),tc.max()+(4 if i>5 else 3.5))
        if i<3:a.set_title(f"incident {q['P0']/1e3:g} kPa"+(f" ({spl(q['P0']):.0f} dB)" if q['P0'] else ''))
        if i%3==0:a.set_ylabel(('straight, m = 1.8','straight, m = 1/2.8','throat')[i//3]+'\nx (mm)')
        if i>5:a.set_xlabel('Time (ms)')
    fig.tight_layout();save(fig,'fig09_trajectories')

def f10():
    d=L('particles.mat');lev=d['lev'];rr=d['rr'];fig,ax=plt.subplots(1,3,figsize=(7.2,2.8));n=(r'1 µm',r'2 µm',r'5 µm',r'10 µm');mk='osD^'
    for q,c in enumerate((GY,BL,OR,RD)): ax[0].plot(lev/1e3,rr[0,:,q],color=c,marker=mk[q],ms=3.5,label=n[q])
    ax[0].set_title('throat, 1300 Hz');ax[0].legend(loc='lower right');ax[0].set_ylabel('Grouping number r')
    for c,co,l,m in((0,BL,'throat, 1300 Hz','s'),(2,GN,'throat, 1200 Hz','v'),(3,PU,'straight, m = 1.8','o'),(4,GY,'straight, m = 1/2.8','x')): ax[1].plot(lev/1e3,rr[c,:,1],color=co,marker=m,ms=3.5,label=l)
    ax[1].set_title('2 µm particles');ax[1].legend(loc='upper left',fontsize=6.8)
    for a in ax[:2]:a.set_xlabel('Incident amplitude (kPa)');a.set_ylim(0,1.03)
    ax[1].set_ylim(0,1.5);ax[1].set_yticks([0,.2,.4,.6,.8,1])
    f=d['f'];ax[2].plot(f,d['rf'][:,0],color=BL,marker='s',ms=3.5,label='r, 2 µm');ax[2].plot(f,d['rf'][:,1],color=OR,marker='D',ms=3.5,label='r, 5 µm');ax[2].plot(f,1e3/d['P1f'],'k--',lw=1,label=r'1/$\langle\beta\rangle$');ax[2].set_title('throat, 1 kPa');ax[2].set_xlabel('Frequency (Hz)');ax[2].legend(loc='upper left');ax[2].set_ylim(0,2.2)
    for a,l in zip(ax,'abc'):lab(a,l,-.2)
    fig.tight_layout();save(fig,'fig10_grouping_number')

def f11():
    d=L('controls.mat');C=d['CC'];lev=d['lev'];dv=d['dv']*1e6;fig,ax=plt.subplots(1,2,figsize=(7.2,2.9));out={}
    for q,c in enumerate((GY,BL,OR,RD)):
        m=[np.nanmedian(C[:,:,q,l,0]) for l in range(5)];e=[np.nanpercentile(C[:,:,q,l,0],(25,75)) for l in range(5)];e=np.array(e)
        ax[0].errorbar(lev/1e3+.02*(q-1.5),m,[m-e[:,0],e[:,1]-m],color=c,marker='osD^'[q],ms=3.5,capsize=2,label=f'{dv[q]:g} µm')
        lost=[100*np.isnan(C[:,:,q,l,0]).mean() for l in range(5)];ax[1].plot(lev/1e3,lost,color=c,marker='osD^'[q],ms=3.5);out[dv[q]]=(np.round(m,2),np.round(lost,0),[round(float(np.nanmedian(C[:,:,q,l,1])),3) for l in range(5)],[round(100*np.isnan(C[:,:,q,l,1]).mean(),1) for l in range(5)])
    ax[0].set_yscale('log');ax[0].set_ylim(.7,250);ax[0].set_yticks([1,2,5,10,20,50,100]);ax[0].set_yticklabels(['1','2','5','10','20','50','100']);ax[0].minorticks_off();ax[0].axhline(1,color='k',lw=.6,ls=':');ax[0].set_ylabel('Concentration at throat outlet\n/ inlet concentration');ax[1].set_ylabel('Particles reaching the walls\nor cavities (%)');ax[0].legend(loc='upper left',ncol=2);ax[1].set_ylim(0,100)
    for a,l in zip(ax,'ab'):a.set_xlabel('Incident amplitude (kPa)');lab(a,l)
    fig.tight_layout();save(fig,'fig11_concentration');return out

def f12():
    """orthokinetic kernel from local field: slip of two sizes at the Doppler-shifted frequency"""
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.9));out={}
    def ker(q,d1,d2,P0):
        t=[600*d*d/(18*mu) for d in(d1,d2)];w=2*np.pi*q['f'];k=w/q['c'];wd=abs(w-k*q['U']);H=[1/(1+1j*wd*T) for T in t];return np.pi/4*(d1+d2)**2*(2/np.pi)*P0*q['u']*abs(H[0]-H[1])
    for n,f,U,c,l,s in(('throat',1100,5,GN,'throat, 1100 Hz','-'),('throat',1300,5,BL,'throat, 1300 Hz','-'),('straight18',1800,20,PU,'straight, m = 1.8, 1800 Hz',':'),('convex28',1200,20,GY,'straight, m = 1/2.8, 1200 Hz','--')):
        q=case(n,f,U);x=q['x']*1e3;i=(x>10)&(x<158 if n=='throat' else x<146);K=ker(q,1e-6,5e-6,1000.);ax[0].plot(x[i],K[i]*1e12,color=c,ls=s,label=l)
        dt=np.trapezoid(K[i]/q['U'][i],q['x'][i]);out[l]=(float(np.mean(K[i])),float(dt),float(np.trapezoid(1/q['U'][i],q['x'][i])))
    ax[0].set_xlabel('x (mm)');ax[0].set_ylabel('Collision kernel, 1 and 5 µm\n($10^{-12}$ m³/s), 1 kPa');ax[0].legend(fontsize=6.8,loc='upper right');ax[0].set_ylim(0,ax[0].get_ylim()[1]*1.6);lab(ax[0],'a')
    N=np.logspace(9,13,50)
    for (l,v),c,s in zip(out.items(),(GN,BL,PU,GY),('-','-',':','--')): ax[1].loglog(N,100*(1-np.exp(-v[1]*N)),color=c,ls=s)
    ax[1].set_xlabel('Number density of 5 µm collectors (m$^{-3}$)');ax[1].set_ylabel('1 µm particles collected\nin one pass (%)');ax[1].set_ylim(1e-4,150);b=ax[1].secondary_xaxis('top',functions=(lambda n:n*600*np.pi/6*(5e-6)**3*1e3,lambda m:m/(600*np.pi/6*(5e-6)**3*1e3)));b.set_xlabel('mass load of collectors (g/m³)',fontsize=7.5);ax[1].spines['top'].set_visible(True);lab(ax[1],'b',dy=1.12);fig.tight_layout();save(fig,'fig12_collisions');return out

def f13():
    P=abh_=None;f=np.array([1000,1100,1200,1250,1280,1300,1320,1340]);A=[case('throat',F,5) for F in f];fig,ax=plt.subplots(1,2,figsize=(7.2,2.7))
    ax[0].plot(f,[a['ct'] for a in A],'s',color=BL,ms=4.5,label='finite differences');F=np.linspace(1000,1338,60);G=F[F<1318];ax[0].plot(F[F<1322],[2*np.pi*g/kloc(g,.005,.064,.006,47).real for g in F[F<1322]],'k-',lw=1,label='local relation, velocity continuity');ax[0].plot(F,[2*np.pi*g/kloc(g,.005,.064,.006,47,'disp').real for g in F],color=RD,ls='--',lw=1,label='local relation, displacement');ax[0].plot(G,[2*np.pi*g/kloc(g,.005,.064,.006,0).real for g in G],color=GY,ls=':',lw=1.2,label='local relation, no flow');ax[0].axhline(47,color=GN,lw=.9);ax[0].text(1003,38,'U in the throat',color=GN,fontsize=7.5)
    ax[0].set_ylim(0,200);ax[0].set_ylabel('Phase speed in the throat (m/s)');ax[0].legend(fontsize=6.8,loc='upper right',bbox_to_anchor=(1.03,1.03))
    ax[1].plot(f,[-10*np.log10(a['T']) for a in A],color=BL,marker='s',ms=4,label='transmission loss (dB)');ax[1].plot(f,[100*(1-a['R']-a['T']) for a in A],color=OR,marker='D',ms=4,label='dissipated power (%)');ax[1].plot(f,[100*a['R'] for a in A],color=GY,marker='o',ms=4,label='reflected power (%)');ax[1].legend(loc='center left',bbox_to_anchor=(0,.45));ax[1].set_ylim(0,100)
    for a,l in zip(ax,'ab'):a.set_xlabel('Frequency (Hz)');lab(a,l)
    fig.tight_layout();save(fig,'fig13_throat_spectrum')

if __name__=='__main__':
    for k in(f01,f02,f03,f04,f05,f06,f07,f08,f09,f10,f11,f12,f13):
        try:
            r=k(); print(k.__name__,'ok',r or '')
        except Exception as e: print(k.__name__,'FAILED',type(e).__name__,e)
