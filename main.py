# To run this code, type py -3.11 main.py in the terminal
from pathlib import Path  
from time import perf_counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bokeh.plotting import figure, save
from bokeh.models import ColumnDataSource, Slider, CustomJS, HoverTool, Div
from bokeh.layouts import column
from bokeh.resources import INLINE
from src.model import TrussModel
from src.linear_solvers import LinearSolverSuite as LS
from src.root_finders import RootFinderSuite as RF, f, df, g, dg
from src.interpolation import InterpolatorSuite as IP
from src.differentiation import DifferentiationAnalyzer as DA, exact
from src.error_analyzer import ErrorAnalyzer as EA

ROOT=Path(__file__).resolve().parent; DATA=ROOT/'data'; FIG=ROOT/'figures'
DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
def table(name,rows):
    d=pd.DataFrame(rows); d.to_csv(DATA/(name+'.csv'),index=False); return d
def savefig(fig,name):
    fig.tight_layout(); fig.savefig(FIG/(name+'.png'),dpi=300); plt.close(fig)

def run():
    m=TrussModel(); A,b=m.reduced(); ref=np.linalg.solve(A,b) # verification only
    rows=[]; histories={}
    # Tune SOR using spectral radius; no claim of analytical optimum.
    D=np.diag(np.diag(A)); L=np.tril(A,-1); U=np.triu(A,1)
    candidates=np.arange(1.0,1.96,.05)
    # custom LU used to form iteration matrix one column at a time
    def rho(w):
        B=np.column_stack([LS.lu(D+w*L, c) for c in ((1-w)*D-w*U).T]); return max(abs(np.linalg.eigvals(B)))
    omega=min(candidates,key=rho)
    for name,solver in [('Gaussian',LS.gaussian),('LU',LS.lu),('Jacobi',None),('Gauss-Seidel',None),('SOR',None)]:
        t=perf_counter()
        if solver: x=solver(A,b); count=0; ok=True
        else:
            x,h,ok=LS.iterative(A,b,name,omega if name=='SOR' else 1.0); histories[name]=h; count=len(h)
        rows.append(dict(method=name,iterations=count,converged=ok,residual_N=np.linalg.norm(A@x-b),max_diff_m=max(abs(x-ref)),runtime_ms=(perf_counter()-t)*1000,condition=np.linalg.cond(A)))
    linear=table('linear',rows)
    disp,R,N=m.recover(LS.gaussian(A,b)); eq=table('equilibrium',[dict(RAx=R[0],RAy=R[1],RBy=R[13],total_load=-m.F.sum(),vertical_error=abs(R[1]+R[13]+m.F.sum()),moment_error_Nm=abs(R[13]*24+sum(m.nodes[:,0]*m.F[1::2])),SOR_omega=omega,jacobi_rho=max(abs(np.linalg.eigvals(np.eye(len(b))-A/np.diag(A)[:,None]))))])
    members=table('member_forces',[dict(member=i+1,start=a+1,end=b+1,force_N=n,state='Tension' if n>1e-6 else 'Compression' if n<-1e-6 else 'Zero') for i,((a,b),n) in enumerate(zip(m.members,N))])
    table('displacements',[dict(node=i+1,x=x,y=y,ux=disp[2*i],uy=disp[2*i+1]) for i,(x,y) in enumerate(m.nodes)])
    fig,ax=plt.subplots(figsize=(8,3)); xy=m.nodes+50*disp.reshape(-1,2)
    for (i,j),n in zip(m.members,N):
        ax.plot(*m.nodes[[i,j]].T,'--',color='gray',alpha=.55); ax.plot(*xy[[i,j]].T,color='tab:blue' if n>1e-6 else 'tab:red' if n<-1e-6 else 'gray',lw=2)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0],[0],color='gray',ls='--',label='Original'),Line2D([0],[0],color='tab:blue',label='Tension'),Line2D([0],[0],color='tab:red',label='Compression')]); ax.set(xlabel='x (m)',ylabel='y (m)',title='Truss deformation (50×)'); ax.set_aspect('equal'); savefig(fig,'01_truss')
    fig,ax=plt.subplots(figsize=(7,4))
    for name,h in histories.items(): ax.semilogy(np.arange(1,len(h)+1),h,label=name)
    ax.set(xlabel='Iteration',ylabel='Relative residual',title='Iterative solver convergence'); ax.legend(); savefig(fig,'02_convergence')
    rr=[]; roots=[]; rh={}
    for k in range(1,5):
        a=k*np.pi+1e-5; b=(k+.5)*np.pi-1e-5
        root,_=RF.bisection(g,a,b); root,_=RF.newton(g,dg,root); roots.append(root)
        for label,fun,der in [('f',f,df),('g',g,dg)]:
            for name,call in [('Bisection',lambda: RF.bisection(fun,a,b)),('Secant',lambda: RF.secant(fun,b-.2,b-.1)),('Newton',lambda: RF.newton(fun,der,b-.1))]:
                z,h=call(); ok=abs(fun(z))<1e-12 and a<z<b
                rr.append(dict(mode=k,function=label,method=name,root=z,residual=abs(fun(z)),iterations=len(h)-(2 if name=='Secant' else 1 if name=='Newton' else 0),converged=ok,order=1.0 if name=='Bisection' and ok else EA.order(h,root) if ok else np.nan,relative_root_error=abs(z-root)/root));
                if k==1 and label=='g': rh[name]=abs(np.array(h)-root)
        # near-pole stress test: a point just to the right of the preceding pole
    rootdf=table('roots',rr)
    test=[]
    for z0 in [np.pi/2+.001, 1.5*np.pi-.000001, 1.5*np.pi+.001]:
        for label,fun,der in [('f',f,df),('g',g,dg)]:
            z,h=RF.newton(fun,der,z0); test.append(dict(initial=z0,function=label,root=z,residual=abs(fun(z)),first_mode=abs(z-roots[0])<1e-8,iterations=len(h)-1))
    table('pole_test',test)
    table('buckling',[dict(mode=i+1,z=z,K_eff=np.pi/z,Pcr_per_I_N_per_m4=z*z*m.E/m.Lc**2) for i,z in enumerate(roots)])
    fig,ax=plt.subplots(1,2,figsize=(9,3.5)); t=np.linspace(0,15,1000); ax[0].plot(t,g(t)); ax[0].axhline(0,color='gray'); ax[0].scatter(roots,[0]*4,color='tab:red'); ax[0].set(xlabel='z',ylabel='g(z)',title='First four modes')
    for name in ['Bisection','Newton']: ax[1].semilogy(np.maximum(rh[name],1e-16),label=name)
    ax[1].set(xlabel='Iteration / history index',ylabel='Absolute root error',title='First-mode convergence'); ax[1].legend(); savefig(fig,'03_roots')
    grid=np.linspace(0,24,2001); truth=exact(grid); interp=[]; sensors=[]; fig,axs=plt.subplots(1,3,figsize=(12,3.4))
    for n,ax in zip([5,9,13],axs):
        ax.plot(grid,1000*truth,'k',label='Reference')
        for kind in ['Uniform','Chebyshev']:
            x=IP.nodes(n,kind); y=exact(x); p=IP.lagrange(x,y,grid); q=IP.newton(x,y,grid)
            for a,b in zip(x,y): sensors.append(dict(degree=n,placement=kind,x_m=a,w_m=b))
            for name,est in [('Lagrange',p),('Newton',q)]:
                mx,rms=EA.metrics(est,truth); interp.append(dict(degree=n,placement=kind,method=name,max_error_m=mx,rms_error_m=rms,method_difference_m=max(abs(p-q))))
            ax.plot(grid,1000*p,label=kind); ax.scatter(x,1000*y,s=7)
        ax.set(title=f'Degree {n}',xlabel='x (m)',ylabel='w (mm)'); ax.legend(fontsize=8)
    table('sensors',sensors); idf=table('interpolation',interp); savefig(fig,'04_interpolation')
    # Evaluate synthetic reference, not the actual truss displacement field.
    x=np.linspace(.03,23.97,501); h=.01; diff=[]; fig,ax=plt.subplots(1,2,figsize=(9,3.5))
    for d,factor,axis,title in [(1,1,None,'Slope'),(2,-m.EI,ax[0],'Moment (N m)'),(3,-m.EI,ax[1],'Shear (N)')]:
        refd=factor*exact(x,d)
        if axis is not None: axis.plot(x,refd,'k',label='Reference')
        for order in [2,4]:
            est=factor*DA.fd(exact,x,h,d,order); mx,rms=EA.metrics(est,refd); diff.append(dict(quantity=title,accuracy=order,h_m=h,max_error=mx,rms_error=rms))
            if axis is not None: axis.plot(x,est,'--',label=f'FD O(h^{order})')
        if axis is not None: axis.set(xlabel='x (m)',ylabel=title); axis.legend(fontsize=8)
    table('derivatives',diff); savefig(fig,'05_moment_shear')
    hs=np.logspace(-9,-1,81); sweep=[]; fig,ax=plt.subplots(figsize=(7,4))
    for order in [2,4]:
        errors=np.array([abs(DA.fd(exact,12,h,2,order)-exact(12,2)) for h in hs]); ax.loglog(hs,errors,label=f'O(h^{order})'); sweep.extend(dict(accuracy=order,h_m=h,error=e) for h,e in zip(hs,errors))
    ax.set(xlabel='Step h (m)',ylabel='Absolute second derivative error',title='Round-off vs truncation'); ax.legend(); savefig(fig,'06_h_sweep'); table('h_sweep',sweep)
    table('taylor',[dict(offset_m=d,reference_m=exact(12+d),taylor_m=DA.taylor(12+d),error_m=abs(exact(12+d)-DA.taylor(12+d)),geometric_bound_m=.02*(abs(.2*d/12)*625*(d/12)**4 + (1+abs(.2*d/12))*(25*(d/12)**2)**3/(1-25*(d/12)**2))) for d in [-2,-1,-.5,0,.5,1,2]])
    rates=[]
    for d in [1,2,3]:
        for order in [2,4]:
            hs2=np.array([.2,.1,.05,.025]); es=[abs(DA.fd(exact,11,h,d,order)-exact(11,d)) for h in hs2]; rates.append(dict(derivative=d,accuracy=order,observed_slope=np.polyfit(np.log(hs2),np.log(es),1)[0]))
    table('fd_rates',rates)
    # Illustrative buckling ratio only; I is missing in brief. No structural safety certification.
    xs=[m.nodes[[i,j],0].tolist() for i,j in m.members]; ys=[m.nodes[[i,j],1].tolist() for i,j in m.members]
    I=1e-5; capacity=roots[0]**2*m.E*I/m.Lc**2
    source=ColumnDataSource(dict(xs=xs,ys=ys,member=list(range(1,18)),base=N.tolist(),force=N.tolist(),ratio=[f'{capacity/abs(n):.3f}' if n<-1e-6 else 'N/A' for n in N],color=['blue' if n>1e-6 else 'red' if n<-1e-6 else 'gray' for n in N]))
    p=figure(title='Illustrative truss axial forces',width=850,height=320,x_axis_label='x (m)',y_axis_label='y (m)',tools='pan,wheel_zoom,reset,save'); p.multi_line('xs','ys',source=source,line_color='color',line_width=5); p.add_tools(HoverTool(tooltips=[('Member','@member'),('Force (N)','@force{0.0}'),('Conditional buckling ratio','@ratio')]))
    load=Slider(start=0,end=90,value=45,step=1,title='Load per lower node (kN)'); inertia=Slider(start=1,end=100,value=10,step=1,title='Assumed strut I (×10⁻⁶ m⁴)')
    cb=CustomJS(args=dict(s=source,l=load,I=inertia,coef=roots[0]**2*m.E/m.Lc**2),code="""const d=s.data; for(let i=0;i<d.base.length;i++){let f=d.base[i]*l.value/45; d.force[i]=f; d.ratio[i]=f < -1e-6 ? (coef*I.value*1e-6/Math.abs(f)).toFixed(3) : 'N/A'; d.color[i]=f < -1e-6 ? 'red' : f > 1e-6 ? 'blue' : 'gray';} s.change.emit();"""); load.js_on_change('value',cb); inertia.js_on_change('value',cb)
    save(column(Div(text='Educational model only: ratio assumes every compression member is a 4 m pinned-fixed strut. Actual I, effective lengths and strengths are unknown.'),load,inertia,p),filename=str(FIG/'dashboard.html'),resources=INLINE,title='PRJ-03 dashboard')
    print(linear.to_string(index=False)); print(eq.to_string(index=False)); print('Roots:',roots); print(idf.to_string(index=False))
    return dict(linear=linear,equilibrium=eq,members=members,roots=rootdf,interpolation=idf)

if __name__=='__main__': run()
