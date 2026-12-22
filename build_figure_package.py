"""Build traceable figures from deterministic Simulink exports; no fabricated data."""
from pathlib import Path
import sys, json, csv
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / '.pythonlib'))
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from scipy.integrate import cumulative_trapezoid

mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
 'font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
 'legend.fontsize':7.5,'svg.fonttype':'none','pdf.fonttype':42,
 'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':0.7,
 'lines.linewidth':1.2,'path.simplify':False,'savefig.facecolor':'white'})
OUT=ROOT/'figures'; OUT.mkdir(exist_ok=True)
DATA=ROOT/'source_data'; DATA.mkdir(exist_ok=True)
CASES=['Unlimited','VRFCL','Proposed','CM_only','DM_only','VRFCL_early',
 'Proposed_R3','Proposed_R30','DM_only_R30','Proposed_R30_fine','VRFCL_matched_integer']
PRIMARY='Proposed_R30'
DISPLAY={'Unlimited':'Unlimited','VRFCL':'VRFCL (3 ms)','Proposed':'Proposed',
 'CM_only':'CM only','DM_only':'DM only (0.3 ohm)','VRFCL_early':'VRFCL (0.5 ms)',
 'Proposed_R3':'Rdm = 3 ohm','Proposed_R30':'Proposed (30 ohm)',
 'VRFCL_matched_trial':'VRFCL (D = 0.57)','DM_only_R30':'DM only (30 ohm)',
 'Proposed_R30_fine':'Proposed, finer time grid','VRFCL_matched_integer':'VRFCL (D = 0.68)'}
COLOR={'Unlimited':'#777777','VRFCL':'#4878A8','Proposed':'#BD603D','CM_only':'#39867A','DM_only':'#86669E','VRFCL_early':'#4878A8'}
STYLE={'Unlimited':':','VRFCL':'--','Proposed':'-','CM_only':'-.','DM_only':(0,(4,2,1,2)),'VRFCL_early':'-.'}
for c in CASES:
 if c not in COLOR:COLOR[c]='#BD603D' if c.startswith('Proposed') else ('#86669E' if c.startswith('DM') else '#4878A8')
 if c not in STYLE:STYLE[c]='-' if c==PRIMARY else '--'
signals={}; manifests={}; metrics=[]; audit=[]; panels=[]
window_audit=[]
COLOR['Proposed']='#999999';STYLE['Proposed']=':'
COLOR['Proposed_R3']='#86669E';STYLE['Proposed_R3']='--'
DISPLAY['Proposed']='Original (0.3 ohm)';DISPLAY['Proposed_R30_fine']='Finer time grid'

def read(case,name):
 key=(case,name)
 if key not in signals:
  f=ROOT/'simulation'/case/(name+'.csv')
  if not f.exists(): raise FileNotFoundError(f)
  a=np.loadtxt(f,delimiter=',',ndmin=2)
  assert np.isfinite(a).all(),f'Nonfinite data: {case}/{name}'
  assert np.all(np.diff(a[:,0])>0),f'Nonmonotone time: {case}/{name}'
  signals[key]=a
 return signals[key]

def interp(case,name,t):
 a=read(case,name)
 assert t.min()>=a[0,0]-1e-9 and t.max()<=a[-1,0]+1e-9, f'Interpolation outside {case}/{name}: {t.min(),t.max()} versus {a[0,0],a[-1,0]}'
 return np.column_stack([np.interp(t,a[:,0],a[:,j]) for j in range(1,a.shape[1])])

def derived(case):
 a=read(case,'I_dc')
 # Restrict the common export grid to the intersection of sampled time domains.
 # Continuous and 30-us signals can have slightly different final sample times.
 arrays=[read(case,p.stem) for p in (ROOT/'simulation'/case).glob('*.csv')]
 lo=max(x[0,0] for x in arrays);hi=min(x[-1,0] for x in arrays)
 a=a[(a[:,0]>=lo)&(a[:,0]<=hi)];t=a[:,0]
 arms=np.column_stack([interp(case,k,t)[:,0] for k in ['IpA','InA','IpB','InB','IpC','InC']])
 # Reverse both measured arm-current arrows to the locked manuscript convention.
 arms=-arms
 common=(arms[:,::2]+arms[:,1::2])/2
 residual=common-common.mean(axis=1,keepdims=True)
 ac=interp(case,'Iabc1',t)
 np.testing.assert_allclose(ac,arms[:,::2]-arms[:,1::2],atol=2e-7,rtol=1e-9)
 return t,a[:,1],arms,common,residual,ac

def save(fig,key,description):
 # Shared legends sit outside the plotting regions, so no data are masked.
 if key not in ['F09_NLM_constraints_and_capacitors','F10_Filtered_virtual_impedances']:
  items={}
  for ax in fig.axes:
   if ax.get_label()=='peak_decomposition':continue
   h,l=ax.get_legend_handles_labels()
   for handle,label in zip(h,l):items.setdefault(label,handle)
   if ax.get_legend() is not None:ax.get_legend().remove()
  if items:fig.legend(items.values(),items.keys(),loc='outside upper center',ncol=2 if len(items)>3 else len(items),frameon=False,fontsize=7.5)
 fig.canvas.draw()
 # Figures are drawn at their final width; no later geometric shrink is needed.
 fig.savefig(OUT/f'{key}.svg')
 fig.savefig(OUT/f'{key}.pdf')
 fig.savefig(OUT/f'{key}.png',dpi=300)
 fig.savefig(OUT/f'{key}.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 plt.close(fig)
 panels.append({'figure':key,'description':description,'status':'Rendered, pending visual QA'})

def base(nr,nc,height):
 fig,axes=plt.subplots(nr,nc,figsize=(7.086614,height/25.4),squeeze=False,layout='constrained')
 for i,ax in enumerate(axes.flat):
  ax.text(0,1.05,chr(97+i),transform=ax.transAxes,weight='bold',fontsize=9)
 return fig,axes

def line(ax,case,t,y,window,scale=1):
 x=(t-2)*1000; use=(x>=window[0])&(x<=window[1])
 ax.plot(x[use],y[use]/scale,color=COLOR[case],ls=STYLE[case],label=DISPLAY[case],lw=1.35 if case=='Proposed' else 1.0)

def finish(ax,xlim,ylabel):
 ax.set(xlim=xlim,xlabel='Time after fault (ms)',ylabel=ylabel)
 ax.axvline(0,color='#BBBBBB',lw=.6,zorder=0)
 ax.axvline(6,color='#BBBBBB',lw=.6,ls=':',zorder=0)
 ax.margins(y=.1)

def export_source(case):
 t,dc,arms,com,res,ac=derived(case)
 err=float(np.max(np.abs(ac-(arms[:,::2]-arms[:,1::2]))))
 audit.append({'case':case,'check':'Three-phase current-direction/KCL identity','max_absolute_error_A':err,'pass':bool(err<2e-7)})
 native=read(case,'I_dc')
 window_audit.append({'case':case,'native_export_rows':len(native),'common_grid_rows':len(t),
  'common_start_s':float(t[0]),'common_end_s':float(t[-1]),
  'reason':'Intersection of recorded time domains; no extrapolation. All original records retained in raw CSV/MAT.'})
 rows={'time_s':t,'I_dc_A':dc}
 for j,k in enumerate(['IpA','InA','IpB','InB','IpC','InC']):rows[k+'_canonical_A']=arms[:,j]
 for j,k in enumerate('ABC'):
  rows['I_common_'+k+'_A']=com[:,j];rows['I_common_residual_'+k+'_A']=res[:,j];rows['I_ac_'+k+'_A']=ac[:,j]
 for name in ['I_CB12','E_MOV','I_MOV','V_MOV','V_converter','V_line','WF_Np','WF_Nn']:
  try:
   d=interp(case,name,t)
   for j in range(d.shape[1]):rows[name+('' if d.shape[1]==1 else '_'+str(j+1))]=d[:,j]
  except FileNotFoundError:pass
 for kind in ['min','max']:
  d=np.column_stack([interp(case,'uc'+b+p+'_'+kind,t)[:,0] for p in 'ABC' for b in ['p','n']])
  rows['Vcap_'+kind+'_V']=d.min(axis=1) if kind=='min' else d.max(axis=1)
 pd.DataFrame(rows).to_csv(DATA/(case+'.csv'),index=False,float_format='%.12g')
 mask=(t>=2)&(t<=2.03); row={'case':case,'dc_peak_kA':np.max(abs(dc[mask]))/1000,
  'arm_peak_kA':np.max(abs(arms[mask]))/1000,'ac_peak_kA':np.max(abs(ac[mask]))/1000,
  'common_residual_peak_kA':np.max(abs(res[mask]))/1000}
 row['dc_peak_time_ms']=1000*(t[np.flatnonzero(mask)[np.argmax(abs(dc[mask]))]]-2)
 for node in ['V_converter','V_line']:
  a=read(case,node);m=(a[:,0]>=2)&(a[:,0]<=2.25)
  row[node+'_min_pu']=np.min(a[m,1])/320000;row[node+'_max_pu']=np.max(a[m,1])/320000
  row[node+'_end_pu']=a[-1,1]/320000
 for tag in ['WF_Np','WF_Nn']:
  a=read(case,tag);m=(a[:,0]>=2)&(a[:,0]<=2.006);v=a[m,1:]
  row[tag+'_requested_min']=float(v.min());row[tag+'_requested_max']=float(v.max())
  row[tag+'_out_of_range_fraction']=float(np.mean((v<0)|(v>100)))
  assert np.max(np.abs(v-np.round(v)))<1e-8,f'Noninteger insertion request in {case}/{tag}: {np.max(np.abs(v-np.round(v)))}'
 row['Vcap_min_pu']=rows['Vcap_min_V'][mask].min()/3200
 row['Vcap_max_pu']=rows['Vcap_max_V'][mask].max()/3200
 full=t>=2
 row['Vcap_min_250ms_pu']=rows['Vcap_min_V'][full].min()/3200
 row['Vcap_max_250ms_pu']=rows['Vcap_max_V'][full].max()/3200
 if (ROOT/'simulation'/case/'I_CB12.csv').exists():
  cb=interp(case,'I_CB12',t)[:,0]
  err=np.max(np.abs(cb-dc))/max(np.max(np.abs(dc)),1)
  audit.append({'case':case,'check':'DC line versus CB12 port-current agreement','relative_error':float(err),'pass':bool(err<1e-5)})
 if (case,'E_MOV') in signals:
  e=read(case,'E_MOV');ie=read(case,'I_MOV');ve=read(case,'V_MOV')
  lo=max(e[0,0],ie[0,0],ve[0,0]);hi=min(e[-1,0],ie[-1,0],ve[-1,0]);ie=ie[(ie[:,0]>=lo)&(ie[:,0]<=hi)]
  v=interp(case,'V_MOV',ie[:,0])[:,0]
  integ=cumulative_trapezoid(ie[:,1]*v,ie[:,0],initial=0)
  eref=interp(case,'E_MOV',ie[:,0])[:,0];err=abs(integ[-1]-(eref[-1]-eref[0]))/max(abs(eref[-1]-eref[0]),1)
  audit.append({'case':case,'check':'MOV integral agreement','relative_error':err,'pass':bool(err<.01)})
  row['E_MOV_30ms_MJ']=float(np.interp(2.03,e[:,0],e[:,1])/1e6)
  row['E_MOV_final_MJ']=float(e[-1,1]/1e6)
 else:row['E_MOV_30ms_MJ']=None;row['E_MOV_final_MJ']=None
 metrics.append(row)

def numerical_figures():
 main=['Unlimited','VRFCL',PRIMARY]
 fig,axs=base(1,2,80)
 for c in main:
  t,dc,*_=derived(c);line(axs[0,0],c,t,dc,(-2,16),1000)
  try:a=read(c,'E_MOV');line(axs[0,1],c,a[:,0],a[:,1],(-2,30),1e6)
  except FileNotFoundError:pass
 finish(axs[0,0],(-2,16),'DC line current (kA)');finish(axs[0,1],(-2,30),'CB12 MOV energy (MJ)')
 axs[0,0].legend(loc='upper right');axs[0,1].legend(loc='lower right')
 save(fig,'F04_DC_current_and_MOV_energy','DC current and directly recorded MOV energy; methods without an energy channel are omitted only from the energy panel.')

 fig,axs=base(2,2,125)
 for c in main:
  for j,tag in enumerate(['V_converter','V_line']):
   a=read(c,tag)
   for i,w in enumerate([(-2,20),(-20,250)]):line(axs[i,j],c,a[:,0],a[:,1],w,320000)
 for i,w in enumerate([(-2,20),(-20,250)]):
  for j,n in enumerate(['Converter-terminal voltage (pu)','Line-side voltage (pu)']):finish(axs[i,j],w,n)
 axs[0,0].legend(loc='upper right'); save(fig,'F05_Voltage_nodes_and_recovery','Converter-terminal and line-side voltages on the same 320 kV base; both complete recovery records are shown.')

 fig,axs=base(2,2,125);phase_colors=['#4878A8','#BD603D','#39867A']
 for j,c in enumerate(['VRFCL',PRIMARY]):
  t,dc,arms,com,res,ac=derived(c);x=(t-2)*1000;m=(x>=-2)&(x<=20)
  for k,p in enumerate('ABC'):
   for i,y in enumerate([com,res]):axs[i,j].plot(x[m],y[m,k]/1000,color=phase_colors[k],label='Phase '+p)
  axs[0,j].set_title(DISPLAY[c],fontsize=9,pad=14)
 for j in range(2):
  finish(axs[0,j],(-2,20),'Common-mode current (kA)');finish(axs[1,j],(-2,20),'Deviation from phase mean (kA)')
 axs[0,0].legend(ncol=3,loc='upper right');save(fig,'F06_Common_mode_currents','Canonical common-mode currents and their phase-mean-subtracted residuals; this residual is explicitly defined, not assumed to be a Fourier AC component.')

 fig,axs=base(1,3,85)
 for c in main:
  t,dc,arms,com,res,ac=derived(c)
  line(axs[0,0],c,t,np.max(abs(ac),axis=1),(-2,20),1000)
  line(axs[0,1],c,t,np.max(abs(arms),axis=1),(-2,20),1000)
 for c in [PRIMARY,'VRFCL','VRFCL_early']:
  t,dc,arms,*_=derived(c);line(axs[0,2],c,t,np.max(abs(arms),axis=1),(-2,20),1000)
 for ax,y in zip(axs.flat,['Three-phase |current| envelope (kA)','Six-arm |current| envelope (kA)','Six-arm |current| envelope (kA)']):finish(ax,(-2,20),y)
 axs[0,0].legend(loc='upper right',fontsize=7);axs[0,2].legend(loc='upper right',fontsize=7)
 save(fig,'F07_AC_arm_and_timing_comparison','Envelopes are exact instantaneous maxima, not averages or confidence intervals; early VRFCL changes only its enable time.')

 fig,axs=base(1,3,85)
 for c in ['Unlimited','CM_only','DM_only_R30',PRIMARY]:
  t,dc,arms,com,res,ac=derived(c)
  for ax,y in zip(axs.flat,[dc,np.max(abs(ac),axis=1),np.max(abs(arms),axis=1)]):line(ax,c,t,y,(-2,20),1000)
 for ax,y in zip(axs.flat,['DC current (kA)','AC |current| envelope (kA)','Six-arm |current| envelope (kA)']):finish(ax,(-2,20),y)
 axs[0,0].legend(loc='upper right',fontsize=7)
 save(fig,'F08_Branch_ablation','All four cases use identical physical parameters; CM-only sets Rv=0, DM-only sets Lv=0, and Unlimited bypasses the added path.')

 fig,axs=base(2,2,125);c=PRIMARY
 for ax,tag,title in [(axs[0,0],'WF_Np','Upper-arm insertion request'),(axs[0,1],'WF_Nn','Lower-arm insertion request')]:
  a=read(c,tag);x=(a[:,0]-2)*1000;m=(x>=-1)&(x<=10)
  for k,p in enumerate('ABC'):ax.plot(x[m],a[m,k+1],color=phase_colors[k],label='Phase '+p,lw=.9)
  ax.axhline(0,color='#777777',ls=':',lw=.8);ax.axhline(100,color='#777777',ls=':',lw=.8)
  ax.set_title(title,fontsize=9,pad=14);finish(ax,(-1,10),'Requested submodules')
 a=read(c,'WF_Np');b=read(c,'WF_Nn');t=a[:,0];v=np.column_stack([a[:,1:],interp(c,'WF_Nn',t)])
 m=(t>=1.999)&(t<=2.010);x=(t-2)*1000
 bounded=np.clip(v,0,100)
 axs[1,0].plot(x[m],bounded[m].min(axis=1),color='#4878A8',label='Minimum across six arms')
 axs[1,0].plot(x[m],bounded[m].max(axis=1),color='#BD603D',label='Maximum across six arms')
 finish(axs[1,0],(-1,10),'Bounded insertion command')
 d=pd.read_csv(DATA/(PRIMARY+'.csv'));t=d.time_s.to_numpy();m=(t>=1.98)&(t<=2.25);x=(t-2)*1000
 axs[1,1].plot(x[m],d.Vcap_min_V.to_numpy()[m]/3200,color='#4878A8',label='Minimum across 600 capacitors')
 axs[1,1].plot(x[m],d.Vcap_max_V.to_numpy()[m]/3200,color='#BD603D',label='Maximum across 600 capacitors')
 finish(axs[1,1],(-20,250),'Submodule capacitor voltage (pu)')
 h,l=axs[0,0].get_legend_handles_labels();fig.legend(h,l,loc='outside upper center',ncol=3,frameon=False)
 axs[1,0].legend(loc='center right',fontsize=7,frameon=False);axs[1,1].legend(loc='upper right',fontsize=7,frameon=False)
 save(fig,'F09_NLM_constraints_and_capacitors','Requested commands are measured before Stateflow clipping; bounded commands are derived by the exact verified clip operation. Capacitor extrema are measured reductions across all 600 cells.')

def analytical_impedance():
 f=np.logspace(1,5,1000);w=2*np.pi*f;s=1j*w;tau=1e-4
 fig,axs=base(2,2,115);table={'frequency_Hz':f}
 for L,col in zip([.2,.4,.6],['#777777','#BD603D','#4878A8']):
  z=L*s/(1+tau*s)
  assert np.all(z.real>=0)
  axs[0,0].loglog(f,abs(z),color=col,label=f'Lcm = {L:g} H')
  axs[1,0].semilogx(f,np.angle(z,deg=True),color=col)
  table[f'Zcm_{L}_real_ohm']=z.real;table[f'Zcm_{L}_imag_ohm']=z.imag
 z=30/(1+tau*s);assert np.all(z.real>=0)
 axs[0,1].loglog(f,abs(z),color='#BD603D',label='Rdm = 30 ohm')
 axs[1,1].semilogx(f,np.angle(z,deg=True),color='#BD603D')
 table['Zdm_real_ohm']=z.real;table['Zdm_imag_ohm']=z.imag
 for ax in axs[0]:ax.set(ylabel='Impedance magnitude (ohm)')
 for ax in axs[1]:ax.set(xlabel='Frequency (Hz)',ylabel='Impedance phase (degree)')
 axs[0,0].legend();axs[0,1].legend()
 pd.DataFrame(table).to_csv(DATA/'analytical_virtual_impedances.csv',index=False)
 save(fig,'F10_Filtered_virtual_impedances','Analytical local unsaturated channel impedances with a 100 us filter. These are not a full-converter open-loop transfer function or a stability-margin proof.')

def arrow(ax,a,b,color='#333333',lw=.9):
 ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=8,lw=lw,color=color))
def box(ax,x,y,w,h,text,fc='#F3F5F7',fs=8):
 ax.add_patch(Rectangle((x,y),w,h,facecolor=fc,edgecolor='#444444',lw=.8))
 ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=fs)
def wire(ax,points):
 a=np.asarray(points);ax.plot(a[:,0],a[:,1],color='#333333',lw=1)
def schematics():
 fig=plt.figure(figsize=(7.086614,120/25.4));ax=fig.add_axes([.025,.04,.95,.92]);ax.set(xlim=(0,16),ylim=(0,10));ax.axis('off')
 ax.text(.1,9.6,'a',weight='bold',fontsize=9)
 box(ax,.2,5.2,1.6,2.3,'AC 1\n166 kV\n50 Hz');box(ax,2.5,5.2,1.6,2.3,'HB-MMC 1\nP* = 300 MW')
 box(ax,11.8,5.2,1.6,2.3,'HB-MMC 2\nDC-voltage\ncontrol');box(ax,14.1,5.2,1.6,2.3,'AC 2\n166 kV\n50 Hz')
 wire(ax,[(1.8,6.3),(2.5,6.3)]);wire(ax,[(13.4,6.3),(14.1,6.3)])
 wire(ax,[(4.1,7),(4.6,7)]);box(ax,4.6,6.75,.8,.5,'Lsm',fs=7.5);wire(ax,[(5.4,7),(5.9,7)])
 box(ax,5.9,6.75,.8,.5,'CB12',fs=7.5);wire(ax,[(6.7,7),(7.4,7)]);box(ax,7.4,6.65,1.6,.7,'Rline, Lline')
 wire(ax,[(9,7),(9.5,7)]);box(ax,9.5,6.75,.8,.5,'CB21',fs=7.5);wire(ax,[(10.3,7),(10.7,7)])
 box(ax,10.7,6.75,.8,.5,'Lsm',fs=7.5);wire(ax,[(11.5,7),(11.8,7)])
 wire(ax,[(4.1,5.7),(4.6,5.7)]);box(ax,4.6,5.45,.8,.5,'Lsm',fs=7.5);wire(ax,[(5.4,5.7),(10.7,5.7)])
 box(ax,10.7,5.45,.8,.5,'Lsm',fs=7.5);wire(ax,[(11.5,5.7),(11.8,5.7)])
 ax.plot(7,7,'o',ms=3,color='#333333');wire(ax,[(7,7),(7,6.7)]);box(ax,6.75,6,.5,.7,'Rf',fs=7.5);wire(ax,[(7,6),(7,5.7)])
 arrow(ax,(4.12,7.6),(4.55,7.6));ax.text(4.33,7.9,'Idc',ha='center')
 for x,label in [(4.3,'Vc'),(5.6,'Vl')]:
  ax.annotate('',xy=(x,7),xytext=(x,5.7),arrowprops={'arrowstyle':'<->','lw':.7,'color':'#4878A8'})
  ax.text(x+.08,6.3,label,color='#4878A8',ha='left')
 ax.text(7.8,8.25,'Lsm = 100 mH per pole; Rline = 1 ohm; Lline = 82 mH',ha='center')
 ax.text(7.8,4.9,'Fault switch closes at 2 s; Rf = 0.1 ohm; lower conductor is the modeled return',ha='center',fontsize=7.5)
 ax.text(.1,4.25,'b',weight='bold',fontsize=9)
 box(ax,4.4,2.8,1.3,.8,'Upper arm\nN = 100');box(ax,4.4,.7,1.3,.8,'Lower arm\nN = 100')
 wire(ax,[(5.05,4),(5.05,3.6)]);wire(ax,[(5.05,2.8),(5.05,1.5)]);wire(ax,[(5.05,.7),(5.05,.3)])
 wire(ax,[(2.8,2.15),(5.05,2.15)]);arrow(ax,(3.3,2.35),(4,2.35));ax.text(3.65,2.65,'is,j',ha='center')
 arrow(ax,(6,2.95),(6,3.5));ax.text(6.2,3.2,'ip,j')
 arrow(ax,(6,.8),(6,1.4));ax.text(6.2,1.05,'in,j')
 ax.text(8,3.2,'ip,j = - Ip,j (model)',fontsize=8.5)
 ax.text(8,2.55,'in,j = - In,j (model)',fontsize=8.5)
 ax.text(8,1.9,'is,j = ip,j - in,j',fontsize=8.5)
 ax.text(8,1.25,'ic,j = (ip,j + in,j) / 2',fontsize=8.5)
 ax.text(8,.6,'Csm = 5 mF; initial cell voltage = 3.2 kV',fontsize=8.5)
 save(fig,'F01_Network_and_current_conventions','Equivalent network follows the model, without introducing an unsupported earth reference. Arm arrows are the locked manuscript directions.')

 fig=plt.figure(figsize=(7.086614,125/25.4));ax=fig.add_axes([.02,.03,.96,.94]);ax.set(xlim=(0,16),ylim=(0,10));ax.axis('off')
 box(ax,.1,4,2,2,'Measured arm\ncurrents\nIp,j and In,j')
 box(ax,2.8,6.4,2,1.2,'Sum\nIp,j + In,j');box(ax,2.8,2.4,2,1.2,'Difference\nIp,j - In,j')
 arrow(ax,(2.1,5.5),(2.8,7));arrow(ax,(2.1,4.5),(2.8,3))
 box(ax,5.4,6.4,2.3,1.2,'Lv s F(s)\nLv = 0.2 H',fc='#E7EFF7');box(ax,5.4,2.4,2.3,1.2,'Rv F(s)\nRv = 30 ohm',fc='#F8EBE5')
 arrow(ax,(4.8,7),(5.4,7));arrow(ax,(4.8,3),(5.4,3))
 box(ax,8.3,6.4,2,1.2,'CM gate\n0.5–6 ms');box(ax,8.3,2.4,2,1.2,'DM gate\n3–6 ms')
 arrow(ax,(7.7,7),(8.3,7));arrow(ax,(7.7,3),(8.3,3))
 box(ax,10.9,4.2,2.5,1.6,'Reference update\nwp = wp0 + c + d\nwn = wn0 + c - d',fs=7.5)
 arrow(ax,(10.3,7),(10.9,5.5));arrow(ax,(10.3,3),(10.9,4.5))
 ax.text(10.55,6.6,'c',fontsize=8);ax.text(10.55,3.4,'d',fontsize=8)
 box(ax,10.9,7.8,2.5,1,'Normal voltage\nreferences');arrow(ax,(12.15,7.8),(12.15,5.8))
 box(ax,14,4.2,1.8,1.6,'Divide by Vc0\nRound + N/2\nClip to [0,N]\nSorting / gates',fs=7.5);arrow(ax,(13.4,5),(14,5))
 ax.text(8,9.5,'Implemented feedback and insertion-number generation',ha='center',fontsize=10)
 ax.text(8,1.5,'F(s) = 1 / (1 + 100 μs · s); timings are relative to fault inception',ha='center')
 ax.text(8,.7,'Canonical channel coefficients: Lcm = 2Lv = 0.4 H; Rdm = Rv = 30 ohm',ha='center')
 save(fig,'F02_Verified_control_structure','Model-current convention is used inside the implementation diagram; voltage corrections are added before NLM rounding and hard bounds.')

 fig,axs=base(1,1,85);ax=axs[0,0]
 names=['Proposed CM','Proposed DM','VRFCL original','VRFCL early check'];starts=[.5,3,3,.5]
 for i,(name,start) in enumerate(zip(names,starts)):
  ax.broken_barh([(start,6-start)],(i-.22,.44),facecolors=['#4878A8','#BD603D','#777777','#39867A'][i])
 ax.set(yticks=range(4),yticklabels=names,xlim=(-.3,7),xlabel='Time after fault (ms)');ax.invert_yaxis()
 for x,lab in [(0,'Fault'),(.5,'0.5 ms'),(3,'3 ms'),(6,'Breaker command')]:
  ax.axvline(x,color='#777777',ls=':',lw=.7);ax.text(x,-.65,lab,ha='center',fontsize=8)
 ax.spines['left'].set_visible(False);save(fig,'F03_Control_timing','Actual enable windows; 6 ms is the breaker gate command, not the instant at which residual current has necessarily vanished.')

def supplementary_checks():
 fig,axs=base(1,3,85)
 for c in ['CM_only','Proposed','Proposed_R3',PRIMARY]:
  t,dc,arms,com,res,ac=derived(c)
  line(axs[0,0],c,t,np.max(abs(ac),axis=1),(3,12),1000)
  line(axs[0,1],c,t,np.max(abs(arms),axis=1),(3,12),1000)
 for c,lab,offset in [('CM_only','0',(-8,18)),('Proposed','0.3',(-20,-20)),('Proposed_R3','3',(16,5)),(PRIMARY,'30',(8,5))]:
  m=next(x for x in metrics if x['case']==c)
  axs[0,2].plot(m['dc_peak_kA'],m['arm_peak_kA'],'o',color=COLOR[c],ms=4)
  axs[0,2].annotate(lab,(m['dc_peak_kA'],m['arm_peak_kA']),xytext=offset,textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','color':'#777777','lw':.6})
 finish(axs[0,0],(3,12),'AC |current| envelope (kA)');finish(axs[0,1],(3,12),'Six-arm |current| envelope (kA)')
 axs[0,0].legend(fontsize=7,loc='upper right')
 axs[0,2].set(xlabel='DC peak (kA)',ylabel='Six-arm peak (kA)');axs[0,2].margins(x=.4,y=.25)
 axs[0,2].set_title('Labels: Rdm (ohm)',fontsize=8,pad=14)
 save(fig,'F11_Differential_resistance_tuning','All tested resistance settings are retained, including the weak original 0.3-ohm result. This is a bounded parameter check, not a global optimum search.')

 fig,axs=base(2,2,130)
 for c in [PRIMARY,'VRFCL_matched_integer','VRFCL_early']:
  t,dc,arms,*_=derived(c)
  line(axs[0,0],c,t,dc,(-2,16),1000);line(axs[0,1],c,t,np.max(abs(arms),axis=1),(-2,16),1000)
 for c in [PRIMARY,'Proposed_R30_fine']:
  t,dc,arms,*_=derived(c);line(axs[1,1],c,t,np.max(abs(arms),axis=1),(0,12),1000)
 for ax,w,y in [(axs[0,0],(-2,16),'DC current (kA)'),(axs[0,1],(-2,16),'Six-arm |current| envelope (kA)'),(axs[1,1],(0,12),'Six-arm |current| envelope (kA)')]:finish(ax,w,y)
 peak_rows=[]
 for c in ['CM_only','VRFCL_matched_integer',PRIMARY]:
  t,dc,arms,com,res,ac=derived(c);mask=(t>=2)&(t<=2.03);inds=np.flatnonzero(mask)
  i,j=np.unravel_index(np.abs(arms[mask]).argmax(),arms[mask].shape);i=inds[i];ph=j//2
  common=float(com[i,ph]);half=float(ac[i,ph]/2)*(1 if j%2==0 else -1)
  assert abs(arms[i,j]-common-half)<2e-7
  peak_rows.append({'case':c,'time_ms':float((t[i]-2)*1000),'arm':['IpA','InA','IpB','InB','IpC','InC'][j],
   'arm_current_A':float(arms[i,j]),'common_A':common,'signed_ac_half_A':half})
 pd.DataFrame(peak_rows).to_csv(ROOT/'peak_decomposition.csv',index=False)
 ax=axs[1,0];ax.set_label('peak_decomposition');x=np.arange(3)
 common=np.array([r['common_A'] for r in peak_rows])/1000;half=np.array([r['signed_ac_half_A'] for r in peak_rows])/1000
 assert np.all(common>0)&np.all(half>0)
 ax.bar(x,common,.55,color='#4878A8',label='Common')
 ax.bar(x,half,.55,bottom=common,color='#BD603D',label='Signed AC/2')
 for xi,y in zip(x,common+half):ax.text(xi,y+.06,f'{y:.3f}',ha='center',fontsize=8)
 ax.set(xticks=x,xticklabels=['CM only','VRFCL\nD = 0.68','Proposed'],ylim=(0,4.6),ylabel='Current at each case peak (kA)')
 ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=7.5)
 save(fig,'F12_Aligned_comparison_and_time_resolution','Aligned-start close-DC-target comparison, exact current decomposition at each case peak, and a finer time-grid check. D=0.68 gives an integer 34-module common baseline.')
 m={r['case']:r for r in metrics};p=m[PRIMARY];v=m['VRFCL_matched_integer'];f=m['Proposed_R30_fine']
 checks={'matched_dc_peak_relative_difference':abs(p['dc_peak_kA']-v['dc_peak_kA'])/p['dc_peak_kA'],
  'fine_dc_peak_relative_difference':abs(p['dc_peak_kA']-f['dc_peak_kA'])/f['dc_peak_kA'],
  'fine_arm_peak_relative_difference':abs(p['arm_peak_kA']-f['arm_peak_kA'])/f['arm_peak_kA'],
  'fine_ac_peak_relative_difference':abs(p['ac_peak_kA']-f['ac_peak_kA'])/f['ac_peak_kA']}
 (ROOT/'comparison_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')

def main():
 for c in CASES:
  d=ROOT/'simulation'/c
  assert (d/'COMPLETE.txt').exists(),f'Incomplete case: {c}'
  manifests[c]=json.loads((d/'manifest.json').read_text(encoding='utf-8'))
  assert np.isclose(manifests[c]['capValue'],.005,rtol=1e-12) and np.isclose(manifests[c]['R_fault'],.1,rtol=1e-12)
  export_source(c)
 pd.DataFrame(metrics).to_csv(ROOT/'results_summary.csv',index=False,float_format='%.10g')
 pd.DataFrame(window_audit).to_csv(ROOT/'data_window_audit.csv',index=False)
 (ROOT/'numerical_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
 assert all(a['pass'] for a in audit),'Energy consistency failed; do not release the energy panel.'
 schematics();numerical_figures();analytical_impedance();supplementary_checks()
 pd.DataFrame(panels).to_csv(ROOT/'figure_manifest.csv',index=False)
 print('Built',len(panels),'figures from',len(CASES),'verified runs')
if __name__=='__main__':main()
