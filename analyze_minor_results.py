from pathlib import Path
import json,csv,sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'.pythonlib'))
import numpy as np
DATA=ROOT;OUT=Path(__file__).parent
def read(case,name):
 a=np.loadtxt(DATA/'simulation'/case/(name+'.csv'),delimiter=',',ndmin=2)
 assert np.isfinite(a).all() and np.all(np.diff(a[:,0])>0)
 return a
def current_metrics(case):
 a=read(case,'I_dc');names=['IpA','InA','IpB','InB','IpC','InC'];arms=[read(case,k) for k in names];ac=read(case,'Iabc1')
 lo=max([x[0,0] for x in arms]+[a[0,0],ac[0,0]]);hi=min([x[-1,0] for x in arms]+[a[-1,0],ac[-1,0]])
 a=a[(a[:,0]>=lo)&(a[:,0]<=hi)];t=a[:,0];arr=-np.column_stack([np.interp(t,x[:,0],x[:,1]) for x in arms]);i_ac=np.column_stack([np.interp(t,ac[:,0],ac[:,k]) for k in [1,2,3]])
 err=np.max(abs(arr[:,::2]-arr[:,1::2]-i_ac));assert err<2e-7
 mask=(t>=2)&(t<=2.03);arg=np.argmax(np.abs(arr[mask]));ti,ai=np.unravel_index(arg,arr[mask].shape)
 return {'case':case,'dc_peak_kA':np.max(abs(a[mask,1]))/1000,'arm_peak_kA':np.max(abs(arr[mask]))/1000,'ac_peak_kA':np.max(abs(i_ac[mask]))/1000,'arm_peak_time_ms':(t[mask][ti]-2)*1000,'worst_arm':names[ai],'kcl_max_error_A':float(err)}
def stresses(case):
 extrema={}
 for kind in ['min','max']:
  candidates=[]
  for phase in 'ABC':
   for arm in 'pn':
    a=read(case,'uc'+arm+phase+'_'+kind);a=a[(a[:,0]>=2)&(a[:,0]<=2.25)]
    j=np.argmin(a[:,1]) if kind=='min' else np.argmax(a[:,1]);candidates.append((a[j,1]/3200,(a[j,0]-2)*1000,arm+phase))
  val=min(candidates) if kind=='min' else max(candidates)
  extrema['cap_'+kind+'_pu']=val[0];extrema['cap_'+kind+'_time_ms']=val[1];extrema['cap_'+kind+'_arm']=val[2]
 p=read(case,'WF_Np');n=read(case,'WF_Nn');np.testing.assert_allclose(p[:,0],n[:,0],atol=1e-12,rtol=0)
 t=p[:,0];q=np.column_stack([p[:,1:],n[:,1:]]);assert np.max(abs(q-np.round(q)))<1e-7
 start,end=2.0005,2.006
 dt=np.maximum(0,np.minimum(t[1:],end)-np.maximum(t[:-1],start));covered=dt.sum();assert abs(covered-(end-start))<1e-8
 bad=(q[:-1]<0)|(q[:-1]>100)
 frac=np.sum(bad*dt[:,None])/(6*(end-start))
 extrema['out_of_range_request_arm_time_percent']=100*frac
 extrema['request_window_ms']=[.5,6];extrema['weighting']='left-held request weighted by native sample interval; denominator six arms times 5.5 ms'
 return {'case':case,**extrema}
cases=['Unlimited','CM_only','Proposed_R3','Proposed_R30','VRFCL_matched_integer']
stress=[stresses(c) for c in cases]
fine='VRFCL_matched_integer_fine'
if not (DATA/'simulation'/fine/'COMPLETE.txt').exists():
 (OUT/'stress_comparison.json').write_text(json.dumps(stress,ensure_ascii=False,indent=2),encoding='utf8');print(json.dumps(stress,indent=2));sys.exit(0)
metrics=[current_metrics(c) for c in ['Proposed_R30','VRFCL_matched_integer','Proposed_R30_fine',fine]]
ordinary=metrics[:2];finer=metrics[2:]
comparisons=[]
for name,p,v in [('original',*ordinary),('finer',*finer)]:
 comparisons.append({'resolution':name,'arm_reduction_percent':100*(1-p['arm_peak_kA']/v['arm_peak_kA']),'dc_peak_difference_percent_proposed_denominator':100*abs(p['dc_peak_kA']-v['dc_peak_kA'])/p['dc_peak_kA']})
result={'current_metrics':metrics,'paired_comparisons':comparisons,'stress':stress}
(OUT/'minor_revision_results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
with (OUT/'paired_resolution_metrics.csv').open('w',encoding='utf8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=metrics[0]);w.writeheader();w.writerows(metrics)
print(json.dumps(result,indent=2))
