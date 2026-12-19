from pathlib import Path
import numpy as np,pandas as pd,math,itertools,hashlib
o=Path(__file__).resolve().parent
r=o.parent/'history'
src=[r/'standardized/historical_long_primary_observed.csv',r/'cross_year_analysis/tables/06_eligible_cross_year_gid_candidates.csv',r/'validation_portfolio_analysis/tables/01_nonredundant_validation_portfolio.csv']
def hashes():return [hashlib.sha256(p.read_bytes()).hexdigest() for p in src]
orig=hashes()
d,c,v=map(pd.read_csv,src)
assert (len(d),d.GID.nunique(),len(c),c.GID.nunique())==(30475,4088,104,104)
def save(x,name):x.to_csv(o/(name+'.csv'),index=False,encoding='utf-8-sig')
d['y']=d.disease_index_pct
d['layer']=d.nursery+'|'+d.environment
d['check']=d.y.where(d.GID==304660)
assert d.y.between(0,100).all() and len(d[['environment','location','year','sowing']].drop_duplicates())==38
m=d.dropna(subset=['GID']).copy()
m.GID=m.GID.astype(int)
a=m.groupby('GID').agg(years=('year','nunique'),nurseries=('nursery','nunique'),obs=('y','size'))
assert set(a.query('years>=2 and nurseries>=2 and obs>=4').index)==set(c.GID)
rows=[]
for key,x in [('years',pd.cut(a.years,[0,1,2,4,7],labels=['1','2','3-4','5-7'])),('nurseries',a.nurseries)]:
 for label,n in x.value_counts().sort_index().items():rows.append(dict(scope=key,band=label,n=n,prop=n/4088))
for key,N in [('layer',148),('environment',38)]:
 b=pd.crosstab(m[key],m.GID).gt(0).astype(int)
 M=b@b.T
 assert len(M)==N
 save(M.reset_index(),'01_matrix_'+key)
 x=M.values[np.triu_indices(N,1)]
 q,l,u=np.quantile(x,[.5,.25,.75])
 rows.append(dict(scope=key,n=len(x),zero_n=sum(x==0),zero_prop=np.mean(x==0),lt5_n=sum(x<5),lt5_prop=np.mean(x<5),median=q,Q1=l,Q3=u,IQR=u-l))
A=pd.DataFrame(rows)
save(A,'01_archive_connectivity')
h=d.groupby('layer').agg(nursery=('nursery','first'),environment=('environment','first'),year=('year','first'),location=('location','first'),sowing=('sowing','first'),n_e=('y','size'),zero_n=('y',lambda x:sum(x==0)),mean=('y','mean'),IQR=('y',lambda x:x.quantile(.75)-x.quantile(.25)),LOCAL_CHECK_median=('check','median'))
h['zero_prop']=h.zero_n/h.n_e
h['min_pct_zero']=((h.zero_n+1)/(2*h.n_e)).where(h.zero_n>0)
h['blocked']=h.min_pct_zero.gt(.4)
h['HP1']=(h.LOCAL_CHECK_median>=50)&(h.IQR>=10)
h['HP2']=(h.LOCAL_CHECK_median>=70)&(h['mean']>=10)
save(h.reset_index(),'02_zero_inflation_tie_rank')
Y=h.groupby('year').agg(layers=('n_e','size'),with_zero=('min_pct_zero','count'),median=('min_pct_zero','median'),mean=('min_pct_zero','mean'),blocked_n=('blocked','sum'),blocked_prop=('blocked','mean'))
Y['among_with_zero']=Y.blocked_n/Y.with_zero
save(Y.reset_index(),'02_year')
c=c.set_index('GID')
c['core14']=c.index.isin(v.loc[v.selected_for_resistance_validation,'GID'])
assert c.core14.sum()==14 and c.loc[7400769,'n_years']==6
c['explicit_token']=c.Cross.str.upper().str.contains(r'(?<![A-Z0-9])(?:MILAN|VPM1|KACHU|MUTUS|MUCUY|KUTZ|BORL14|NADI|NAINA)(?![A-Z0-9])')
for k in ['hp1','hp2']:
 z=m[m.layer.isin(h.index[h[k.upper()]])].copy()
 z['adv']=z.layer.map(h.LOCAL_CHECK_median)-z.y
 t=z.groupby('GID').agg(n=('y','size'),environments=('environment','nunique'),layers=('layer','nunique'),median_disease=('y','median'),p90=('y',lambda x:x.quantile(.9)),max_disease=('y','max'),median_advantage=('adv','median')).reindex(c.index)
 for col in ['n','environments','layers']:t[col]=t[col].fillna(0).astype(int)
 c=c.join(t.add_prefix(k+'_'))
save(c.reset_index(),'03_c104_high_pressure_stress_test')
hit=c[(~c.explicit_token)&(c.hp1_n>=2)&(c.hp1_max_disease<=20)]
def stats(g):
 x=g.delta
 u=x[x!=0]
 ranks=u.abs().rank()
 w=ranks[u>0].sum()
 sd=np.linalg.norm(ranks)/2
 p=math.erfc(max(0,abs(w-ranks.sum()/2)-.5)/sd/math.sqrt(2)) if sd else np.nan
 return dict(n=len(x),mean=x.mean(),median=x.median(),positive=(x>0).mean(),zero=(x==0).mean(),negative=(x<0).mean(),nonzero=len(u),Wplus=w,p=p)
out=[]
keys=['GID','nursery','location','year']
for method,K in [('entry',keys+['Entry']),('gid_median',keys)]:
 if method=='entry':assert not m.duplicated(K+['sowing']).any() and m.Entry.notna().all()
 g=m.groupby(K+['sowing']).y.median().unstack().dropna().reset_index()
 g['delta']=g['2nd']-g['1st']
 save(g,'04_pairs_'+method)
 for field in ['all','location','year']:
  for name,j in ([('all',g)] if field=='all' else g.groupby(field)):
   out.append(dict(method=method,group=field,label=name,**stats(j)))
S=pd.DataFrame(out)
X=m[m.layer.isin(h.index[h.HP1])].groupby(['GID','layer']).y.median().unstack()
rev=[]
for i,j in itertools.combinations(X.columns,2):
 z=X[[i,j]].dropna()
 if len(z)<20:continue
 lo=z<=z.quantile(.2)
 hi=z>=z.quantile(.8)
 flip=(lo[i]&hi[j])|(lo[j]&hi[i])
 rev.append(dict(method='HP1',left=i,right=j,n=len(z),rho=z.rank().corr().iloc[0,1],reversal_n=sum(flip),reversal_prop=flip.mean(),same_nursery=i.split('|')[0]==j.split('|')[0]))
R=pd.DataFrame(rev).sort_values(['n','left','right'],ascending=[False,True,True])
save(pd.concat([S,R]),'04_full_archive_sowing_and_reversal')
save(R.head(15),'04_top15')
print(A.to_string(index=False),Y.to_string(),S.head(4).to_string(),len(R),len(hit),h.HP1.sum(),h.HP2.sum(),hit.index.tolist())
