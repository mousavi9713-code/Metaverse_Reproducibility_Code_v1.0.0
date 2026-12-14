import csv,statistics as st
def read(p):
 with open(p) as f:return list(csv.DictReader(f))
def write(p,rows):
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
x=read('input/python_reference.csv')
def key(r):return r['model'],r['metric'],r['key']
y={key(r):r for r in read('raw/point.csv')}
assert len(x)==len(y)==71
for r in x:
 t=y[key(r)];s=int(t['multiplier']);v=float(t['csem_raw'])*s;dif=v-float(r['python_estimate'])
 r.update(csem_estimate=v,signed_difference=dif,absolute_difference=abs(dif),sign_adjusted=s==-1,csem_raw=t['csem_raw'])
summary=[]
for typ,file in [('path','Path_Coefficient'),('loading','Outer_Loading'),('R2','R2')]:
 rows=[r for r in x if r['metric']==typ]
 write(file+'_Comparison.csv',rows)
 for m in ['25item','reduced17']:
  z=[r['absolute_difference'] for r in rows if r['model']==m]
  summary.append(dict(model=m,metric=typ,n=len(z),max_abs=max(z),mean_abs=st.mean(z),median_abs=st.median(z),**{'le_'+str(b):sum(v<=b for v in z) for b in [.0001,.001,.01]}))
write('Numerical_Agreement_Summary.csv',summary)
print(max(x,key=lambda r:r['absolute_difference']))
